#!/bin/bash
#SBATCH -J dec_cronos
#SBATCH --chdir=/home/ib/amackie/thelephoraceae
#SBATCH -p gpu_V100
#SBATCH -N 1
#SBATCH -n 4
#SBATCH -c 2
#SBATCH --mem=32G
#SBATCH --array=1-10
#SBATCH --signal=B:USR1@600
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH -o logs/revbayes/%x_%A_%a.out
#SBATCH -e logs/revbayes/%x_%A_%a.err

# =========================================================
# DEC POR CRONOGRAMA (job array, 10 tareas)
# Tarea N = DEC sobre el cronograma N de cronogramas_10_podados.tre
# Cada tarea: 4 corridas independientes, 2 CPUs c/u (8 núcleos), igual que el fijo.
# Las 10 tareas = 80 núcleos (las que no quepan esperan en cola).
# Parámetros del análisis en scripts/revbayes/DEC_cronogramas.Rev
# (n_gens, anc_freq, n_runs, rutas).
#
# Uso:
#   sbatch scripts/revbayes/dec_cronogramas.sh
# Solo algunas tareas (p. ej. reenviar la 3 y la 7):
#   sbatch --array=3,7 scripts/revbayes/dec_cronogramas.sh
#
# Checkpoint cada 100 gen. Si se corta, vuelve a lanzarlo igual:
# cada tarea retoma desde su checkpoint (respalda antes los logs)
# y las que ya terminaron se saltan.
# =========================================================

PROY=$HOME/thelephoraceae
SIF=$HOME/contenedores/revbayes/revbayes-mpi.sif
BASE=scripts/revbayes/DEC_cronogramas.Rev
T=$SLURM_ARRAY_TASK_ID
JOBA=$SLURM_ARRAY_JOB_ID
NTAREAS=${SLURM_ARRAY_TASK_COUNT:-10}
NPROC=${SLURM_NTASKS:-4}
REPORTE=3600

cd "$PROY" || exit 1
source "$PROY/secrets.env" || exit 1
tg() {
  curl -s -m 20 -X POST "https://api.telegram.org/bot${TELEGRAM_TOKEN}/sendMessage" \
    -d chat_id="${TELEGRAM_CHAT_ID}" --data-urlencode text="$1" > /dev/null 2>&1
}

[ -f "$BASE" ] || { tg "❌ DEC cronogramas: no existe $BASE"; exit 1; }

valor() { grep -E "^$1 *=" "$BASE" | head -1 | sed -E 's/^[^=]*= *//; s/ *#.*$//; s/"//g'; }
N_GENS=$(valor n_gens)
N_RUNS_REV=$(valor n_runs)

RAIZ=$PROY/resultados/revbayes/dec_cronogramas
OUT_FP=$RAIZ/crono_${T}/
JOB=DEC_crono_${T}
OUT=${OUT_FP}${JOB}
RUNREV=${OUT}_run.Rev
LOGRB=logs/revbayes/rb_${JOB}.log
NOMBRE="DEC cronograma $T"
mkdir -p "$OUT_FP" logs/revbayes

if [ "$NPROC" != "$N_RUNS_REV" ]; then
  tg "❌ $NOMBRE: -n $NPROC pero n_runs=$N_RUNS_REV en el .Rev (deben ser iguales)"
  exit 1
fi

gen_actual() {  # $1 = carpeta de salida y prefijo (por defecto el de esta tarea)
  local f; f=$(ls ${1:-$OUT}.model*.log 2>/dev/null | head -1)
  [ -n "$f" ] || { echo 0; return; }
  awk -F'\t' '$1 ~ /^[0-9]+$/ {g=$1} END{print (g=="" ? 0 : g)}' "$f"
}
listas() { ls "$RAIZ"/crono_*/*.listo 2>/dev/null | wc -l; }

# ---- ¿Ya estaba completa? ----
[ -f "${OUT}.listo" ] && exit 0

# ---- ¿Retomar desde checkpoint? (con respaldo previo) ----
if ls "$OUT"*.state >/dev/null 2>&1; then
  RESUME=TRUE
  RESP="${OUT_FP}respaldo_$(date +%Y%m%d_%H%M%S)"
  mkdir -p "$RESP"
  cp -p "$OUT_FP"*.log "$OUT_FP"*.trees "$OUT_FP"*.state "$RESP"/ 2>/dev/null
else
  RESUME=FALSE
fi

sed -E \
  -e "s/^crono( *)= *[0-9]+/crono\1= $T/" \
  -e "s/^resume( *)= *FALSE/resume\1= $RESUME/" \
  "$BASE" > "$RUNREV"

# ---- Avisos de inicio ----
if mkdir "$RAIZ/.inicio_$JOBA" 2>/dev/null; then
  tg "🍄 DEC por cronograma INICIANDO | Array $JOBA
$NTAREAS cronogramas x $N_RUNS_REV corridas x $N_GENS gen | partición ${SLURM_JOB_PARTITION:-?}"
elif [ "$RESUME" = TRUE ]; then
  tg "🔁 $NOMBRE retomando desde checkpoint (gen $(gen_actual))"
fi
INICIO=$(date +%s)
GEN0=$(gen_actual)

# ---- Reporte cada hora (lo manda la tarea activa con número más bajo) ----
reporte() {
  while true; do
    sleep "$REPORTE"
    MIN=$(squeue -h -r -j "$JOBA" -t R -o "%K" 2>/dev/null | sort -n | head -1)
    [ "$MIN" = "$T" ] || continue
    S=$(( $(date +%s) - INICIO ))
    G=$(gen_actual)
    VEL=$(awk -v g=$(( G - GEN0 )) -v s="$S" 'BEGIN{ if (g<=0) print "?"; else printf "%.1f", s/g }')
    AV=""
    for d in "$RAIZ"/crono_*/; do
      n=$(basename "$d" | sed 's/crono_//')
      AV="$AV $n:$(gen_actual "${d}DEC_crono_${n}")"
    done
    CORR=$(squeue -h -r -j "$JOBA" -t R 2>/dev/null | wc -l)
    PEND=$(squeue -h -r -j "$JOBA" -t PD 2>/dev/null | wc -l)
    tg "⏱ DEC cronogramas | $(( S / 3600 )) h | ~$VEL s/gen
Generación por cronograma:$AV
Tareas: $(listas) listas, $CORR corriendo, $PEND en espera"
  done
}
reporte &
PID_REP=$!

# ---- Señales ----
REENCOLANDO=0
al_limite() {
  REENCOLANDO=1
  tg "⚠️ $NOMBRE llegó al límite de tiempo (gen $(gen_actual)). Re-encolando..."
  kill $PID_RB 2>/dev/null; wait $PID_RB 2>/dev/null
  scontrol requeue "$SLURM_JOB_ID" 2>/dev/null || \
    tg "❌ $NOMBRE no se pudo re-encolar. Reenvía con: sbatch --array=$T scripts/revbayes/dec_cronogramas.sh"
  exit 0
}
al_cancelar() {
  [ "$REENCOLANDO" = 1 ] && exit 0
  mkdir "$RAIZ/.cancelado_$JOBA" 2>/dev/null && \
    tg "🛑 DEC cronogramas interrumpido. Para retomar: sbatch scripts/revbayes/dec_cronogramas.sh"
  kill $PID_RB 2>/dev/null
  exit 143
}
trap al_limite USR1
trap al_cancelar TERM
trap 'kill $PID_REP 2>/dev/null' EXIT

# ---- RevBayes ----
apptainer exec --bind "$PROY":"$PROY" "$SIF" \
  mpirun --mca plm isolated --bind-to none -np "$NPROC" rb-mpi "$RUNREV" >> "$LOGRB" 2>&1 &
PID_RB=$!
wait $PID_RB
EXIT_RB=$?
kill $PID_REP 2>/dev/null

# ---- Resultado ----
G=$(gen_actual)
S=$(( $(date +%s) - INICIO ))
if [ $EXIT_RB -eq 0 ] && [ "$G" -ge "$N_GENS" ]; then
  touch "${OUT}.listo"
  L=$(listas)
  tg "✅ $NOMBRE listo: $G gen en $(( S / 3600 )) h | $L/$NTAREAS cronogramas listos"
  if [ "$L" -ge "$NTAREAS" ] && mkdir "$RAIZ/.final_$JOBA" 2>/dev/null; then
    tg "🎉 DEC por cronograma COMPLETO: $NTAREAS cronogramas
Resultados: resultados/revbayes/dec_cronogramas/"
  fi
else
  tg "❌ $NOMBRE falló (código $EXIT_RB, gen $G)
$(tail -n 5 "$LOGRB" 2>/dev/null)"
  exit 1
fi
