#!/bin/bash
#SBATCH -J dec
#SBATCH --chdir=/home/ib/amackie/thelephoraceae
#SBATCH -p ib
#SBATCH -N 1
#SBATCH -n 4
#SBATCH -c 2
#SBATCH --mem=32G
#SBATCH --time=5-00:00:00
#SBATCH --signal=B:USR1@600
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH -o logs/revbayes/%x_%j.out
#SBATCH -e logs/revbayes/%x_%j.err

# =========================================================
# DEC FINAL - RevBayes MPI
# 4 corridas independientes, cada una con 2 CPUs (8 núcleos).
# Lanza scripts/revbayes/DEC_${MODO}.Rev. Los parámetros del
# análisis (rutas, max_areas, n_gens, frecuencias) están en el .Rev.
#
# Uso:
#   MODO=fijo     sbatch -J dec_fijo     scripts/revbayes/dec.sh
#
# En una partición de GPU (sin límite de tiempo; RevBayes usa
# solo los CPUs):
#   MODO=fijo sbatch -p gpu_V100 --gres=gpu:1 -J dec_fijo scripts/revbayes/dec.sh
#
# Núcleos: -n debe ser igual a n_runs del .Rev (4). Para más
# núcleos por corrida se sube -c, no -n (más procesos que
# corridas hace fallar a RevBayes).
#
# Checkpoint cada 100 gen. Si el trabajo se corta o se re-encola,
# vuelve a lanzarlo igual: retoma desde el último checkpoint y,
# antes, respalda los logs en <carpeta>/respaldo_<fecha>/.
# Para revisar las cadenas: revisar_cadenas.R con los .model*.log
# =========================================================

PROY=$HOME/thelephoraceae
SIF=$HOME/contenedores/revbayes/revbayes-mpi.sif
MODO=${MODO:-fijo}
REV=scripts/revbayes/DEC_${MODO}.Rev
NRUNS=${SLURM_NTASKS:-4}
REPORTE=3600

cd "$PROY" || exit 1
source "$PROY/secrets.env" || exit 1
tg() {
  curl -s -m 20 -X POST "https://api.telegram.org/bot${TELEGRAM_TOKEN}/sendMessage" \
    -d chat_id="${TELEGRAM_CHAT_ID}" --data-urlencode text="$1" > /dev/null 2>&1
}

[ -f "$REV" ] || { tg "❌ DEC: no existe $REV"; echo "No existe $REV"; exit 1; }

# ---- Leer rutas y parámetros del .Rev ----
valor() { grep -E "^$1 *=" "$REV" | head -1 | sed -E 's/^[^=]*= *//; s/ *#.*$//; s/"//g'; }
OUT_FP=$(valor out_fp)
JOB=$(valor job_str)
MAX_AREAS=$(valor max_areas)
N_RUNS_REV=$(valor n_runs)
N_GENS=$(valor n_gens)
OUT=${OUT_FP}${JOB}
LOGRB=logs/revbayes/rb_${JOB}.log
RUNREV=${OUT_FP}${JOB}_run.Rev
NOMBRE="DEC $MODO (rango máx. $MAX_AREAS)"

mkdir -p "$OUT_FP" logs/revbayes

# -n debe ser igual a n_runs (un proceso por corrida)
if [ "$NRUNS" != "$N_RUNS_REV" ]; then
  tg "❌ $NOMBRE: -n $NRUNS pero n_runs=$N_RUNS_REV en el .Rev (deben ser iguales)"
  echo "-n ($NRUNS) debe ser igual a n_runs ($N_RUNS_REV)"; exit 1
fi
NCPU=$(( NRUNS * ${SLURM_CPUS_PER_TASK:-1} ))

log_modelo() { ls -t "$OUT".model*.log 2>/dev/null | head -1; }
gen_actual() {
  local f; f=$(log_modelo)
  [ -n "$f" ] || { echo 0; return; }
  awk -F'\t' 'END{ if ($1 ~ /^[0-9]+$/) print $1; else print 0 }' "$f"
}
velocidad() {  # $1 = generaciones avanzadas, $2 = segundos
  awk -v g="$1" -v s="$2" 'BEGIN{
    if (g <= 0) { print "sin datos aún"; exit }
    printf "~%d gen/h (%.2f s/gen) | ~%.1f h por cada 1,000 gen", g*3600/s, s/g, 1000*s/g/3600 }'
}

# ---- ¿Retomar desde checkpoint? ----
if ls "$OUT"*.state >/dev/null 2>&1; then
  RESUME=TRUE
  # Respaldo de logs y checkpoint antes de retomar
  RESP="${OUT_FP}respaldo_$(date +%Y%m%d_%H%M%S)"
  mkdir -p "$RESP"
  cp -p "$OUT_FP"*.log "$OUT_FP"*.trees "$OUT_FP"*.state "$RESP"/ 2>/dev/null
else
  RESUME=FALSE
fi
sed -E "s/^resume( *)= *FALSE/resume\1= $RESUME/" "$REV" > "$RUNREV"

INICIO=$(date +%s)
GEN0=$(gen_actual)
if [ "$RESUME" = TRUE ]; then
  tg "🔁 $NOMBRE retomando desde checkpoint (gen $GEN0) | Job $SLURM_JOB_ID
Logs respaldados en: $RESP"
else
  tg "🍄 $NOMBRE INICIANDO | Job $SLURM_JOB_ID
$N_RUNS_REV corridas x $N_GENS gen | $NRUNS procesos x ${SLURM_CPUS_PER_TASK:-1} CPU = $NCPU CPUs | partición ${SLURM_JOB_PARTITION:-?}"
fi

# ---- Resumen cada hora ----
reporte() {
  while true; do
    sleep "$REPORTE"
    G=$(gen_actual)
    S=$(( $(date +%s) - INICIO ))
    TXT="⏱ $NOMBRE | $(( S / 3600 )) h en este tramo | generación $G
Velocidad: $(velocidad $(( G - GEN0 )) $S)
Faltan ~$(awk -v g=$(( G - GEN0 )) -v s="$S" -v r=$(( N_GENS - G )) 'BEGIN{ if (g<=0) print "?"; else printf "%.1f", r*s/g/3600 }') h para $N_GENS gen"
    tg "$TXT"
  done
}
reporte &
PID_REP=$!

REENCOLANDO=0
al_limite() {
  REENCOLANDO=1
  tg "⚠️ $NOMBRE llegó al límite de tiempo en gen $(gen_actual). Re-encolando (retoma desde checkpoint)..."
  kill $PID_RB 2>/dev/null; wait $PID_RB 2>/dev/null
  scontrol requeue "$SLURM_JOB_ID" 2>/dev/null || tg "❌ $NOMBRE no se pudo re-encolar"
  exit 0
}
al_cancelar() {
  [ "$REENCOLANDO" = 1 ] && exit 0
  tg "🛑 $NOMBRE interrumpido en gen $(gen_actual). Para retomar: MODO=$MODO sbatch -J dec_$MODO scripts/revbayes/dec.sh"
  kill $PID_RB 2>/dev/null
  exit 143
}
trap al_limite USR1
trap al_cancelar TERM
trap 'kill $PID_REP 2>/dev/null' EXIT

# ---- RevBayes ----
apptainer exec --bind "$PROY":"$PROY" "$SIF" \
  mpirun --mca plm isolated --bind-to none -np "$NRUNS" rb-mpi "$RUNREV" >> "$LOGRB" 2>&1 &
PID_RB=$!
wait $PID_RB
EXIT_RB=$?
kill $PID_REP 2>/dev/null

G=$(gen_actual)
S=$(( $(date +%s) - INICIO ))
if [ $EXIT_RB -eq 0 ]; then
  RES="llegó a $G de $N_GENS generaciones"
  tg "✅ $NOMBRE terminado: $RES
Generaciones: $G
Tiempo de este tramo: $(( S / 3600 )) h $(( (S % 3600) / 60 )) min
Velocidad: $(velocidad $(( G - GEN0 )) $S)
Procesos MPI: $NRUNS | CPUs: $NCPU
Resultados: $OUT_FP"
else
  tg "❌ $NOMBRE falló (código $EXIT_RB, gen $G)
$(tail -n 5 $LOGRB 2>/dev/null)"
  exit 1
fi
