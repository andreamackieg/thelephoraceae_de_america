#!/bin/bash
#SBATCH -J dec_prueba
#SBATCH --chdir=/home/ib/amackie/thelephoraceae
#SBATCH -p ib
#SBATCH -N 1
#SBATCH -n 4
#SBATCH -c 1
#SBATCH --mem=32G
#SBATCH --time=5-00:00:00
#SBATCH --signal=B:USR1@600
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH -o logs/revbayes/%x_%j.out
#SBATCH -e logs/revbayes/%x_%j.err

# =========================================================
# DEC - PRUEBA DE NÚCLEOS (RevBayes MPI)
# Lanza scripts/revbayes/DEC_${MODO}.Rev. Todos los parámetros
# (rutas, max_areas, generaciones, ESS, PSRF) están en el .Rev.
# Checkpoint cada 100 gen; si se re-encola, retoma desde ahí.
#
# Uso:
#   MODO=fijo     sbatch -J dec_fijo     scripts/revbayes/dec_prueba.sh
#
# Núcleos: se agregan con -n (procesos MPI), no con -c.
# -n debe ser múltiplo o divisor de n_runs; RevBayes reparte
# las corridas entre los procesos. Ejemplo con 8 núcleos:
#   MODO=fijo sbatch -n 8 -J dec_fijo scripts/revbayes/dec_prueba.sh
# =========================================================

PROY=$HOME/thelephoraceae
SIF=$HOME/contenedores/revbayes/revbayes-mpi.sif
MODO=${MODO:-fijo}
REV=scripts/revbayes/DEC_${MODO}.Rev
NRUNS=${NP:-${SLURM_NTASKS:-4}}   # procesos de RevBayes (NP permite -n 1 -c N con varios procesos)
MPI_EXTRA=${MPI_EXTRA:-"--mca plm isolated --bind-to none"}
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
OUT=${OUT_FP}${JOB}
LOGRB=logs/revbayes/rb_${JOB}.log
RUNREV=${OUT_FP}${JOB}_run.Rev
NOMBRE="DEC $MODO (rango máx. $MAX_AREAS)"

mkdir -p "$OUT_FP" logs/revbayes

# -n debe ser múltiplo o divisor de n_runs (RevBayes reparte las corridas entre procesos)
if [ $(( NRUNS % N_RUNS_REV )) -ne 0 ] && [ $(( N_RUNS_REV % NRUNS )) -ne 0 ]; then
  tg "❌ $NOMBRE: -n $NRUNS no es múltiplo ni divisor de n_runs=$N_RUNS_REV del .Rev"
  echo "-n ($NRUNS) debe ser múltiplo o divisor de n_runs ($N_RUNS_REV)"; exit 1
fi
NCPU=$(( ${SLURM_NTASKS:-1} * ${SLURM_CPUS_PER_TASK:-1} ))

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
else
  RESUME=FALSE
fi
sed -E "s/^resume( *)= *FALSE/resume\1= $RESUME/" "$REV" > "$RUNREV"

INICIO=$(date +%s)
GEN0=$(gen_actual)
if [ "$RESUME" = TRUE ]; then
  tg "🔁 $NOMBRE retomando desde checkpoint (gen $GEN0) | Job $SLURM_JOB_ID"
else
  tg "🍄 $NOMBRE INICIANDO | Job $SLURM_JOB_ID
$N_RUNS_REV corridas | $NRUNS procesos RevBayes | SLURM: -n ${SLURM_NTASKS:-1} -c ${SLURM_CPUS_PER_TASK:-1} = $NCPU CPUs | anc_freq $(valor anc_freq) | criterio en $REV"
fi

# ---- Resumen cada hora ----
reporte() {
  while true; do
    sleep "$REPORTE"
    G=$(gen_actual)
    S=$(( $(date +%s) - INICIO ))
    TXT="⏱ $NOMBRE | $(( S / 3600 )) h en este tramo | generación $G
Velocidad: $(velocidad $(( G - GEN0 )) $S)"
    CONV=$(grep -iE "ess|psrf" "$LOGRB" 2>/dev/null | tail -n 2 | cut -c1-200)
    [ -n "$CONV" ] && TXT="$TXT
Convergencia:
$CONV"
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
  tg "🛑 $NOMBRE interrumpido en gen $(gen_actual). Para retomar: MODO=$MODO sbatch -J dec_$MODO scripts/revbayes/dec_prueba.sh"
  kill $PID_RB 2>/dev/null
  exit 143
}
trap al_limite USR1
trap al_cancelar TERM
trap 'kill $PID_REP 2>/dev/null' EXIT

# ---- RevBayes ----
apptainer exec --bind "$PROY":"$PROY" "$SIF" \
  mpirun $MPI_EXTRA -np "$NRUNS" rb-mpi "$RUNREV" >> "$LOGRB" 2>&1 &
PID_RB=$!
wait $PID_RB
EXIT_RB=$?
kill $PID_REP 2>/dev/null

G=$(gen_actual)
S=$(( $(date +%s) - INICIO ))
if [ $EXIT_RB -eq 0 ]; then
  RES="terminó (revisa en el log si convergió o llegó a n_gens)"
  tg "✅ $NOMBRE terminado: $RES
Generaciones: $G
Tiempo de este tramo: $(( S / 3600 )) h $(( (S % 3600) / 60 )) min
Velocidad: $(velocidad $(( G - GEN0 )) $S)
Procesos RevBayes: $NRUNS | SLURM -n ${SLURM_NTASKS:-1} -c ${SLURM_CPUS_PER_TASK:-1} = $NCPU CPUs
Resultados: $OUT_FP"
else
  tg "❌ $NOMBRE falló (código $EXIT_RB, gen $G)
$(tail -n 5 $LOGRB 2>/dev/null)"
  exit 1
fi