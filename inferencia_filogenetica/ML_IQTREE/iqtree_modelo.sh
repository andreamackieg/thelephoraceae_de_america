#!/bin/bash
#SBATCH -J iqtree_modelo
#SBATCH --chdir=/home/ib/amackie/thelephoraceae
#SBATCH -p ib
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 8
#SBATCH --mem=4G
#SBATCH --time=1-00:00:00
#SBATCH --signal=B:USR1@600
#SBATCH -o logs/%x_%j.out
#SBATCH -e logs/%x_%j.err

# =========================================================
# ModelFinder ITS - Thelephoraceae (BEAGLE, IB-UNAM)
# Checkpoint nativo de IQ-TREE + avisos Telegram cada hora
# =========================================================

# ---- Parámetros ----
PROY=$HOME/thelephoraceae
SIF=$HOME/contenedores/iqtree/iqtree3.sif
ALN=datos/alineamiento_ITS_final.fasta
PREFIX=resultados/its_modelfinder
SEED=12345
REPORTE=3600                        # segundos entre avisos
SCRIPT=$PROY/scripts/ML_IQTREE/iqtree_modelo.sh

cd "$PROY" || exit 1

# ---- Secretos ----
if [ -f "$PROY/secrets.env" ]; then
  source "$PROY/secrets.env"
else
  echo "ERROR: falta secrets.env" >&2; exit 1
fi
: "${TELEGRAM_TOKEN:?falta TELEGRAM_TOKEN}"
: "${TELEGRAM_CHAT_ID:?falta TELEGRAM_CHAT_ID}"

tg() {
  curl -s -m 20 -X POST "https://api.telegram.org/bot${TELEGRAM_TOKEN}/sendMessage" \
    -d chat_id="${TELEGRAM_CHAT_ID}" --data-urlencode text="$1" > /dev/null 2>&1
}

# ---- ¿Ya terminó en una corrida anterior? ----
if grep -q "Best-fit model" "${PREFIX}.log" 2>/dev/null; then
  tg "✅ ModelFinder ITS ya estaba completo:
$(grep 'Best-fit model' ${PREFIX}.log)"
  exit 0
fi

# ---- Inicio o retome ----
INICIO=$(date +%s)
if [ -f "${PREFIX}.ckp.gz" ]; then
  tg "🔄 ModelFinder ITS RETOMANDO desde checkpoint | Job $SLURM_JOB_ID | $SLURM_JOB_NODELIST"
else
  tg "🍄 ModelFinder ITS INICIANDO | Job $SLURM_JOB_ID | $SLURM_JOB_NODELIST | $SLURM_CPUS_PER_TASK CPUs"
fi

# ---- Reporte cada hora ----
reporte() {
  while true; do
    sleep "$REPORTE"
    H=$(( ($(date +%s) - INICIO) / 3600 ))
    tg "⏱ ModelFinder ITS | ${H} h corriendo | Job $SLURM_JOB_ID
$(grep -v WARNING ${PREFIX}.log 2>/dev/null | tail -n 3)"
  done
}
reporte &
PID_REP=$!

# ---- Señales ----
al_limite() {     # SLURM avisa 10 min antes del límite de tiempo
  tg "⚠️ ModelFinder ITS llegó al límite de tiempo. Reenviando job para retomar desde el checkpoint..."
  kill $PID_IQ 2>/dev/null; wait $PID_IQ 2>/dev/null
  sbatch "$SCRIPT" > /dev/null && tg "📨 Job reenviado."
  exit 0
}
al_cancelar() {   # scancel u otra interrupción
  tg "🛑 ModelFinder ITS interrumpido. Checkpoint guardado en resultados/. Para retomar: sbatch scripts/ML_IQTREE/iqtree_modelo.sh"
  kill $PID_IQ 2>/dev/null
  exit 143
}
trap al_limite USR1
trap al_cancelar TERM
trap 'kill $PID_REP 2>/dev/null' EXIT

# ---- IQ-TREE (en segundo plano para poder atender señales) ----
apptainer exec --bind "$PROY":"$PROY" --pwd "$PROY" "$SIF" \
  iqtree3 -s "$ALN" -m MF -T AUTO --threads-max "$SLURM_CPUS_PER_TASK" --seed $SEED --prefix "$PREFIX" &
PID_IQ=$!
wait $PID_IQ
EXIT_IQ=$?

# ---- Resultado ----
TIEMPO=$(( ($(date +%s) - INICIO) / 60 ))
if [ $EXIT_IQ -eq 0 ] && grep -q "Best-fit model" "${PREFIX}.log"; then
  tg "✅ ModelFinder ITS COMPLETADO en ${TIEMPO} min
$(grep 'Best-fit model' ${PREFIX}.log)
Resultados en ~/thelephoraceae/resultados/"
else
  tg "❌ ModelFinder ITS falló (código $EXIT_IQ) tras ${TIEMPO} min
$(tail -n 5 logs/iqtree_modelo_${SLURM_JOB_ID}.err 2>/dev/null)"
fi
