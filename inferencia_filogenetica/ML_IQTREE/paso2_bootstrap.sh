#!/bin/bash
#SBATCH -J paso2_boot
#SBATCH --chdir=/home/ib/amackie/thelephoraceae
#SBATCH -p ib
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 2
#SBATCH --mem=2G
#SBATCH --time=1-00:00:00
#SBATCH --array=1-18
#SBATCH --signal=B:USR1@600
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH -o logs/%x_%A_%a.out
#SBATCH -e logs/%x_%A_%a.err

# =========================================================
# PASO 2 - Maurin (2020), Step 2 -- VERSIÓN EN PARALELO
# 18 tareas x 50 réplicas + 116 de una corrida previa -> 1000
# Bootstrap clásico (-b) con topología FIJA (-te) al árbol
# resuelto del Paso 1. La última tarea en terminar une todo.
# Thelephoraceae ITS | BEAGLE (IB-UNAM)
# =========================================================

# ---- Parámetros ----
PROY=$HOME/thelephoraceae
SIF=$HOME/contenedores/iqtree/iqtree3.sif
ALN=datos/alineamiento_ITS_final.fasta
ARBOL_P1=resultados/paso1/its_paso1_sin_soporte.tre
MODELO="GTR+F+ASC+R10"
OUTGROUP="Dendrocorticium_roseocarneum,Hymenochaete_tropica"
NTAREAS=18
REPS=50
OBJETIVO=1000
TAREA=$SLURM_ARRAY_TASK_ID
JOBA=$SLURM_ARRAY_JOB_ID
SEED=$((12345 + TAREA * 1000))
DIR=resultados/paso2_array
PREFIX=$DIR/rep_$(printf "%02d" $TAREA)
PREVIAS=resultados/paso2/its_paso2_job200545.boottrees
FINAL=resultados/paso2/its_paso2_final.boottrees
REPORTE=3600
NOMBRE="Paso 2 (bootstrap)"

cd "$PROY" || exit 1
mkdir -p "$DIR" resultados/paso2

# ---- Telegram ----
source "$PROY/secrets.env" || { echo "ERROR: falta secrets.env" >&2; exit 1; }
tg() {
  curl -s -m 20 -X POST "https://api.telegram.org/bot${TELEGRAM_TOKEN}/sendMessage" \
    -d chat_id="${TELEGRAM_CHAT_ID}" --data-urlencode text="$1" > /dev/null 2>&1
}

# ---- Funciones de conteo ----
total_replicas() {
  P=0
  [ -f "$PREVIAS" ] && P=$(grep -c ";$" "$PREVIAS")
  N=$(cat "$DIR"/rep_*.boottrees 2>/dev/null | grep -c ";$")
  echo $((P + N))
}
tareas_listas() {
  grep -l "Total wall-clock time for bootstrap" "$DIR"/rep_*.log 2>/dev/null | wc -l
}
unir() {
  mkdir "$DIR/.unido_$JOBA" 2>/dev/null || return 0     # solo una tarea une
  cat "$PREVIAS" "$DIR"/rep_*.boottrees 2>/dev/null | grep ";$" | head -n $OBJETIVO > "$FINAL"
  tg "✅ $NOMBRE COMPLETO: $(wc -l < "$FINAL") réplicas unidas
Para treePL (Step 6): $FINAL"
}

# ---- ¿Esta tarea ya estaba completa? ----
if grep -q "Total wall-clock time for bootstrap" "${PREFIX}.log" 2>/dev/null; then
  [ "$(tareas_listas)" -ge "$NTAREAS" ] && unir
  exit 0
fi

# ---- Verificar insumos ----
for F in "$SIF" "$ALN" "$ARBOL_P1"; do
  [ -s "$F" ] || { tg "❌ $NOMBRE tarea $TAREA: falta $F"; exit 1; }
done

# ---- Aviso de inicio (solo la primera tarea que arranque) ----
if mkdir "$DIR/.inicio_$JOBA" 2>/dev/null; then
  tg "🍄 $NOMBRE INICIANDO en paralelo | Array $JOBA
$NTAREAS tareas x $REPS réplicas + $(total_replicas) previas | Topología fija | Modelo: $MODELO"
elif [ -f "${PREFIX}.ckp.gz" ]; then
  tg "🔄 $NOMBRE tarea $TAREA retomando desde checkpoint"
fi
INICIO_ARRAY=$(stat -c %Y "$DIR/.inicio_$JOBA")
INICIO=$(date +%s)

# ---- Resumen cada hora (solo lo manda la tarea activa con número más bajo) ----
reporte() {
  while true; do
    sleep "$REPORTE"
    MIN=$(squeue -h -r -j "$JOBA" -t R -o "%K" 2>/dev/null | sort -n | head -1)
    [ "$MIN" = "$TAREA" ] || continue
    H=$(( ($(date +%s) - INICIO_ARRAY) / 3600 ))
    CORR=$(squeue -h -r -j "$JOBA" -t R 2>/dev/null | wc -l)
    PEND=$(squeue -h -r -j "$JOBA" -t PD 2>/dev/null | wc -l)
    tg "⏱ $NOMBRE | ${H} h | $(total_replicas)/$OBJETIVO réplicas
Tareas: $(tareas_listas) listas, $CORR corriendo, $PEND en espera"
  done
}
reporte &
PID_REP=$!

# ---- Señales ----
REENCOLANDO=0
al_limite() {
  REENCOLANDO=1
  tg "⚠️ $NOMBRE tarea $TAREA llegó al límite de tiempo. Re-encolando..."
  kill $PID_IQ 2>/dev/null; wait $PID_IQ 2>/dev/null
  scontrol requeue "$SLURM_JOB_ID" 2>/dev/null || \
    tg "❌ Tarea $TAREA no se pudo re-encolar. Reenvía con: sbatch --array=$TAREA scripts/ML_IQTREE/paso2_bootstrap.sh"
  exit 0
}
al_cancelar() {
  [ "$REENCOLANDO" = 1 ] && exit 0
  mkdir "$DIR/.cancelado_$JOBA" 2>/dev/null && \
    tg "🛑 $NOMBRE interrumpido. Checkpoints guardados. Para retomar: sbatch scripts/ML_IQTREE/paso2_bootstrap.sh"
  kill $PID_IQ 2>/dev/null
  exit 143
}
trap al_limite USR1
trap al_cancelar TERM
trap 'kill $PID_REP 2>/dev/null' EXIT

# ---- IQ-TREE ----
apptainer exec --bind "$PROY":"$PROY" --pwd "$PROY" "$SIF" \
  iqtree3 -s "$ALN" -te "$ARBOL_P1" -m "$MODELO" -b $REPS -o "$OUTGROUP" \
  -T 2 --seed $SEED --prefix "$PREFIX" &
PID_IQ=$!
wait $PID_IQ
EXIT_IQ=$?
kill $PID_REP 2>/dev/null

# ---- Resultado de la tarea ----
H=$(( ($(date +%s) - INICIO) / 3600 ))
N=$(grep -c ";$" "${PREFIX}.boottrees" 2>/dev/null)
if [ $EXIT_IQ -eq 0 ] && [ "${N:-0}" -ge "$REPS" ]; then
  tg "✅ Tarea $TAREA/$NTAREAS lista ($N réplicas, ${H} h) | Total: $(total_replicas)/$OBJETIVO"
  [ "$(tareas_listas)" -ge "$NTAREAS" ] && unir
else
  tg "❌ $NOMBRE tarea $TAREA falló (código $EXIT_IQ, ${N:-0} réplicas)
$(tail -n 3 logs/paso2_boot_${JOBA}_${TAREA}.err 2>/dev/null)"
  exit 1
fi
