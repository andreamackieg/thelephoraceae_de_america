#!/bin/bash
#SBATCH -J paso1_arbol
#SBATCH --chdir=/home/ib/amackie/thelephoraceae
#SBATCH -p ib
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 8
#SBATCH --mem=8G
#SBATCH --time=5-00:00:00
#SBATCH --signal=B:USR1@600
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH -o logs/%x_%j.out
#SBATCH -e logs/%x_%j.err

# =========================================================
# PASO 1 - Maurin (2020), Step 1
# Mejor árbol ML con restricción de backbone (-g)
# + soporte UFBoot (-B 1000 -bnni) y SH-aLRT (-alrt 1000)
# Thelephoraceae ITS | BEAGLE (IB-UNAM)
# =========================================================

# ---- Parámetros ----
PROY=$HOME/thelephoraceae
SIF=$HOME/contenedores/iqtree/iqtree3.sif
ALN=datos/alineamiento_ITS_final.fasta
RESTRICCION=datos/restriccion_backbone.nwk
MODELO="GTR+F+ASC+R10"
OUTGROUP="Dendrocorticium_roseocarneum,Hymenochaete_tropica"
PREFIX=resultados/paso1/its_paso1
SEED=12345
REPORTE=3600
NOMBRE="Paso 1 (árbol ML)"

cd "$PROY" || exit 1
mkdir -p resultados/paso1

# ---- Telegram ----
source "$PROY/secrets.env" || { echo "ERROR: falta secrets.env" >&2; exit 1; }
tg() {
  curl -s -m 20 -X POST "https://api.telegram.org/bot${TELEGRAM_TOKEN}/sendMessage" \
    -d chat_id="${TELEGRAM_CHAT_ID}" --data-urlencode text="$1" > /dev/null 2>&1
}
progreso() {
  L=$(grep -E "^Iteration" "${PREFIX}.log" 2>/dev/null | tail -1)
  [ -z "$L" ] && L=$(grep -v WARNING "${PREFIX}.log" 2>/dev/null | tail -n 2)
  echo "$L"
}

# ---- ¿Ya estaba completo? ----
if [ -s "${PREFIX}_sin_soporte.tre" ]; then
  tg "✅ $NOMBRE ya estaba completo."
  exit 0
fi

# ---- Verificar insumos ----
for F in "$SIF" "$ALN" "$RESTRICCION" "$PROY/secrets.env"; do
  [ -s "$F" ] || { tg "❌ $NOMBRE: falta $F"; exit 1; }
done
for T in ${OUTGROUP//,/ }; do
  grep -q "^>${T}[[:space:]]*$" "$ALN" || { tg "❌ $NOMBRE: outgroup $T no está en el alineamiento"; exit 1; }
  grep -q "$T" "$RESTRICCION"        || { tg "❌ $NOMBRE: outgroup $T no está en la restricción"; exit 1; }
done

# ---- Correr IQ-TREE (si no terminó en una corrida anterior) ----
if ! grep -q "Total wall-clock time" "${PREFIX}.log" 2>/dev/null; then
  INICIO=$(date +%s)
  if [ -f "${PREFIX}.ckp.gz" ]; then
    tg "🔄 $NOMBRE RETOMANDO desde checkpoint | Job $SLURM_JOB_ID"
  else
    tg "🍄 $NOMBRE INICIANDO | Job $SLURM_JOB_ID | $SLURM_JOB_NODELIST
Modelo: $MODELO | Restricción: backbone | UFBoot + SH-aLRT 1000"
  fi

  reporte() {
    while true; do
      sleep "$REPORTE"
      H=$(( ($(date +%s) - INICIO) / 3600 ))
      tg "⏱ $NOMBRE | ${H} h | Job $SLURM_JOB_ID
$(progreso)"
    done
  }
  reporte &
  PID_REP=$!

  REENCOLANDO=0
  al_limite() {
    REENCOLANDO=1
    tg "⚠️ $NOMBRE llegó al límite de tiempo. Re-encolando (mismo JOBID) para retomar desde el checkpoint..."
    kill $PID_IQ 2>/dev/null; wait $PID_IQ 2>/dev/null
    scontrol requeue "$SLURM_JOB_ID" 2>/dev/null || \
      tg "❌ No se pudo re-encolar. Reenvía a mano: sbatch scripts/ML_IQTREE/paso1_arbol.sh (y el Paso 2 con dependencia al nuevo JOBID)"
    exit 0
  }
  al_cancelar() {
    [ "$REENCOLANDO" = 1 ] && exit 0
    tg "🛑 $NOMBRE interrumpido. Checkpoint guardado. Para retomar: sbatch scripts/ML_IQTREE/paso1_arbol.sh"
    kill $PID_IQ 2>/dev/null
    exit 143
  }
  trap al_limite USR1
  trap al_cancelar TERM
  trap 'kill $PID_REP 2>/dev/null' EXIT

  apptainer exec --bind "$PROY":"$PROY" --pwd "$PROY" "$SIF" \
    iqtree3 -s "$ALN" -g "$RESTRICCION" -m "$MODELO" \
    -B 1000 -bnni -alrt 1000 -o "$OUTGROUP" \
    -T AUTO --threads-max "$SLURM_CPUS_PER_TASK" --seed $SEED --prefix "$PREFIX" &
  PID_IQ=$!
  wait $PID_IQ
  EXIT_IQ=$?
  kill $PID_REP 2>/dev/null

  if [ $EXIT_IQ -ne 0 ]; then
    tg "❌ $NOMBRE falló (código $EXIT_IQ). El Paso 2 NO arrancará; cancélalo con scancel.
$(tail -n 5 logs/paso1_arbol_${SLURM_JOB_ID}.err 2>/dev/null)"
    exit 1
  fi
fi

# ---- Árbol sin valores de soporte (insumo del Paso 2 y de treePL) ----
sed -E 's|\)[0-9.]+(/[0-9.]+)?|)|g' "${PREFIX}.treefile" > "${PREFIX}_sin_soporte.tre"
if [ ! -s "${PREFIX}_sin_soporte.tre" ] || grep -q "/" "${PREFIX}_sin_soporte.tre"; then
  tg "❌ $NOMBRE: IQ-TREE terminó, pero no se pudo generar el árbol sin soporte."
  rm -f "${PREFIX}_sin_soporte.tre"
  exit 1
fi

tg "✅ $NOMBRE COMPLETADO
$(grep 'BEST SCORE FOUND' ${PREFIX}.log | tail -1)
Con soporte (publicación): ${PREFIX}.treefile
Sin soporte (Paso 2/treePL): ${PREFIX}_sin_soporte.tre
El Paso 2 arranca automáticamente."
