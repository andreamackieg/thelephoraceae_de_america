#!/bin/bash
#SBATCH -J resumen_dec
#SBATCH --chdir=/home/ib/amackie/thelephoraceae
#SBATCH -p gpu_V100
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 2
#SBATCH --mem=32G
#SBATCH -o logs/revbayes/%x_%j.out
#SBATCH -e logs/revbayes/%x_%j.err

# =========================================================
# RESUMEN DEL DEC (.ase.tre y .history.tsv)
#
# Uso (desde ~/thelephoraceae):
#   MODO=fijo sbatch scripts/revbayes/resumen_dec.sh                       # cadena 1
#   MODO=fijo CADENAS="1 2 3 4" sbatch scripts/revbayes/resumen_dec.sh     # las 4 cadenas
#
# Opcionales: BURNIN (fracción por cadena, por defecto 0.10)
# Resultados: resultados/revbayes/dec_${MODO}_final/resumen_c<cadenas>/
# =========================================================

PROY=$HOME/thelephoraceae
SIF=$HOME/contenedores/revbayes/revbayes-mpi.sif
REV=scripts/revbayes/DEC_resumen.Rev
MODO=${MODO:-fijo}
CADENAS=${CADENAS:-1}
BURNIN=${BURNIN:-0.10}

DIR=$PROY/resultados/revbayes/dec_${MODO}_final
JOB=DEC_${MODO}
ETQ=c$(echo $CADENAS | tr -d ' ')
RES=$DIR/resumen_${ETQ}
PRE=$RES/${JOB}_${ETQ}

cd "$PROY" || exit 1
source "$PROY/secrets.env" 2>/dev/null
tg() {
  curl -s -m 20 -X POST "https://api.telegram.org/bot${TELEGRAM_TOKEN}/sendMessage" \
    -d chat_id="${TELEGRAM_CHAT_ID}" --data-urlencode text="$1" > /dev/null 2>&1
}
mkdir -p "$RES" logs/revbayes

# ---- Datos del análisis (del .Rev con que se corrió) ----
RUNREV=$(ls "$DIR"/*_run.Rev | head -1)
valor() { grep -E "^$1 *=" "$RUNREV" | head -1 | sed -E 's/^[^=]*= *//; s/ *#.*$//'; }
DATA_FP=$(valor data_fp | tr -d '"')
RANGE_FN=$(valor range_fn | sed -E 's/data_fp *\+ *//; s/"//g')
TREE_FN=$(valor tree_fn | sed -E 's/data_fp *\+ *//; s/"//g')
MAX_AREAS=$(valor max_areas)
[ -n "$TREE_FN" ] || TREE_FN=arbol_fechado_podado.tre

# ---- Juntar cadenas: sin burnin, sin líneas incompletas, iteraciones renumeradas ----
combinar() {  # $1 = states | stoch
  local SAL=$PRE.$1_comb.log primero=1
  : > "$SAL"
  for c in $CADENAS; do
    local F=$DIR/${JOB}.$1_run_${c}.log
    [ -f "$F" ] || { echo "No existe $F"; return 1; }
    awk -F'\t' -v b="$BURNIN" -v cab="$primero" '
      NR==1 { nf=NF; if (cab==1) print; next }
      NF==nf && $1 ~ /^[0-9]+$/ { n++; it[n]=$1; li[n]=$0 }
      END { for (i=1;i<=n;i++) if (it[i] > it[n]*b) print li[i] }' "$F" >> "$SAL"
    primero=0
  done
  awk -F'\t' -v OFS='\t' 'NR==1{print; next} {$1=(NR-2)*100; print}' "$SAL" > "$SAL.tmp" && mv "$SAL.tmp" "$SAL"
  echo "$1: $(( $(wc -l < "$SAL") - 1 )) muestras (cadenas: $CADENAS, burnin $BURNIN)"
}
combinar states || exit 1
combinar stoch  || exit 1
NMUES=$(( $(wc -l < "$PRE.states_comb.log") - 1 ))

# ---- Parámetros + plantilla ----
{
  echo "range_fn  = \"${DATA_FP}${RANGE_FN}\""
  echo "tree_fn   = \"${DATA_FP}${TREE_FN}\""
  echo "states_fn = \"$PRE.states_comb.log\""
  echo "stoch_fn  = \"$PRE.stoch_comb.log\""
  echo "out_pre   = \"$PRE\""
  echo "max_areas = $MAX_AREAS"
  cat "$REV"
} > "$PRE.resumen_run.Rev"

cp "$DIR/${JOB}.state_labels.txt" "$RES/" 2>/dev/null

# ---- RevBayes ----
apptainer exec --bind "$PROY":"$PROY" "$SIF" \
  mpirun --mca plm isolated --bind-to none -np 1 rb-mpi "$PRE.resumen_run.Rev" > "$PRE.resumen.log" 2>&1
EXIT_RB=$?

if [ $EXIT_RB -eq 0 ] && [ -s "$PRE.ase.tre" ]; then
  tg "✅ Resumen DEC $MODO listo ($NMUES muestras, cadenas: $CADENAS)
$(ls "$RES" | grep -E 'ase.tre|history.tsv|state_labels' | tr '\n' ' ')
Carpeta: resultados/revbayes/dec_${MODO}_final/resumen_${ETQ}/"
else
  tg "❌ Resumen DEC $MODO falló (código $EXIT_RB)
$(tail -n 5 "$PRE.resumen.log")"
  exit 1
fi
