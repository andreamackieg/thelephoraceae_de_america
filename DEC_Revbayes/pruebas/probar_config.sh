#!/bin/bash
# =========================================================
# Prueba de configuraciones de núcleos (árbol fijo)
# Todas con: 4 corridas, anc_freq = 100, 30 generaciones.
#
#   A) -n 4 -c 2 : 4 tareas SLURM de 2 CPUs (8 CPUs), 4 procesos
#   B) -n 1 -c 8 : 1 tarea SLURM de 8 CPUs,
#                  con los 4 procesos de RevBayes dentro de ella
#
# Uso (desde ~/thelephoraceae):
#   bash scripts/revbayes/probar_config.sh A
#   bash scripts/revbayes/probar_config.sh B
# El ✅ de Telegram trae s/gen y la configuración.
# =========================================================
C=$1
cd ~/thelephoraceae || exit 1
BASE=scripts/revbayes/DEC_fijo.Rev
[ -f "$BASE" ] || { echo "No existe $BASE"; exit 1; }

case "$C" in
  A) SB="-n 4 -c 2"; NPROC=4; EXTRA="--mca plm isolated --bind-to none" ;;
  B) SB="-n 1 -c 8"; NPROC=4; EXTRA="--mca plm isolated --bind-to none --oversubscribe" ;;
  *) echo "Uso: bash scripts/revbayes/probar_config.sh A|B"; exit 1 ;;
esac

ET=config_${C}
REV=scripts/revbayes/DEC_${ET}.Rev
sed -E \
  -e "s#^out_fp( *)= .*#out_fp\1= \"/home/ib/amackie/thelephoraceae/resultados/revbayes/prueba_config/${ET}/\"#" \
  -e "s#^job_str( *)= .*#job_str\1= \"DEC_${ET}\"#" \
  -e "s#^n_runs( *)= *[0-9]+#n_runs\1= 4#" \
  -e "s#^n_gens( *)= *[0-9]+#n_gens\1= 30#" \
  -e "s#^anc_freq( *)= *[0-9]+#anc_freq\1= 100#" \
  "$BASE" > "$REV"

echo "== Configuración $C: sbatch $SB | $NPROC procesos de RevBayes"
grep -E "^(job_str|n_runs|n_gens|anc_freq)" "$REV"
MODO=$ET NP=$NPROC MPI_EXTRA="$EXTRA" sbatch $SB --mem=16G --time=12:00:00 -J "$ET" scripts/revbayes/dec_prueba.sh
