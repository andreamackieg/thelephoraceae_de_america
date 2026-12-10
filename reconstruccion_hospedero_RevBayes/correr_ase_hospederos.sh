#!/bin/bash
#SBATCH --job-name=ase_hosp
#SBATCH --output=logs/ase_hosp_%A_%a.out
#SBATCH --error=logs/ase_hosp_%A_%a.err
#SBATCH --array=0-6
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=2-00:00:00
# -------------------------------------------------------------
# Corre los 7 modelos de hospedero ancestral en paralelo (uno por tarea del arreglo).
# Los parámetros están en cada lanzador .Rev; este .sh solo elige cuál correr.
#   cd ~/thelephoraceae && sbatch scripts/hospederos/correr_ase_hospederos.sh
# -------------------------------------------------------------
cd ~/thelephoraceae
mkdir -p logs resultados/hospederos

SIF=~/contenedores/revbayes/revbayes-mpi.sif
RB=rb-mpi            # nombre del ejecutable dentro del contenedor

LANZADORES=(scripts/hospederos/modelos/ase_2e_ER.Rev
            scripts/hospederos/modelos/ase_2e_ARD.Rev
            scripts/hospederos/modelos/ase_2e_IRR_GA.Rev
            scripts/hospederos/modelos/ase_2e_IRR_AG.Rev
            scripts/hospederos/modelos/ase_3e_ER.Rev
            scripts/hospederos/modelos/ase_3e_ARD.Rev
            scripts/hospederos/modelos/ase_3e_ORD.Rev)

L=${LANZADORES[$SLURM_ARRAY_TASK_ID]}
echo "Tarea $SLURM_ARRAY_TASK_ID: $L  ($(date))"
apptainer exec "$SIF" $RB "$L"
echo "Terminó: $(date)"
