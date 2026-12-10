# Reconstrucción del hospedero ancestral en RevBayes

Reconstruye el hospedero ancestral (gimnosperma, angiosperma o generalista) sobre la filogenia fechada, con modelos Mk en RevBayes.

| Orden | Archivo | Qué hace |
| --- | --- | --- |
| 1 | `01_codificar_hospederos.R` | Codifica el hospedero de cada OTU, poda los árboles a Thelephoraceae y genera las matrices para RevBayes. |
| 2 | `02_ase_hospederos.Rev` | Script principal: define el modelo, corre el MCMC, reconstruye los estados ancestrales y calcula la verosimilitud marginal. |
| | `modelos/` | Lanzan el script principal, uno por modelo. Los que terminan en `_cronogramas` usan 100 cronogramas en lugar del árbol fijo. |
| | `correr_ase_hospederos.sh` | Corre en SLURM los siete modelos con árbol fijo. |
| 3 | `resumir_cronogramas.Rev` | Resume los estados ancestrales de la corrida sobre cronogramas. |

El modelo final es `modelos/ase_3e_ARD_cronogramas.Rev` (tres estados, tasas distintas).

**Entrada:** cronogramas de `treepl_filogenia_fechada` y base de datos con el hospedero de cada secuencia.
**Salida:** probabilidades posteriores del hospedero en cada nodo. Las tablas y la figura se generan con `figuras/filogenia_fechada_y_reconstruccion_hospedero/resultados_y_figura_hospedero.R`.

**Para correrlos:** los scripts deben estar en `scripts/hospederos/` y los datos en `datos/hospederos/`. El archivo del contenedor de RevBayes está en `DEC_Revbayes/revbayes-mpi.def`.
