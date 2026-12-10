# DEC en RevBayes

Reconstruye las áreas ancestrales de Thelephoraceae en América con el modelo de dispersión-extinción-cladogénesis (DEC).

| Archivo | Qué hace |
| --- | --- |
| `DEC_cronogramas.Rev` | Análisis principal: DEC sobre uno de los 10 cronogramas. |
| `dec_cronogramas.sh` | Corre en SLURM el análisis anterior para los 10 cronogramas. |
| `DEC_fijo.Rev` | DEC sobre el árbol de edades medias, para comparar. |
| `dec.sh` | Corre en SLURM `DEC_fijo.Rev`. |
| `DEC_resumen.Rev` y `resumen_dec.sh` | Juntan las cadenas y resumen los estados ancestrales y los mapas estocásticos. |
| `pruebas/` | Pruebas de configuración de núcleos en el clúster. |
| `revbayes-mpi.def` | Archivo de definición del contenedor de Apptainer con RevBayes y MPI. |

**Entrada:** cronogramas podados a Thelephoraceae (ver `treepl_filogenia_fechada`) y matriz de distribución de las OTU en seis áreas.
**Salida:** áreas ancestrales de cada nodo. Se grafican en `figuras/DEC`.

**Para correrlos:** los `.sh` están escritos para un clúster con SLURM. Esperan los scripts en `scripts/revbayes/`, los datos en `datos/DEC/` y un archivo `secrets.env` para los avisos de Telegram (ver `treepl_filogenia_fechada/secrets.env.example`). Las rutas y la partición deben ajustarse.
