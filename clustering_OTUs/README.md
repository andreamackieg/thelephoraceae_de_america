# Clustering de OTU

Agrupa las secuencias ITS filtradas en OTU con un umbral de 98 % de similitud.

| Archivo | Qué hace |
| --- | --- |
| `OTUs_vsearch` | Corre el clustering en VSEARCH, genera la tabla que indica a qué OTU pertenece cada secuencia y etiqueta los centroides con su número de OTU. |

**Entrada:** `solo_ITS.fasta` (ver `filtrado_de_datos`).
**Salida:** centroides etiquetados (una secuencia representativa por OTU), archivo `.uc` y tabla de pertenencia `.tsv`.

**Programa:** VSEARCH.

Uso: ajustar `INPUT` y `OUTDIR` al inicio del script y correr `bash OTUs_vsearch`.
