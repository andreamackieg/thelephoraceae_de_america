# Filtrado de datos

Curación de las secuencias descargadas y separación de los marcadores ITS y LSU.

| Orden | Archivo | Qué hace |
| --- | --- | --- |
| 1 | `codigo_blastn.txt` | Compara las secuencias con la base de datos de UNITE mediante BLASTn local, para descartar las que no son Thelephoraceae. |
| 2 | `Codigo_arbol_ML.txt` | Alinea las secuencias e infiere un árbol de máxima verosimilitud en RAxML, para detectar las que no se agrupan en Thelephoraceae. |
| 3 | `ITSx` | Elimina las secuencias menores a 350 pb y separa ITS y LSU en archivos FASTA distintos. |

**Entrada:** secuencias en formato FASTA.
**Salida:** `solo_ITS.fasta` y `LSU.fasta`.

**Programas:** BLAST+, MAFFT, MUSCLE5, RAxML v8, FigTree, ITSx y Biopython.

Las rutas de los scripts son de ejemplo y deben ajustarse antes de correrlos.
