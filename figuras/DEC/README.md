# Figuras del DEC

| Archivo | Figura |
| --- | --- |
| `areas_DEC_v2.R` | Construye las seis áreas y su mapa. Genera el archivo de polígonos que usan los demás scripts. |
| `00_comun.R` | Rutas, colores y funciones compartidas. No se corre solo: lo cargan los tres scripts siguientes. |
| `01_circular.R` | Árbol circular con las áreas ancestrales. |
| `02_rectangular.R` | Figura suplementaria: árbol rectangular con los nombres de las secuencias. |
| `03_historia.R` | Mapas paleogeográficos con las dispersiones de cada periodo y figuras de clados seleccionados. |

Los cuatro scripts numerados deben estar en la misma carpeta; su ruta se indica en `dir_scripts`.

**Entrada:** resultados de `DEC_Revbayes` (`.ase.tre` y `.state_labels.txt`) y capas de provincias biogeográficas de Morrone et al. (2022) y Romano (2017).
