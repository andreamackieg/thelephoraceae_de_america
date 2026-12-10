# Biogeografía de Thelephoraceae en América

Este repositorio contiene la metodología para estimar la diversidad de la familia Thelephoraceae (Basidiomycota;Agaricomycetes) en el continente americano mediante unidades taxonómicas operativas (OTUs), y para reconstruir su filogenia fechada y su historia biogeográfica mediante un modelo DEC implementado en RevBayes. Incluye los scripts de cada etapa del análisis.

## Contenido

| Etapa | Carpeta | Qué contiene |
| --- | --- | --- |
| 1 | [filtrado_de_datos]| Curación de secuencias y separación de ITS y LSU. |
| 2 | [clustering_OTUs]| Agrupamiento de secuencias ITS en OTU al 98 % de similitud. |
| 3 | [inferencia_filogenetica]| Concatenación, selección de modelo y árboles de máxima verosimilitud. |
| 4 | [treepl_filogenia_fechada]| Fechado de la filogenia con treePL. |
| 5 | [reconstruccion_hospedero_RevBayes]| Reconstrucción del hospedero ancestral. |
| 6 | [DEC_Revbayes]| Reconstrucción de áreas ancestrales con el modelo DEC. |
| 7 | [figuras]| Scripts de R para las figuras. |

Cada carpeta tiene su propio README con la descripción de los archivos.

## Autora

Andrea Mackie Greene
Posgrado en Ciencias Biológicas, Instituto de Biología, UNAM
