# Inferencia filogenética

Concatenación de marcadores, selección de modelo e inferencia de los árboles de máxima verosimilitud (ML) en IQ-TREE.

## Matriz concatenada (ITS, LSU y RPB2)

| Archivo | Qué hace |
| --- | --- |
| `concatenar` | Une los alineamientos en una sola matriz con AMAS y genera el archivo de particiones. |
| `Seleccion de modelo IQtree` | Selecciona el esquema de partición y los modelos de sustitución con ModelFinder. |

## Árbol de ITS usado en treePL (`ML_IQTREE`)

| Orden | Archivo | Qué hace |
| --- | --- | --- |
| 1 | `iqtree_modelo.sh` | Selecciona el modelo de sustitución con ModelFinder. |
| 2 | `paso1_arbol.sh` | Infiere el árbol ML con el árbol de restricción y calcula el soporte (UFBoot y SH-aLRT). |
| 3 | `paso2_bootstrap.sh` | Genera las réplicas de bootstrap no paramétrico con la topología fija. |
| | `restriccion_backbone.nwk` | Árbol de restricción que usa `paso1_arbol.sh`. |
| | `iqtree3.def` | Archivo de definición del contenedor de Apptainer con IQ-TREE. |

El árbol ML y las réplicas son la entrada de `treepl_filogenia_fechada`.

**Para correrlos:** los `.sh` están escritos para un clúster con SLURM. Esperan los datos en `datos/`, los scripts en `scripts/ML_IQTREE/` y un archivo `secrets.env` para los avisos de Telegram (ver `treepl_filogenia_fechada/secrets.env.example`). Las rutas y la partición deben ajustarse.
