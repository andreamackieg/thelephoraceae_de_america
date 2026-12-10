# =============================================================
# 01 – Codificación de la matriz de hospederos para RevBayes
#      Thelephoraceae: gimnosperma / angiosperma (/ generalista)
# -------------------------------------------------------------
# Salidas (carpeta DIR_SALIDA):
#   arbol_thele_hosp.tre          árbol de medias (treePL) podado a Thelephoraceae (Newick)
#   cronogramas_thele_hosp.trees  N cronogramas bootstrap podados (Newick, uno por línea)
#   hospederos_2estados.nex       0 = gimnosperma, 1 = angiosperma, (01) = generalista, ? = sin dato
#   hospederos_3estados.nex       0 = gimnosperma, 1 = angiosperma, 2 = generalista, ? = sin dato
#   hospederos_codificacion_OTUs.csv   conteos y estado por OTU (para revisar)
#   hospederos_clasificacion.csv       familias/géneros y su clase (para revisar)
# =============================================================
# install.packages(c("ape", "readxl"))

library(ape)

setwd("C:/Users/andre/Documents/filogenia_fechada")

# ---- Ajustes ---------------------------------------------------
ARBOL_MEDIAS <- "its_treePL_fechado_resumen.tre"           # árbol resumen de treePL (formato BEAST/Nexus)
ARCHIVO_BOOT <- "its_boot_fechados_s1e-9.tre"              # 1000 réplicas fechadas con treePL
ruta_hosp    <- "C:/Users/andre/Documents/Mapas_Thelephoraceae/Thelephoraceae_OTUs_98_sin_eucalyptus.xlsx"
COL_OTU      <- NULL            # NULL = detectar la columna que contenga "otu"
COL_FAMILIA  <- "Host family"
COL_HOST     <- "Host"
UMBRAL       <- 0.90            # especialista si > 90 % de registros en un grupo (Varga et al. 2019)
MIN_REG      <- 1               # registros mínimos para codificar un OTU (con menos -> "?")
N_ARBOLES    <- 100             # cronogramas a muestrear
DIR_SALIDA   <- "hospederos_revbayes"
# ----------------------------------------------------------------

dir.create(DIR_SALIDA, showWarnings = FALSE)
salida <- function(f) file.path(DIR_SALIDA, f)

# =============================================================
# 1. Árbol de Thelephoraceae (puntas con "_OTU_")
# =============================================================
leer_arbol <- function(ruta) {
  t <- tryCatch(read.nexus(ruta), error = function(e) NULL)
  if (is.null(t)) t <- read.tree(ruta)
  if (inherits(t, "multiPhylo")) t <- t[[1]]
  t
}
tr0 <- leer_arbol(ARBOL_MEDIAS)
es_the <- grepl("_OTU_", tr0$tip.label)
cat("Puntas totales:", Ntip(tr0), "| Thelephoraceae:", sum(es_the), "\n")

podar <- function(t, etiquetas) {
  s <- keep.tip(t, etiquetas)
  s$root.edge <- NULL
  s$node.label <- NULL                                 # RevBayes no necesita los soportes
  s$edge.length[s$edge.length <= 0] <- 1e-6            # evitar ramas de largo 0
  s
}
sub_tr <- podar(tr0, tr0$tip.label[es_the])
if (!is.monophyletic(tr0, sub_tr$tip.label)) cat("Aviso: Thelephoraceae no es monofilética en el árbol.\n")
cat("Edad de la corona de Thelephoraceae:", round(max(node.depth.edgelength(sub_tr)), 2), "Ma\n")

# Etiquetas seguras para Nexus/Newick (sin espacios, comillas ni signos de puntuación de Newick)
malas <- grepl("[^A-Za-z0-9_.-]", sub_tr$tip.label)
if (any(malas)) stop("Etiquetas con caracteres problemáticos: ", paste(head(sub_tr$tip.label[malas]), collapse = ", "))

write.tree(sub_tr, salida("arbol_thele_hosp.tre"), digits = 10)

# Cronogramas bootstrap podados
if (N_ARBOLES > 0 && file.exists(ARCHIVO_BOOT)) {
  fechados <- read.tree(ARCHIVO_BOOT)
  set.seed(2026)
  usar <- sample(seq_along(fechados), min(N_ARBOLES, length(fechados)))
  boot <- lapply(fechados[usar], podar, etiquetas = sub_tr$tip.label)
  class(boot) <- "multiPhylo"
  # Comprobar que todos comparten la topología del árbol de medias
  misma <- sapply(boot, function(b) all.equal.phylo(b, sub_tr, use.edge.length = FALSE))
  if (!all(misma)) cat("Aviso:", sum(!misma), "cronogramas con topología distinta al árbol de medias.\n")
  write.tree(boot, salida("cronogramas_thele_hosp.trees"), digits = 10)
  cat("Cronogramas guardados:", length(boot), "\n")
}

# =============================================================
# 2. Clasificación de los hospederos (gimnosperma / angiosperma)
# =============================================================
leer_tabla <- function(ruta) {
  if (grepl("\\.xlsx?$", ruta, ignore.case = TRUE))
    as.data.frame(readxl::read_excel(ruta, sheet = 1), check.names = FALSE)
  else read.csv(ruta, stringsAsFactors = FALSE, check.names = FALSE, fileEncoding = "UTF-8-BOM")
}
hosp <- leer_tabla(ruta_hosp)
if (is.null(COL_OTU)) COL_OTU <- grep("otu", names(hosp), ignore.case = TRUE, value = TRUE)[1]
for (cc in c(COL_OTU, COL_FAMILIA, COL_HOST)) if (!cc %in% names(hosp))
  stop("No encuentro la columna '", cc, "'. Columnas: ", paste(names(hosp), collapse = " | "))
cat("Columna de OTU:", COL_OTU, "\n")

id_otu <- function(x) {
  x <- trimws(as.character(x))
  x <- ifelse(grepl("OTU", x, ignore.case = TRUE),
              sub("^.*OTU[_ -]?([A-Za-z0-9.]+).*$", "\\1", x, ignore.case = TRUE), x)
  sub("^0+(?=[0-9])", "", x, perl = TRUE)
}

fam_gimno <- c("Pinaceae", "Cupressaceae", "Taxaceae", "Podocarpaceae", "Araucariaceae",
               "Taxodiaceae", "Sciadopityaceae", "Cephalotaxaceae", "Ephedraceae", "Gnetaceae",
               "Welwitschiaceae", "Zamiaceae", "Cycadaceae", "Stangeriaceae", "Ginkgoaceae")
fam_angio_viejas <- c("Leguminosae", "Compositae", "Gramineae", "Palmae", "Cruciferae",
                      "Umbelliferae", "Labiatae", "Guttiferae",
                      "Salicacea", "Orcidaceae")            # erratas presentes en el Excel
# Familias que terminan en -aceae y no son angiospermas (helechos, licófitas, briofitas y hongos)
fam_no_semilla <- c("Polypodiaceae", "Pteridaceae", "Dryopteridaceae", "Aspleniaceae",
                    "Dennstaedtiaceae", "Blechnaceae", "Cyatheaceae", "Dicksoniaceae",
                    "Thelypteridaceae", "Athyriaceae", "Osmundaceae", "Gleicheniaceae",
                    "Hymenophyllaceae", "Lygodiaceae", "Equisetaceae", "Lycopodiaceae",
                    "Selaginellaceae", "Isoetaceae", "Ophioglossaceae", "Psilotaceae",
                    "Polytrichaceae", "Sphagnaceae", "Bryaceae", "Dicranaceae", "Hypnaceae",
                    "Pottiaceae", "Mniaceae", "Marchantiaceae", "Lophocoleaceae",
                    "Russulaceae", "Boletaceae", "Amanitaceae", "Cortinariaceae",
                    "Inocybaceae", "Thelephoraceae", "Bankeraceae", "Atheliaceae")
gen_gimno <- c("Pinus", "Abies", "Picea", "Pseudotsuga", "Tsuga", "Larix", "Cedrus", "Keteleeria",
               "Juniperus", "Cupressus", "Hesperocyparis", "Taxodium", "Thuja", "Sequoia",
               "Sequoiadendron", "Calocedrus", "Chamaecyparis", "Callitropsis", "Taxus", "Torreya",
               "Podocarpus", "Prumnopitys", "Retrophyllum", "Araucaria", "Agathis", "Ephedra", "Zamia")
gen_angio <- c("Quercus", "Salix", "Populus", "Dryas", "Betula", "Alnus", "Fagus", "Nothofagus",
               "Coccoloba", "Eucalyptus", "Carya", "Juglans", "Tilia", "Castanea", "Corylus", "Carpinus")

clasificar_fam <- function(f) {
  f <- sub("[ (].*$", "", trimws(f))
  ifelse(f %in% fam_no_semilla, NA,
  ifelse(f %in% fam_gimno | f %in% gen_gimno, "G",
  ifelse(grepl("aceae$", f) | f %in% fam_angio_viejas | f %in% gen_angio, "A", NA)))
}

otu_h <- id_otu(hosp[[COL_OTU]])
fam_l <- strsplit(as.character(hosp[[COL_FAMILIA]]), "[;,/|&]| y | and ")
fam_l[lengths(fam_l) == 0] <- NA                       # celdas vacías: conservar la fila
largo <- data.frame(fila = rep(seq_len(nrow(hosp)), lengths(fam_l)),
                    otu  = rep(otu_h, lengths(fam_l)),
                    fam  = trimws(unlist(fam_l)), stringsAsFactors = FALSE)
largo$clase <- clasificar_fam(largo$fam)
sin_fam <- setdiff(seq_len(nrow(hosp)), largo$fila[!is.na(largo$clase)])
if (length(sin_fam)) {
  g_host <- sub("[ _].*$", "", trimws(as.character(hosp[[COL_HOST]][sin_fam])))
  largo <- rbind(largo, data.frame(fila = sin_fam, otu = otu_h[sin_fam],
                                   fam = paste0("(género) ", g_host),
                                   clase = ifelse(g_host %in% gen_gimno, "G",
                                           ifelse(g_host %in% gen_angio, "A", NA)),
                                   stringsAsFactors = FALSE))
}

tab <- aggregate(fila ~ fam + clase,
                 data = transform(largo, clase = ifelse(is.na(clase), "sin clasificar", clase)),
                 FUN = length)
names(tab)[3] <- "registros"
tab$clase <- c(G = "Gimnosperma", A = "Angiosperma", "sin clasificar" = "sin clasificar")[tab$clase]
tab <- tab[order(tab$clase, -tab$registros), ]
write.csv(tab, salida("hospederos_clasificacion.csv"), row.names = FALSE)
cat("\nRegistros por clase:\n"); print(tapply(tab$registros, tab$clase, sum))
cat("Revisa 'sin clasificar' en", salida("hospederos_clasificacion.csv"), "\n")

# Una fila (registro) cuenta una sola vez por clase aunque liste varias familias del mismo grupo
largo <- unique(largo[!is.na(largo$clase), c("fila", "otu", "clase")])

# =============================================================
# 3. Codificación por OTU
# =============================================================
nG <- tapply(largo$clase == "G", largo$otu, sum)
nA <- tapply(largo$clase == "A", largo$otu, sum)
fG <- nG / (nG + nA)
estado <- ifelse(fG > UMBRAL, "G", ifelse(fG < 1 - UMBRAL, "A", "Gen"))
estado[(nG + nA) < MIN_REG] <- NA

otu_tip <- id_otu(sub_tr$tip.label)
est_tip <- unname(estado[otu_tip])                     # NA = sin dato
cod <- data.frame(punta = sub_tr$tip.label, otu = otu_tip,
                  n_gimno = as.integer(nG[otu_tip]), n_angio = as.integer(nA[otu_tip]),
                  frac_gimno = round(as.numeric(fG[otu_tip]), 3),
                  estado = ifelse(is.na(est_tip), "?", est_tip), stringsAsFactors = FALSE)
cod$n_gimno[is.na(cod$n_gimno)] <- 0; cod$n_angio[is.na(cod$n_angio)] <- 0
write.csv(cod, salida("hospederos_codificacion_OTUs.csv"), row.names = FALSE)

cat("\nCodificación de las", nrow(cod), "puntas de Thelephoraceae:\n")
print(table(factor(cod$estado, levels = c("G", "A", "Gen", "?"))))
cat("Puntas con un solo registro (codificación poco informativa):",
    sum(cod$n_gimno + cod$n_angio == 1), "\n")
if (all(cod$estado == "?")) stop("Ningún OTU del Excel coincide con las puntas del árbol.")

# =============================================================
# 4. Matrices Nexus (formato "Standard" de RevBayes)
# =============================================================
escribir_nexus <- function(archivo, taxa, codigos, simbolos, nota) {
  ancho <- max(nchar(taxa)) + 2
  lin <- c("#NEXUS", "",
           paste0("[ ", nota, " ]"), "",
           "BEGIN DATA;",
           sprintf("  DIMENSIONS NTAX=%d NCHAR=1;", length(taxa)),
           sprintf("  FORMAT DATATYPE=STANDARD SYMBOLS=\"%s\" MISSING=? GAP=-;", simbolos),
           "  MATRIX",
           sprintf("    %s%s", formatC(taxa, width = -ancho), codigos),
           "  ;", "END;", "")
  writeLines(lin, archivo)
}
cod2 <- c(G = "0", A = "1", Gen = "(01)", "?" = "?")[cod$estado]
cod3 <- c(G = "0", A = "1", Gen = "2",    "?" = "?")[cod$estado]
escribir_nexus(salida("hospederos_2estados.nex"), cod$punta, cod2, "01",
               "0 = gimnosperma, 1 = angiosperma, (01) = generalista (ambiguo), ? = sin dato")
escribir_nexus(salida("hospederos_3estados.nex"), cod$punta, cod3, "012",
               "0 = gimnosperma, 1 = angiosperma, 2 = generalista, ? = sin dato")

cat("\nArchivos listos en", normalizePath(DIR_SALIDA), ":\n ",
    paste(list.files(DIR_SALIDA), collapse = "\n  "), "\n")
