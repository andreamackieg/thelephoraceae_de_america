# =============================================================
# Hospedero ancestral de Thelephoraceae: resultados y figura
#
# Lee los resultados de la reconstrucción en RevBayes (modelo Mk)
# y genera:
#   PARTE A. Tablas
#     1. Selección de modelos (factores de Bayes)
#     2. Convergencia (tamaño efectivo de muestra)
#     3. Tasas de transición
#     4. Tiempo medio de permanencia en cada hospedero
#     5. Distribución estacionaria
#     6. Hospedero observado en las OTU actuales
#     7. Hospedero en el nodo corona
#     8. Cambios de hospedero en el tiempo (mapeo estocástico)
#   PARTE B. Figura
#     Filogenia fechada circular con el hospedero ancestral y la
#     distribución de cada OTU en las seis áreas del DEC
#
# Estados: 0 = gimnosperma, 1 = angiosperma, 2 = generalista
# =============================================================
# Paquetes de CRAN: ape, coda, phytools, ggplot2, ggnewscale
# Paquetes de Bioconductor: treeio, ggtree, ggtreeExtra

library(ape)
library(coda)
library(treeio)
library(ggtree)
library(ggtreeExtra)
library(ggnewscale)
library(ggplot2)

setwd("C:/Users/andre/Documents/filogenia_fechada")

# ---- Archivos --------------------------------------------------
DIR_RES    <- "resultados_hospederos"                      # resultados de RevBayes
ETIQUETA   <- "hosp_3e_ARD"                                # modelo elegido, con árbol fijo
ASE_FINAL  <- "hosp_3e_ARD_cronogramas_ral_ase.tree"       # reconstrucción sobre 100 cronogramas
CODIF      <- "hospederos_revbayes/hospederos_codificacion_OTUs.csv"   # salida de 01_codificar_hospederos.R
CRONOGRAMA <- "its_treePL_fechado_resumen.tre"             # edades medias e intervalos del 95 %
ruta_areas <- "C:/Users/andre/Documents/DEC/Codificacion_areas/areas_DEC_v2.nex"   # matriz de áreas del DEC
DIR_TAB    <- "tablas_hospederos"                          # carpeta de salida de las tablas

# ---- Parámetros ------------------------------------------------
BURNIN      <- 0.25   # fracción inicial de cada corrida que se descarta
EDAD_KPG    <- 66     # límite Cretácico–Paleógeno (Ma)
min_puntas  <- 150    # gráfica de pastel en los nodos con al menos estas puntas
radio_pie   <- 0.022  # tamaño de los pasteles (fracción del radio total)
ANG_ABIERTO <- 22     # grados que ocupa la escala geológica
IDIOMA      <- "es"   # idioma de la figura: "es" (español) o "en" (inglés)

# ---- Funciones y constantes compartidas ------------------------
dir.create(DIR_TAB, showWarnings = FALSE)
res <- function(f) file.path(DIR_RES, f)
tab <- function(f) file.path(DIR_TAB, f)
tx  <- function(es, en) if (identical(IDIOMA, "en")) en else es

ESTADOS <- c("Gimnosperma", "Angiosperma", "Generalista")
# Orden de las tasas en RevBayes (fnFreeK: por filas, sin la diagonal)
TASAS <- c("G->A", "G->Gen", "A->G", "A->Gen", "Gen->G", "Gen->A")

hpd     <- function(v) HPDinterval(as.mcmc(v))[1, ]
resumen <- function(v) c(media = mean(v), mediana = median(v),
                         HPD95_inf = hpd(v)[[1]], HPD95_sup = hpd(v)[[2]])

# Probabilidad posterior de cada estado en cada nodo
prob_nodos <- function(archivo) {
  a <- treeio::read.beast(archivo); ph <- a@phylo; d <- as.data.frame(a@data)
  P <- matrix(0, Ntip(ph) + ph$Nnode, 3, dimnames = list(NULL, ESTADOS))
  for (k in 1:3) {
    s <- paste0("anc_state_", k)
    if (!s %in% names(d)) next
    st <- as.character(d[[s]])
    pr <- suppressWarnings(as.numeric(as.character(d[[paste0(s, "_pp")]])))
    nd <- as.integer(d$node)
    for (j in 1:3) {
      i <- which(st == as.character(j - 1) & !is.na(pr))
      if (length(i)) P[cbind(nd[i], j)] <- P[cbind(nd[i], j)] + pr[i]
    }
  }
  list(arbol = ph, P = P, raiz = Ntip(ph) + 1)
}


# #############################################################
# PARTE A. TABLAS
# #############################################################

# =============================================================
# 1. Selección de modelos (stepping stone)
#    2 ln BF = 2 (lnML del mejor modelo - lnML del otro modelo)
#    Kass y Raftery (1995): 0–2 no concluyente, 2–6 positivo,
#    6–10 fuerte, > 10 muy fuerte
#    Solo se comparan modelos con el mismo número de estados y el mismo árbol
# =============================================================
arch_ml <- list.files(DIR_RES, pattern = "^ml_hosp_.*\\.txt$", full.names = TRUE)
ml <- do.call(rbind, lapply(arch_ml, function(f) {
  d <- suppressWarnings(read.table(f, sep = "\t", stringsAsFactors = FALSE))
  data.frame(analisis = d[1, 1], lnML = as.numeric(d[1, 2]))
}))
ml$estados <- sub("^hosp_([23])e_.*$", "\\1", ml$analisis)
ml$arbol   <- ifelse(grepl("_cronogramas", ml$analisis), "cronogramas", "fijo")
ml$modelo  <- sub("_cronogramas.*$", "", sub("^hosp_[23]e_", "", ml$analisis))
ml <- do.call(rbind, lapply(split(ml, paste(ml$estados, ml$arbol)), function(d) {
  d <- d[order(-d$lnML), ]
  d$`2lnBF_vs_mejor` <- 2 * (max(d$lnML) - d$lnML)
  d$apoyo <- as.character(cut(d$`2lnBF_vs_mejor`, c(-Inf, 1e-9, 2, 6, 10, Inf),
                              labels = c("mejor modelo", "no concluyente", "positivo", "fuerte", "muy fuerte")))
  d
}))
cat("\n==== 1. Selección de modelos ====\n")
print(ml[, c("estados", "arbol", "modelo", "lnML", "2lnBF_vs_mejor", "apoyo")], row.names = FALSE, digits = 6)
write.csv(ml, tab("1_seleccion_modelos.csv"), row.names = FALSE)


# =============================================================
# 2. Convergencia
# =============================================================
corridas <- lapply(1:2, function(r) {
  d <- read.table(res(sprintf("%s_run_%d.log", ETIQUETA, r)), header = TRUE, sep = "\t", check.names = FALSE)
  d[-seq_len(floor(nrow(d) * BURNIN)), ]
})
cols_tasa <- grep("^rate\\[", names(corridas[[1]]), value = TRUE)
ess <- sapply(corridas, function(d) effectiveSize(d[, c("Posterior", "Likelihood", cols_tasa)]))
colnames(ess) <- c("ESS_corrida_1", "ESS_corrida_2")
conv <- data.frame(parametro = rownames(ess), round(ess),
                   media_corrida_1 = sapply(rownames(ess), function(p) mean(corridas[[1]][[p]])),
                   media_corrida_2 = sapply(rownames(ess), function(p) mean(corridas[[2]][[p]])),
                   row.names = NULL)
cat("\n==== 2. Convergencia (", ETIQUETA, ") ====\n", sep = "")
print(conv, row.names = FALSE, digits = 4)
cat("Todos los ESS >= 200:", all(ess >= 200), "| muestras por corrida tras burn-in:", nrow(corridas[[1]]), "\n")
write.csv(conv, tab("2_convergencia.csv"), row.names = FALSE)

x <- do.call(rbind, corridas)                    # posterior combinada


# =============================================================
# 3. Tasas de transición (cambios por linaje por Ma)
# =============================================================
tasa <- function(k) { nm <- sprintf("rate[%d]", k); if (nm %in% names(x)) x[[nm]] else rep(0, nrow(x)) }
R <- sapply(1:6, tasa); colnames(R) <- TASAS
tab_tasas <- data.frame(transicion = TASAS, t(apply(R, 2, resumen)), row.names = NULL)
tab_tasas <- tab_tasas[order(-tab_tasas$media), ]
cat("\n==== 3. Tasas de transición (cambios / linaje / Ma) ====\n")
print(tab_tasas, row.names = FALSE, digits = 3)
write.csv(tab_tasas, tab("3_tasas_transicion.csv"), row.names = FALSE)


# =============================================================
# 4. Tiempo medio de permanencia
#    Inverso de la suma de las tasas de salida de cada estado: 1 / (q_ij + q_ik)
# =============================================================
salida <- cbind(Gimnosperma = R[, "G->A"]   + R[, "G->Gen"],
                Angiosperma = R[, "A->G"]   + R[, "A->Gen"],
                Generalista = R[, "Gen->G"] + R[, "Gen->A"])
perm <- 1 / salida
tab_perm <- data.frame(estado = ESTADOS, tasa_salida_media = colMeans(salida),
                       t(apply(perm, 2, resumen)), row.names = NULL)
names(tab_perm)[3:6] <- paste0("permanencia_", c("media_Ma", "mediana_Ma", "HPD95_inf", "HPD95_sup"))
p_AG <- mean(perm[, "Angiosperma"] > perm[, "Gimnosperma"])
p_AGen <- mean(perm[, "Angiosperma"] > perm[, "Generalista"])
cat("\n==== 4. Tiempo medio de permanencia en cada estado ====\n")
print(tab_perm, row.names = FALSE, digits = 3)
cat(sprintf("P(permanencia angio > gimno) = %s | P(angio > generalista) = %s  (n = %d muestras)\n",
            ifelse(p_AG == 1, paste0("> ", 1 - 1 / nrow(x)), round(p_AG, 4)),
            ifelse(p_AGen == 1, paste0("> ", 1 - 1 / nrow(x)), round(p_AGen, 4)), nrow(x)))
write.csv(tab_perm, tab("4_permanencia.csv"), row.names = FALSE)


# =============================================================
# 5. Distribución estacionaria
#    Proporción esperada de linajes en cada estado a largo plazo
#    (vector pi tal que pi Q = 0), calculada en cada muestra de la posterior
# =============================================================
estacionaria <- function(r) {
  Q <- matrix(0, 3, 3)
  Q[1, 2] <- r[1]; Q[1, 3] <- r[2]; Q[2, 1] <- r[3]; Q[2, 3] <- r[4]; Q[3, 1] <- r[5]; Q[3, 2] <- r[6]
  diag(Q) <- -rowSums(Q)
  e <- eigen(t(Q)); v <- Re(e$vectors[, which.min(abs(e$values))]); v / sum(v)
}
PI <- t(apply(R, 1, estacionaria)); colnames(PI) <- ESTADOS
tab_pi <- data.frame(estado = ESTADOS, t(apply(PI, 2, resumen)), row.names = NULL)
cat("\n==== 5. Distribución estacionaria (proporción esperada a largo plazo) ====\n")
print(tab_pi, row.names = FALSE, digits = 3)
write.csv(tab_pi, tab("5_distribucion_estacionaria.csv"), row.names = FALSE)


# =============================================================
# 6. Hospedero observado en las OTU actuales
# =============================================================
if (file.exists(CODIF)) {
  cod <- read.csv(CODIF, stringsAsFactors = FALSE)
  obs <- table(factor(c(G = "Gimnosperma", A = "Angiosperma", Gen = "Generalista")[cod$estado], levels = ESTADOS))
  tab_obs <- data.frame(estado = ESTADOS, OTU = as.integer(obs),
                        proporcion_con_dato = round(as.numeric(obs) / sum(obs), 3))
  cat("\n==== 6. OTU actuales por estado (puntas con dato; sin dato:", sum(cod$estado == "?"), ") ====\n")
  print(tab_obs, row.names = FALSE)
  write.csv(tab_obs, tab("6_puntas_observadas.csv"), row.names = FALSE)
} else cat("\nNo se encontró", CODIF, "\n")


# =============================================================
# 7. Hospedero en el nodo corona de Thelephoraceae
# =============================================================
corona <- do.call(rbind, lapply(c(fijo = paste0(ETIQUETA, "_ase.tree"), cronogramas = ASE_FINAL), function(f) {
  if (!file.exists(res(f))) return(NULL)
  pn <- prob_nodos(res(f)); pn$P[pn$raiz, ]
}))
cat("\n==== 7. Corona de Thelephoraceae: probabilidad posterior de cada hospedero ====\n")
print(round(corona, 3))
write.csv(data.frame(arbol = rownames(corona), round(corona, 4)), tab("7_corona.csv"), row.names = FALSE)


# =============================================================
# 8. Cambios de hospedero en el tiempo (mapeo estocástico, árbol fijo)
#    Mapa resumido: estado más probable en cada segmento de rama
# =============================================================
arch_map <- res(paste0(ETIQUETA, "_mapeo_caracter.tree"))
if (file.exists(arch_map) && requireNamespace("phytools", quietly = TRUE)) {
  sm <- phytools::read.simmap(file = arch_map, format = "phylip")
  H  <- phytools::nodeHeights(sm); edad_raiz <- max(H)
  cambios <- do.call(rbind, lapply(seq_along(sm$maps), function(i) {
    m <- sm$maps[[i]]; if (length(m) < 2) return(NULL)
    st <- names(m); ini <- H[i, 1] + cumsum(m)            # posición (desde la raíz) al final de cada segmento
    j <- which(st[-1] != st[-length(st)])
    if (!length(j)) return(NULL)
    data.frame(rama = i, de = st[j], a = st[j + 1], edad_Ma = edad_raiz - ini[j])
  }))
  lab <- setNames(c("G", "A", "Gen"), c("0", "1", "2"))
  # Tiempo total de rama en cada estado
  t_estado <- tapply(unlist(sm$maps), names(unlist(sm$maps)), sum)
  t_estado <- data.frame(estado = ESTADOS[as.integer(names(t_estado)) + 1],
                         Ma_de_rama = as.numeric(t_estado),
                         proporcion = round(as.numeric(t_estado) / sum(t_estado), 3))
  cat("\n==== 8a. Tiempo total de rama en cada estado (mapa resumido) ====\n")
  print(t_estado, row.names = FALSE, digits = 4)
  write.csv(t_estado, tab("8a_tiempo_rama_por_estado.csv"), row.names = FALSE)
  if (!is.null(cambios) && nrow(cambios)) {
    cambios$tipo    <- paste0(lab[cambios$de], "->", lab[cambios$a])
    cambios$periodo <- ifelse(cambios$edad_Ma > EDAD_KPG, "antes del K-Pg (>66 Ma)", "después del K-Pg (<=66 Ma)")
    tab_camb <- as.data.frame.matrix(table(cambios$tipo, cambios$periodo))
    tab_camb$total <- rowSums(tab_camb)
    tab_camb$edad_media_Ma <- round(tapply(cambios$edad_Ma, cambios$tipo, mean)[rownames(tab_camb)], 1)
    cat("\n==== 8b. Cambios de hospedero en el mapa resumido (número y momento) ====\n")
    print(tab_camb)
    write.csv(cbind(tipo = rownames(tab_camb), tab_camb), tab("8b_cambios_por_tipo_y_periodo.csv"), row.names = FALSE)
    write.csv(cambios, tab("8c_lista_de_cambios.csv"), row.names = FALSE)
  } else cat("\nEl mapa resumido no tiene cambios de hospedero\n")
} else cat("\nFalta", arch_map, "o el paquete phytools\n")

cat("\nTablas guardadas en", normalizePath(DIR_TAB), "\n")


# #############################################################
# PARTE B. FIGURA
# #############################################################

# =============================================================
# 9. Árbol fechado: órdenes, géneros y orden de los clados
# =============================================================
genero_de <- function(x) {
  x <- sub("^_R_", "", x)
  x <- sub("^[A-Z]{1,2}[0-9]{5,}_", "", x)
  x <- sub("^(Uncultured|uncultured)_", "", x)
  g <- sub("_.*", "", x)
  g[g == "Tomentella"] <- "Thelephora"
  g
}
THELE <- "Thelephorales (Thelephoraceae)"
ordenes <- list(
  Hymenochaetales = c("Hymenochaete", "Fuscoporia", "Inonotus", "Xanthoporia"),
  Corticiales     = c("Dendrocorticium", "Erythricium", "Punctularia", "Punctulariopsis",
                      "Limonomyces", "Vuilleminia", "Waitea"),
  Russulales      = c("Russula", "Lactarius", "Lactifluus", "Peniophora", "Vararia", "Xenasmatella"),
  Boletales       = c("Boletus", "Neoboletus", "Paxillus", "Scleroderma", "Suillus", "Rhizopogon"),
  Polyporales     = c("Trametes", "Ganoderma", "Amauroderma")
)
asignar_orden <- function(lab) {
  g <- genero_de(lab)
  o <- ifelse(grepl("_OTU_", lab), THELE, "Otro")
  for (k in names(ordenes)) o[g %in% ordenes[[k]]] <- k
  o
}

# Los clados se rotan para la figura; la topología y las edades no cambian
td0 <- read.beast(CRONOGRAMA)
tr0 <- as.phylo(td0)
n   <- Ntip(tr0)

orden_plot <- c("Hymenochaetales", "Corticiales", "Russulales", THELE, "Polyporales", "Boletales")
o0  <- asignar_orden(tr0$tip.label)
tc  <- reorder(tr0, "cladewise")
pos <- tc$edge[tc$edge[, 2] <= n, 2]
rk  <- match(o0[pos], orden_plot)
constr <- tr0$tip.label[pos][order(rk, seq_along(rk))]

sub_the <- ladderize(extract.clade(tr0, getMRCA(tr0, tr0$tip.label[o0 == THELE])), right = FALSE)
sc  <- reorder(sub_the, "cladewise")
the_orden <- sub_the$tip.label[sc$edge[sc$edge[, 2] <= Ntip(sub_the), 2]]
es_the <- constr %in% the_orden

armar <- function(inv_todo, inv_the) {
  th <- if (inv_the) rev(the_orden) else the_orden
  cc <- constr; cc[es_the] <- th
  if (inv_todo) cc <- rev(cc)
  rotateConstr(tr0, cc)
}
revisar <- function(t) {
  yb <- ggtree(t, ladderize = FALSE)$data
  ob <- asignar_orden(t$tip.label)
  my <- function(l) mean(yb$y[yb$isTip & yb$label %in% l])
  ok1 <- my(t$tip.label[ob == "Boletales"]) > my(t$tip.label[ob == "Hymenochaetales"])
  corona <- getMRCA(t, t$tip.label[ob == THELE])
  ch <- t$edge[t$edge[, 1] == corona, 2]
  tips_ch <- lapply(ch, function(h) if (h <= Ntip(t)) t$tip.label[h] else extract.clade(t, h)$tip.label)
  tam <- lengths(tips_ch)
  ok2 <- my(tips_ch[[which.min(tam)]]) < my(tips_ch[[which.max(tam)]])
  ok1 && ok2
}
for (cmb in list(c(FALSE, FALSE), c(TRUE, FALSE), c(FALSE, TRUE), c(TRUE, TRUE))) {
  tr <- armar(cmb[1], cmb[2])
  if (revisar(tr)) break
}
cat("Orden de los clados correcto:", revisar(tr), "\n")

po <- reorder(tr, "postorder")$edge
rep_tip <- integer(n + tr$Nnode); rep_tip[1:n] <- 1:n
for (i in seq_len(nrow(po))) rep_tip[po[i, 1]] <- rep_tip[po[i, 2]]
nodos_int <- (n + 1):(n + tr$Nnode)
hijos <- split(tr$edge[, 2], tr$edge[, 1])[as.character(nodos_int)]
a <- tr$tip.label[sapply(hijos, function(h) rep_tip[h[1]])]
b <- tr$tip.label[sapply(hijos, function(h) rep_tip[h[2]])]
M <- mrca(tr0)
viejo <- M[cbind(match(a, rownames(M)), match(b, colnames(M)))]
bt0 <- branching.times(tr0); bt1 <- branching.times(tr)
cat("Diferencia máxima de edades tras reordenar:",
    signif(max(abs(bt1[as.character(nodos_int)] - bt0[as.character(viejo)])), 3), "(debe ser ~0)\n")

d0 <- as_tibble(td0)
td <- as.treedata(tr)
td@data <- tibble::tibble(node = nodos_int,
                          height_0.95_HPD = d0$height_0.95_HPD[match(viejo, d0$node)])

prof <- node.depth.edgelength(tr)
edad_raiz <- max(prof)
gen <- genero_de(tr$tip.label)
orden_tip <- asignar_orden(tr$tip.label)
cat("Puntas sin orden:", sum(orden_tip == "Otro"), "(debe ser 0)\n")
tt <- function(o) tr$tip.label[orden_tip %in% o]

gen_the <- ifelse(orden_tip != THELE, NA,
                  ifelse(gen %in% c("Thelephora", "Odontia"), gen, "Otro género"))

# ---- Colores ---------------------------------------------------
# Grupos externos
colores_orden <- c(Hymenochaetales = "#8C8B5E",   # oliva grisáceo
                   Corticiales     = "#9A8BB0",   # lavanda gris
                   Russulales      = "#B0705F",   # terracota
                   Polyporales     = "#5B7288",   # pizarra
                   Boletales       = "#B8975A")   # ocre
# Géneros de Thelephoraceae
colores_gen <- c(Thelephora = "#5A4632", Odontia = "#E69F00", "Otro género" = "#9E9E9E")

# ---- Nodos calibrados, tallo y corona ---------------------------
dd <- as_tibble(td)
ic_de <- function(nodo) suppressWarnings(as.numeric(unlist(dd$height_0.95_HPD[dd$node == nodo])))
edad_de <- function(nodo) edad_raiz - prof[nodo]

nodos_fosil <- c(getMRCA(tr, c("Hymenochaete_tropica", "Fuscoporia_ferrea")),
                 getMRCA(tr, c("Russula_nigricans", "Lactarius_deliciosus")),
                 getMRCA(tr, c("Trametes_pavonia", "Trametes_polyzona")),
                 getMRCA(tr, c("Ganoderma_brownii", "Ganoderma_meredithae")),
                 getMRCA(tr, c("Suillus_luteus", "Rhizopogon_villosulus")))
nodo_thele  <- getMRCA(tr, tt(THELE))
nodo_tallo  <- getMRCA(tr, tt(c("Polyporales", THELE)))

ic_the <- ic_de(nodo_thele); ic_tal <- ic_de(nodo_tallo)
TIPO_FOS <- "Calibración fósil"
TIPO_TAL <- sprintf("Nodo tallo de Thelephorales: %.1f Ma\n(IC 95%%: %.1f–%.1f Ma)",
                    edad_de(nodo_tallo), min(ic_tal), max(ic_tal))
TIPO_THE <- sprintf("Nodo corona de Thelephoraceae: %.1f Ma\n(IC 95%%: %.1f–%.1f Ma)",
                    edad_de(nodo_thele), min(ic_the), max(ic_the))
cat("\n", gsub("\n", " ", TIPO_TAL), "\n", gsub("\n", " ", TIPO_THE), "\n")
# Etiquetas de la leyenda
L_FOS <- tx("Calibración fósil", "Fossil calibration")
L_TAL <- sprintf(tx("Nodo tallo de Thelephorales: %.1f Ma\n(intervalo 95%%: %.1f–%.1f Ma)",
                    "Thelephorales stem node: %.1f Ma\n(95%% interval: %.1f–%.1f Ma)"),
                 edad_de(nodo_tallo), min(ic_tal), max(ic_tal))
L_THE <- sprintf(tx("Nodo corona de Thelephoraceae: %.1f Ma\n(intervalo 95%%: %.1f–%.1f Ma)",
                    "Thelephoraceae crown node: %.1f Ma\n(95%% interval: %.1f–%.1f Ma)"),
                 edad_de(nodo_thele), min(ic_the), max(ic_the))

# ---- Periodos geológicos (colores de la ICS) --------------------
periodos <- data.frame(
  nombre = c("Pérmico", "Triásico", "Jurásico", "Cretácico", "Paleógeno", "Neógeno", "Cuaternario"),
  abrev  = c("P", "Tr", "J", "K", "Pg", "N", "Q"),
  inicio = c(298.9, 251.902, 201.4, 145.0, 66.0, 23.03, 2.58),
  fin    = c(251.902, 201.4, 145.0, 66.0, 23.03, 2.58, 0),
  color  = c("#F04028", "#812B92", "#34B2C9", "#7FC64E", "#FD9A52", "#FFE619", "#F9F97F")
)
periodos <- subset(periodos, fin < edad_raiz)
periodos$inicio <- pmin(periodos$inicio, edad_raiz)
periodos$xmin <- edad_raiz - periodos$inicio
periodos$xmax <- edad_raiz - periodos$fin

# =============================================================
# 10. Distribución de cada OTU en las áreas del DEC
# =============================================================
# Número de OTU a partir de la etiqueta
id_otu <- function(x) {
  x <- trimws(as.character(x))
  x <- ifelse(grepl("OTU", x, ignore.case = TRUE),
              sub("^.*OTU[_ -]?([A-Za-z0-9.]+).*$", "\\1", x, ignore.case = TRUE), x)
  sub("^0+(?=[0-9])", "", x, perl = TRUE)
}
otu_tip <- id_otu(tr$tip.label)

# Mismo orden que las columnas de la matriz
colores_region <- c("A Neártica"                  = "#3E7CC9",
                    "B Neotropical septentrional" = "#E07B39",
                    "C Antillana"                 = "#A24DBF",
                    "D Andina"                    = "#C9A227",
                    "E Neotropical meridional"    = "#2E9455",
                    "F Patagónica"                = "#D0466A")
leer_matriz_areas <- function(ruta) {
  x  <- readLines(ruta, warn = FALSE)
  i0 <- grep("^\\s*matrix\\b", x, ignore.case = TRUE)[1]
  if (is.na(i0)) stop("No encontré el bloque MATRIX en ", ruta)
  x <- x[(i0 + 1):length(x)]
  x <- x[seq_len(grep(";", x)[1])]
  x <- trimws(gsub("\\[[^]]*\\]", "", gsub(";", "", x)))      # quita comentarios [ ] y ';'
  x <- x[x != ""]
  tok <- strsplit(x, "\\s+")
  setNames(sapply(tok, function(t) paste(t[-1], collapse = "")),
           gsub("^'|'$", "", sapply(tok, `[`, 1)))
}
if (!file.exists(ruta_areas)) stop("No existe la matriz de áreas: ", ruta_areas)
mat_areas <- leer_matriz_areas(ruta_areas)
if (any(nchar(mat_areas) != length(colores_region)))
  stop("La matriz tiene códigos de longitud ", paste(unique(nchar(mat_areas)), collapse = "/"),
       " pero se esperaban ", length(colores_region), " áreas (A–F)")
areas_de <- lapply(strsplit(mat_areas, ""), function(v) names(colores_region)[v == "1"])

# Emparejar con las puntas: primero por etiqueta exacta, luego por número de OTU
idx <- match(tr$tip.label, names(areas_de))
falta <- is.na(idx) & orden_tip == THELE
if (any(falta)) idx[falta] <- match(otu_tip, id_otu(names(areas_de)))[falta]
reg_tip <- lapply(seq_len(n), function(i)
  if (orden_tip[i] != THELE || is.na(idx[i])) character(0) else areas_de[[idx[i]]])
names(reg_tip) <- tr$tip.label

cat("\n==== Áreas del DEC (", basename(ruta_areas), ") ====\n", sep = "")
cat("Taxones en la matriz:", length(mat_areas), "| OTU de Thelephoraceae emparejadas:",
    sum(!is.na(idx[orden_tip == THELE])), "de", sum(orden_tip == THELE), "\n")
print(table(factor(unlist(reg_tip), levels = names(colores_region))))
cat("OTU en más de un área:", sum(lengths(reg_tip) > 1), "\n")
if (any(orden_tip == THELE & is.na(idx)))
  cat("Ejemplos sin emparejar:", head(tr$tip.label[orden_tip == THELE & is.na(idx)], 5), "\n")

# =============================================================
# 11. Hospedero ancestral en los nodos de la figura
# =============================================================
ase_final <- prob_nodos(res(ASE_FINAL))
ph <- ase_final$arbol

# Los nodos de ambos árboles se emparejan por su conjunto de puntas
clave <- function(t) { pp <- prop.part(t)
  sapply(pp, function(x) paste(sort(attr(pp, "labels")[x]), collapse = "|")) }
sub_tr <- keep.tip(tr, tr$tip.label[orden_tip == THELE])
m <- match(clave(sub_tr), clave(ph))
if (anyNA(m)) stop(sum(is.na(m)), " nodos de Thelephoraceae no están en el árbol de RevBayes")
lik <- ase_final$P[Ntip(ph) + m, , drop = FALSE]
cat("\nNodos emparejados:", length(m), "de", sub_tr$Nnode, "\n")

pp  <- prop.part(sub_tr)
sel <- which(lengths(pp) >= min_puntas)
lab <- attr(pp, "labels")
nodos_pie <- data.frame(node = sapply(sel, function(i) getMRCA(tr, lab[pp[[i]]])), lik[sel, , drop = FALSE],
                        check.names = FALSE)
if (!nodo_thele %in% nodos_pie$node)                     # siempre incluir la corona
  nodos_pie <- rbind(nodos_pie, data.frame(node = nodo_thele, lik[1, , drop = FALSE], check.names = FALSE))
cat("Pasteles a dibujar:", nrow(nodos_pie), "\n")
cat(sprintf("Corona de Thelephoraceae: P(gimno) = %.2f, P(angio) = %.2f, P(generalista) = %.2f\n",
            lik[1, 1], lik[1, 2], lik[1, 3]))

# =============================================================
# 12. Figura circular
# =============================================================
ETQ_ASE <- tx("RevBayes · Mk ARD · 100 cronogramas", "RevBayes · Mk ARD · 100 chronograms")

# Espacio para la escala geológica, entre la primera y la última punta
G    <- n * ANG_ABIERTO / (360 - ANG_ABIERTO)
y_lo <- 0.5 - G / 2
y_hi <- n + 0.5 + G / 2
g2y  <- function(g) ifelse(g <= G / 2, n + 0.5 + g, 0.5 - (G - g))
partir_gap <- function(df, g1, g2) {        # intervalo [g1, g2] del hueco -> coordenadas y
  out <- list()
  if (g1 < G / 2) out[[1]] <- transform(df, ymin = n + 0.5 + g1, ymax = n + 0.5 + min(g2, G / 2))
  if (g2 > G / 2) out[[2]] <- transform(df, ymin = 0.5 - (G - max(g1, G / 2)), ymax = 0.5 - (G - g2))
  do.call(rbind, out)
}
G_REB <- c(0.06, 0.68) * G   # franja de color
G_NUM <- 0.84 * G            # números (Ma)

per1 <- periodos
per1$nombre_lab <- if (identical(IDIOMA, "en"))
  c(Pérmico = "Permian", Triásico = "Triassic", Jurásico = "Jurassic", Cretácico = "Cretaceous",
    Paleógeno = "Paleogene", Neógeno = "Neogene", Cuaternario = "Quaternary")[per1$nombre] else per1$nombre
per1$banda <- rep(c("#ECEAE6", "#F7F6F3"), length.out = nrow(per1))   # bandas neutras
per1$banda[per1$nombre == "Cuaternario"] <- "white"
per1$xmed  <- (per1$xmin + per1$xmax) / 2
per1$span  <- per1$inicio - per1$fin
per1$etq   <- per1$abrev                       # mismas abreviaturas que la leyenda
per1$xt    <- ifelse(per1$span >= 5, per1$xmed, per1$xmax + 2)   # el Cuaternario se rotula afuera
per1$hj    <- ifelse(per1$span >= 5, 0.5, 0)
per1$col_txt <- ifelse(per1$nombre %in% c("Pérmico", "Triásico"), "white", "grey10")
per1$col_txt[per1$span < 5] <- "grey10"

escala <- data.frame(edad = seq(50, floor(edad_raiz / 50) * 50, by = 50))
escala$x <- edad_raiz - escala$edad

grupo_rama <- ifelse(orden_tip == THELE, gen_the, orden_tip)
tr2 <- groupOTU(tr, split(tr$tip.label, grupo_rama))
colores_rama <- c(colores_orden, colores_gen, "0" = "grey25")

p <- ggtree(tr2, aes(color = group), layout = "circular", size = 0.2, ladderize = FALSE) +
  scale_color_manual(values = colores_rama, guide = "none")
capas <- p$layers
p$layers <- list()
p <- p +
  geom_rect(data = per1, inherit.aes = FALSE,
            aes(xmin = xmin, xmax = xmax, ymin = 0.5, ymax = n + 0.5), fill = per1$banda) +
  geom_segment(data = per1[-1, ], inherit.aes = FALSE,
               aes(x = xmin, xend = xmin, y = 0.5, yend = n + 0.5), color = "white", linewidth = 0.6) +
  geom_segment(data = escala, inherit.aes = FALSE,
               aes(x = x, xend = x, y = 0.5, yend = n + 0.5),
               linetype = "22", color = "grey55", linewidth = 0.25)
p$layers <- c(p$layers, capas)
p <- p + scale_y_continuous(limits = c(y_lo, y_hi), expand = c(0, 0))

# ---- Anillo interno: orden --------------------------------------
clado_tip <- ifelse(orden_tip == THELE, gen_the, orden_tip)
colores_clado <- c(colores_gen, colores_orden)
niv_clado <- intersect(names(colores_clado), unique(clado_tip))

# Leyenda de órdenes: Thelephorales se muestra con los colores de sus dos géneros
CENTINELA <- "#010101"
draw_key_mitad <- function(data, params, size) {
  if (!is.na(data$fill) && toupper(substr(data$fill, 1, 7)) == CENTINELA) {
    grid::grobTree(
      grid::rectGrob(x = 0.25, width = 0.5, gp = grid::gpar(fill = colores_gen[["Thelephora"]], col = NA)),
      grid::rectGrob(x = 0.75, width = 0.5, gp = grid::gpar(fill = colores_gen[["Odontia"]], col = NA)))
  } else ggplot2::draw_key_rect(data, params, size)
}
niv_ord <- c("Boletales", "Polyporales", "Thelephorales", "Russulales", "Corticiales", "Hymenochaetales")
ley_orden <- c(colores_orden, Thelephorales = CENTINELA)[niv_ord]
dummy_orden <- data.frame(x = NA_real_, y = NA_real_, orden = factor(niv_ord, levels = niv_ord))

# Leyenda de géneros, en cursivas
niv_gen <- intersect(names(colores_gen), unique(na.omit(gen_the)))
etq_gen <- c(Thelephora = "italic(Thelephora)~'(incl.'~italic(Tomentella)*')'",
             Odontia = "italic(Odontia)", "Otro género" = tx("'Otros géneros'", "'Other genera'"))
dummy_gen <- data.frame(x = NA_real_, y = NA_real_, genero = factor(niv_gen, levels = niv_gen))
df_tip <- data.frame(label = tr$tip.label, clado = factor(clado_tip, levels = niv_clado))

# ---- Anillos externos: presencia en cada área del DEC ------------
niv_reg <- names(colores_region)
lab_the <- tr$tip.label[orden_tip == THELE]
df_reg <- expand.grid(label = lab_the, region = niv_reg, stringsAsFactors = FALSE)
pres <- mapply(function(l, r) r %in% reg_tip[[l]], df_reg$label, df_reg$region)
df_reg$presente <- factor(ifelse(pres, df_reg$region, NA), levels = niv_reg)
df_reg$region   <- factor(df_reg$region, levels = niv_reg)

p <- p + new_scale_fill() +
  geom_fruit(data = df_tip, geom = geom_tile, mapping = aes(y = label, fill = clado),
             width = 6, offset = 0.03, show.legend = FALSE) +
  scale_fill_manual(values = colores_clado[niv_clado], guide = "none") +
  new_scale_fill() +
  geom_tile(data = dummy_orden, inherit.aes = FALSE, na.rm = TRUE,
            aes(x = x, y = y, fill = orden), key_glyph = draw_key_mitad) +
  scale_fill_manual(values = ley_orden, name = tx("Orden (ramas y anillo interno)", "Order (branches and inner ring)"), drop = FALSE,
                    guide = guide_legend(order = 2)) +
  new_scale_fill() +
  geom_tile(data = dummy_gen, inherit.aes = FALSE, na.rm = TRUE,
            aes(x = x, y = y, fill = genero)) +
  scale_fill_manual(values = colores_gen[niv_gen], labels = parse(text = etq_gen[niv_gen]),
                    name = tx("Thelephoraceae (géneros)", "Thelephoraceae (genera)"), drop = FALSE,
                    guide = guide_legend(order = 3)) +
  new_scale_fill() +
  geom_fruit(data = df_reg, geom = geom_tile,
             mapping = aes(y = label, x = region, fill = presente),
             pwidth = 0.24, offset = 0.025) +
  scale_fill_manual(values = colores_region, breaks = niv_reg, na.value = "grey92", drop = FALSE,
                    labels = if (identical(IDIOMA, "en"))
                      c("A Nearctic", "B Northern Neotropical", "C Antillean", "D Andean",
                        "E Southern Neotropical", "F Patagonian") else niv_reg,
                    name = tx("Distribución (anillo externo)", "Distribution (outer rings)"),
                    guide = guide_legend(order = 4))

# ---- Escala geológica --------------------------------------------
reb <- partir_gap(per1[, c("xmin", "xmax", "color")], G_REB[1], G_REB[2])
sep <- partir_gap(data.frame(x = per1$xmin[-1]), G_REB[1], G_REB[2])
lab_per <- per1
lab_per$y <- g2y(mean(G_REB))
marcas <- data.frame(edad = seq(0, floor(edad_raiz / 50) * 50, by = 50))
marcas$x <- edad_raiz - marcas$edad
marcas$y <- g2y(G_NUM)

p <- p +
  geom_rect(data = reb, inherit.aes = FALSE,
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = reb$color, color = NA) +
  geom_segment(data = sep, inherit.aes = FALSE,
               aes(x = x, xend = x, y = ymin, yend = ymax), color = "white", linewidth = 0.5) +
  geom_text(data = lab_per, inherit.aes = FALSE, aes(x = xt, y = y, label = etq, hjust = hj),
            size = 2.3, fontface = "bold", color = lab_per$col_txt) +
  geom_text(data = marcas, inherit.aes = FALSE, aes(x = x, y = y, label = edad),
            size = 1.9, color = "grey25") +
  annotate("text", x = edad_raiz + 0.06 * edad_raiz, y = g2y(G_NUM), label = "Ma",
           size = 1.9, color = "grey25", fontface = "italic") +
  # Leyenda de periodos
  new_scale_fill() +
  geom_tile(data = data.frame(x = NA_real_, y = NA_real_,
                              per = factor(per1$nombre, levels = per1$nombre)),
            inherit.aes = FALSE, na.rm = TRUE, aes(x = x, y = y, fill = per)) +
  scale_fill_manual(values = setNames(per1$color, per1$nombre),
                    labels = sprintf("%s (%s): %.1f–%.1f Ma", per1$nombre_lab, per1$abrev,
                                     per1$inicio, per1$fin),
                    name = tx("Periodo geológico", "Geological period"), drop = FALSE,
                    guide = guide_legend(order = 6, override.aes = list(colour = "grey40")))

# ---- Gráficas de pastel del hospedero ancestral -------------------
pp_ <- ggplot_build(p)$layout$panel_params[[1]]
t0 <- pp_$theta.range[1]; Ts <- diff(pp_$theta.range)
x0 <- pp_$r.range[1];     Rs <- diff(pp_$r.range)
pie_pol <- function(xc, yc, probs, id) {
  rc <- (xc - x0) / Rs; tc <- 2 * pi * (yc - t0) / Ts
  Xc <- rc * cos(tc);   Yc <- rc * sin(tc)
  cum <- c(0, cumsum(probs)) * 2 * pi
  out <- list()
  for (k in seq_along(probs)) {
    if (probs[k] < 1e-3) next
    a  <- seq(cum[k], cum[k + 1], length.out = max(4, ceiling(80 * probs[k])))
    rr <- seq(0, 1, length.out = 8)
    Xs <- c(Xc + radio_pie * rr * cos(a[1]), Xc + radio_pie * cos(a),
            Xc + radio_pie * rev(rr) * cos(a[length(a)]))
    Ys <- c(Yc + radio_pie * rr * sin(a[1]), Yc + radio_pie * sin(a),
            Yc + radio_pie * rev(rr) * sin(a[length(a)]))
    r  <- sqrt(Xs^2 + Ys^2); th <- atan2(Ys, Xs)
    th <- tc + ((th - tc + pi) %% (2 * pi)) - pi
    out[[k]] <- data.frame(x = x0 + r * Rs, y = t0 + th / (2 * pi) * Ts,
                           grupo = paste(id, k), estado = names(probs)[k])
  }
  do.call(rbind, out)
}
pos_pie <- merge(p$data[, c("node", "x", "y")], nodos_pie, by = "node")
pies <- do.call(rbind, lapply(seq_len(nrow(pos_pie)), function(i)
  pie_pol(pos_pie$x[i], pos_pie$y[i], unlist(pos_pie[i, ESTADOS]), i)))
pies$estado <- factor(pies$estado, levels = ESTADOS)
p <- p + new_scale_fill() +
  geom_polygon(data = pies, inherit.aes = FALSE,
               aes(x = x, y = y, group = grupo, fill = estado), color = "grey15", linewidth = 0.15) +
  scale_fill_manual(values = c(Gimnosperma = "#1B7837", Angiosperma = "#DFC27D",
                               Generalista = "#9E9E9E"),
                    name = "Hospedero ancestral\n(probabilidad marginal)", drop = FALSE,
                    guide = "none")

# ---- Símbolos: calibraciones fósiles, tallo y corona --------------
colores_host <- c(Gimnosperma = "#1B7837", Angiosperma = "#DFC27D", Generalista = "#9E9E9E")
TIPO_HOST <- "Hospedero ancestral (probabilidad posterior marginal):\nverde = gimnosperma, beige = angiosperma,\ngris = generalista"
L_HOST <- paste0(tx("Hospedero ancestral (probabilidad posterior marginal):\nverde = gimnosperma, beige = angiosperma,\ngris = generalista",
                     "Ancestral host (marginal posterior probability):\ngreen = gymnosperm, beige = angiosperm,\ngrey = generalist"),
              "\n[", ETQ_ASE, "]")
CENT_PIE  <- "#020202"
es_cent <- function(f) isTRUE(!is.na(f) && toupper(substr(f, 1, 7)) == CENT_PIE)
# Clave de los puntos en la leyenda
key_puntos <- function(data, params, size) {
  if (es_cent(data$fill)) grid::nullGrob() else ggplot2::draw_key_point(data, params, size)
}
# Clave del hospedero en la leyenda
key_pastel <- function(data, params, size) {
  if (!es_cent(data$fill)) return(grid::nullGrob())
  cum <- c(0, 1, 2, 3) / 3 * 2 * pi + pi / 2
  piezas <- lapply(1:3, function(k) {
    a <- seq(cum[k], cum[k + 1], length.out = 30)
    grid::polygonGrob(x = grid::unit(c(0.5, 0.5 + 0.45 * cos(a)), "snpc") + grid::unit(0.5, "npc") - grid::unit(0.5, "snpc"),
                      y = grid::unit(c(0.5, 0.5 + 0.45 * sin(a)), "snpc") + grid::unit(0.5, "npc") - grid::unit(0.5, "snpc"),
                      gp = grid::gpar(fill = colores_host[[k]], col = "grey15", lwd = 0.6))
  })
  do.call(grid::grobTree, piezas)
}
niv1 <- c(TIPO_FOS, TIPO_TAL, TIPO_THE, TIPO_HOST)
etq1 <- c(L_FOS, L_TAL, L_THE, L_HOST)
esp1 <- data.frame(node = c(nodos_fosil, nodo_tallo, nodo_thele),
                   tipo = factor(c(rep(TIPO_FOS, 5), TIPO_TAL, TIPO_THE), levels = niv1))
pts <- merge(p$data[, c("node", "x", "y")], esp1, by = "node")
p <- p + new_scale_fill() +
  geom_point(data = pts, inherit.aes = FALSE,
             aes(x = x, y = y, shape = tipo, fill = tipo), color = "black", size = 3, stroke = 0.4,
             key_glyph = key_puntos) +
  geom_tile(data = data.frame(x = NA_real_, y = NA_real_, tipo = factor(TIPO_HOST, levels = niv1)),
            inherit.aes = FALSE, na.rm = TRUE, aes(x = x, y = y, fill = tipo), key_glyph = key_pastel) +
  scale_shape_manual(values = setNames(c(23, 24, 21, 21), niv1), breaks = niv1, labels = etq1,
                     name = tx("Símbolos", "Symbols"), drop = FALSE) +
  scale_fill_manual(values = setNames(c("#E3B505", "white", "#D55E00", CENT_PIE), niv1),
                    breaks = niv1, labels = etq1, name = tx("Símbolos", "Symbols"), drop = FALSE) +
  guides(shape = guide_legend(order = 1, keyheight = grid::unit(1.0, "cm"), label.vjust = 0.5),
         fill  = guide_legend(order = 1, keyheight = grid::unit(1.0, "cm"), label.vjust = 0.5))

pts_edad <- subset(pts, node %in% c(nodo_tallo, nodo_thele))
pts_edad$etq <- sprintf("%.1f Ma", edad_de(pts_edad$node))
p <- p + geom_label(data = pts_edad, inherit.aes = FALSE,
                    aes(x = x, y = y, label = etq), hjust = -0.25, size = 2.6,
                    fontface = "bold", fill = "white", alpha = 0.85,
                    label.size = 0, label.padding = unit(0.1, "lines"))

p <- p + theme(text = element_text(family = "sans"),
               legend.position = "right",
               legend.title = element_text(size = 9, face = "bold"),
               legend.text  = element_text(size = 8),
               legend.key.size = unit(0.45, "cm"),
               legend.spacing.y = unit(0.3, "cm"))

ggsave(paste0("figura_arbol_circular_con_hospederos_revbayes", tx("", "_en"), ".pdf"), p, width = 34, height = 28, units = "cm", device = cairo_pdf)
ggsave(paste0("figura_arbol_circular_con_hospederos_revbayes", tx("", "_en"), ".png"), p, width = 34, height = 28, units = "cm", dpi = 600)
cat("\nFigura guardada.\n")
