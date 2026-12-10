# =============================================================
# Figuras del árbol fechado (treePL) – Thelephoraceae
#  1) Figura principal: árbol circular 
#  2) Figura suplementaria: árbol rectangular con IC 95%
# =============================================================
# Instalación:
# install.packages(c("BiocManager", "ggnewscale", "readxl"))
# BiocManager::install(c("ggtree", "ggtreeExtra", "treeio", "tidytree"), update = FALSE)

library(ape)
library(treeio)
library(ggtree)
library(ggtreeExtra)
library(ggnewscale)
library(ggplot2)

setwd("C:/Users/andre/Documents/filogenia_fechada")

# ---- Ajustes ---------------------------------------------------
ruta_hosp   <- "C:/Users/andre/Documents/Mapas_Thelephoraceae/Thelephoraceae_OTUs_98_sin_eucalyptus.xlsx"
COL_OTU     <- NULL   # columna de OTU (NULL = detectar sola)
COL_PAIS    <- NULL   # columna de país/área (NULL = detectar sola)
ANG_ABIERTO <- 22     # "rebanada" de la escala geológica
FUENTE_SEC  <- "Sánchez-García et al. 2020"
TITULO_SUP  <- "Cronograma de Thelephoraceae en el continente americano"
NOTA_SUP    <- "Los órdenes Hymenochaetales, Russulales, Polyporales y Boletales se agregaron para las calibraciones fósiles"
# ----------------------------------------------------------------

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

# =============================================================
# Leer el árbol y ordenar los clados (sin cambiar la topología)
# =============================================================
td0 <- read.beast("its_treePL_fechado_resumen.tre")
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
cat("Diferencia máxima de edades:",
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

# ---- Paleta -----------------------------------------------
# Grupos externos:
colores_orden <- c(Hymenochaetales = "#8C8B5E",   # oliva grisáceo
                   Corticiales     = "#9A8BB0",   # lavanda gris
                   Russulales      = "#B0705F",   # terracota
                   Polyporales     = "#5B7288",   # pizarra
                   Boletales       = "#B8975A")   # ocre
# Géneros de Thelephoraceae:(Okabe-Ito)
colores_gen <- c(Thelephora = "#5A4632", Odontia = "#E69F00", "Otro género" = "#9E9E9E")
# Regiones: Paul Tol "bright" (seguro para daltonismo y en escala de grises)
colores_region <- c("Norteamérica"  = "#4477AA",
                    "Centroamérica" = "#AA3377",
                    "Caribe"        = "#66CCEE",
                    "Sudamérica"    = "#EE6677")

# ---- Región ------------
regiones <- list(
  "Norteamérica"  = c("USA", "United_States", "Canada", "Alaska", "Mexico"),
  "Centroamérica" = c("Guatemala", "Belize", "Honduras", "El_Salvador", "ElSalvador",
                      "Nicaragua", "Costa_Rica", "CostaRica", "Panama"),
  "Caribe"        = c("Cuba", "Puerto_Rico", "PuertoRico", "Dominican_Republic",
                      "DominicanRepublic", "Jamaica", "Haiti", "Dominica", "Guadeloupe",
                      "Martinique", "Bahamas", "Trinidad_and_Tobago", "Trinidad",
                      "Barbados", "Saint_Lucia", "Grenada", "Virgin_Islands"),
  "Sudamérica"    = c("Colombia", "Venezuela", "Ecuador", "Peru", "Bolivia", "Brazil",
                      "Chile", "Argentina", "Uruguay", "Paraguay", "Guyana", "Suriname",
                      "French_Guiana", "FrenchGuiana")
)
pais_txt <- sub("_OTU_.*$", "", tr$tip.label)
region <- rep(NA_character_, n)
for (r in names(regiones)) {
  patron <- paste0("(^|_)(", paste(regiones[[r]], collapse = "|"), ")$")
  region[is.na(region) & grepl(patron, pais_txt)] <- r
}
region[orden_tip != THELE] <- NA

# ---- Nodos especiales -------------------------------------------
dd <- as_tibble(td)
ic_de <- function(nodo) suppressWarnings(as.numeric(unlist(dd$height_0.95_HPD[dd$node == nodo])))
edad_de <- function(nodo) edad_raiz - prof[nodo]

nodo_raiz   <- getMRCA(tr, c("Hymenochaete_tropica", "Suillus_luteus"))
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
TIPO_SEC <- sprintf("Calibración secundaria de la raíz (243.9 Ma; %s)", FUENTE_SEC)
cat("\n", gsub("\n", " ", TIPO_TAL), "\n", gsub("\n", " ", TIPO_THE), "\n")

# ---- Periodos geológicos ----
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
periodos$gris <- rep(c("#eef1f3", "#f8f9fa"), length.out = nrow(periodos))   # (fig. suplementaria)

# =============================================================
# Leer el CSV de OTUs (países)
# =============================================================
normalizar <- function(x) {
  x <- iconv(as.character(x), from = "", to = "ASCII//TRANSLIT")
  gsub("[^a-z]", "", tolower(x))
}
id_otu <- function(x) {
  x <- trimws(as.character(x))
  x <- ifelse(grepl("OTU", x, ignore.case = TRUE),
              sub("^.*OTU[_ -]?([A-Za-z0-9.]+).*$", "\\1", x, ignore.case = TRUE), x)
  sub("^0+(?=[0-9])", "", x, perl = TRUE)
}
leer_csv <- function(ruta) {
  for (enc in c("UTF-8-BOM", "latin1")) for (sep in c(",", ";", "\t")) {
    x <- tryCatch(withCallingHandlers(
      read.csv(ruta, sep = sep, stringsAsFactors = FALSE, check.names = FALSE, fileEncoding = enc),
      warning = function(w) if (grepl("invalid|inv.lid", conditionMessage(w))) stop(w)
                            else invokeRestart("muffleWarning")),
      error = function(e) NULL)
    if (!is.null(x) && ncol(x) > 1) return(x)
  }
  NULL
}

leer_tabla <- function(ruta) {
  if (grepl("\\.xlsx?$", ruta, ignore.case = TRUE)) {
    if (!requireNamespace("readxl", quietly = TRUE)) stop("Instala readxl: install.packages('readxl')")
    as.data.frame(readxl::read_excel(ruta, sheet = 1), check.names = FALSE)
  } else leer_csv(ruta)
}
if (!file.exists(ruta_hosp)) stop("No existe el archivo de OTUs: ", ruta_hosp)
hosp <- leer_tabla(ruta_hosp)
if (is.null(hosp)) {
  cat("\nAviso: no se encontró o no se pudo leer", ruta_hosp, "\n")
  cols <- character(0)
} else {
  cols <- names(hosp)
  cat("\nColumnas del CSV:\n ", paste(cols, collapse = " | "), "\n")
}
elige <- function(actual, patrones) {
  if (!is.null(actual)) return(actual)
  for (pt in patrones) { m <- cols[grepl(pt, cols, ignore.case = TRUE)]; if (length(m)) return(m[1]) }
  NA_character_
}
COL_OTU     <- elige(COL_OTU, "otu")
COL_PAIS    <- elige(COL_PAIS, c("pa[ií]s", "pais", "country", "locali", "^[aá]rea", "regi[oó]n"))
cat("Usando: OTU =", COL_OTU, "| país =", COL_PAIS, "\n")

otu_tip <- id_otu(tr$tip.label)

# ---- Distribución: un OTU puede estar en varias regiones --------
regiones_csv <- list(
  "Norteamérica"  = c("usa", "us", "unitedstates", "unitedstatesofamerica", "estadosunidos",
                      "estadosunidosdeamerica", "eua", "eeuu", "canada", "alaska", "mexico",
                      "northamerica", "norteamerica"),
  "Centroamérica" = c("guatemala", "belize", "belice", "honduras", "elsalvador", "nicaragua",
                      "costarica", "panama", "centralamerica", "centroamerica"),
  "Caribe"        = c("cuba", "puertorico", "dominicanrepublic", "republicadominicana", "jamaica",
                      "haiti", "dominica", "guadeloupe", "guadalupe", "martinique", "martinica",
                      "bahamas", "trinidadandtobago", "trinidadytobago", "trinidad", "tobago",
                      "barbados", "saintlucia", "santalucia", "grenada", "virginislands",
                      "islasvirgenes", "usvirginislands", "britishvirginislands", "caymanislands",
                      "antiguaandbarbuda", "aruba", "curacao", "caribbean", "caribe", "antillas"),
  "Sudamérica"    = c("colombia", "venezuela", "ecuador", "peru", "bolivia", "brazil", "brasil",
                      "chile", "argentina", "uruguay", "paraguay", "guyana", "suriname", "surinam",
                      "frenchguiana", "guayanafrancesa", "southamerica", "sudamerica", "suramerica"))
paises_region <- unlist(lapply(names(regiones_csv), function(r)
  setNames(rep(r, length(regiones_csv[[r]])), regiones_csv[[r]])))

reg_csv <- list()
if (!is.null(hosp) && !is.na(COL_OTU) && !is.na(COL_PAIS)) {
  otu_csv <- id_otu(hosp[[COL_OTU]])
  p1 <- strsplit(as.character(hosp[[COL_PAIS]]), "[;|/]")          # varios países en una celda
  otu1 <- rep(otu_csv, lengths(p1))
  p1 <- sub(":.*$", "", unlist(p1))                                  # "Mexico: Oaxaca" -> "Mexico"
  p2 <- strsplit(p1, ",")
  dist <- data.frame(otu = rep(otu1, lengths(p2)), tok = trimws(unlist(p2)),
                     stringsAsFactors = FALSE)
  dist <- dist[!dist$tok %in% c("", "NA"), ]
  dist$region <- unname(paises_region[normalizar(dist$tok)])
  no_rec <- dist$tok[is.na(dist$region)]
  if (length(no_rec)) {
    cat("\nAviso: países/áreas del CSV sin región asignada (agrégalos a 'regiones_csv' si son de América):\n")
    print(head(sort(table(no_rec), decreasing = TRUE), 25))
  }
  dist <- unique(dist[!is.na(dist$region), c("otu", "region")])
  reg_csv <- split(dist$region, dist$otu)
} else cat("\nAviso: no hay columna de país en el CSV; la distribución sale solo de las etiquetas.\n")

reg_tip <- lapply(seq_len(n), function(i)
  if (orden_tip[i] != THELE) character(0)
  else unique(c(na.omit(region[i]), reg_csv[[otu_tip[i]]])))
names(reg_tip) <- tr$tip.label
cat("OTUs de Thelephoraceae encontrados en el CSV (países):",
    sum(otu_tip[orden_tip == THELE] %in% names(reg_csv)), "de", sum(orden_tip == THELE), "\n")
cat("OTUs en más de una región:", sum(lengths(reg_tip) > 1), "\n")
cat("OTUs sin ninguna región:", sum(orden_tip == THELE & lengths(reg_tip) == 0), "\n")


# =============================================================
# FIGURA 1 – circular
# =============================================================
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
G_REB <- c(0.06, 0.68) * G   # parte del hueco que ocupa la rebanada de color
G_NUM <- 0.84 * G            # parte del hueco donde van los números (Ma)

per1 <- periodos
per1$banda <- rep(c("#ECEAE6", "#F7F6F3"), length.out = nrow(per1))   # bandas neutras
per1$banda[per1$nombre == "Cuaternario"] <- "white"
per1$xmed  <- (per1$xmin + per1$xmax) / 2
per1$span  <- per1$inicio - per1$fin
per1$etq   <- per1$abrev                       # mismas abreviaturas que la leyenda
per1$xt    <- ifelse(per1$span >= 5, per1$xmed, per1$xmax + 2)   # Q es muy angosto: va justo afuera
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

# ---- Anillo interno: orden (Thelephorales = solo Thelephoraceae) --
clado_tip <- ifelse(orden_tip == THELE, gen_the, orden_tip)
colores_clado <- c(colores_gen, colores_orden)
niv_clado <- intersect(names(colores_clado), unique(clado_tip))

# Leyenda "Orden": Thelephorales (mitad Thelephora / mitad Odontia)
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

# Leyenda "Thelephoraceae (géneros)" con nombres en cursivas
niv_gen <- intersect(names(colores_gen), unique(na.omit(gen_the)))
etq_gen <- c(Thelephora = "italic(Thelephora)~'(incl.'~italic(Tomentella)*')'",
             Odontia = "italic(Odontia)", "Otro género" = "'Otros géneros'")
dummy_gen <- data.frame(x = NA_real_, y = NA_real_, genero = factor(niv_gen, levels = niv_gen))
df_tip <- data.frame(label = tr$tip.label, clado = factor(clado_tip, levels = niv_clado))

# ---- Anillos externos: una fila por región (presencia/ausencia) --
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
  scale_fill_manual(values = ley_orden, name = "Orden (ramas y anillo interno)", drop = FALSE,
                    guide = guide_legend(order = 2)) +
  new_scale_fill() +
  geom_tile(data = dummy_gen, inherit.aes = FALSE, na.rm = TRUE,
            aes(x = x, y = y, fill = genero)) +
  scale_fill_manual(values = colores_gen[niv_gen], labels = parse(text = etq_gen[niv_gen]),
                    name = "Thelephoraceae (géneros)", drop = FALSE,
                    guide = guide_legend(order = 3)) +
  new_scale_fill() +
  geom_fruit(data = df_reg, geom = geom_tile,
             mapping = aes(y = label, x = region, fill = presente),
             pwidth = 0.16, offset = 0.025) +
  scale_fill_manual(values = colores_region, breaks = niv_reg, na.value = "grey92", drop = FALSE,
                    name = "Distribución (anillo externo)",
                    guide = guide_legend(order = 4))

# ---- Rebanada con la escala geológica ----------------------------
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
  # Leyenda de periodos (mismos colores que la rebanada)
  new_scale_fill() +
  geom_tile(data = data.frame(x = NA_real_, y = NA_real_,
                              per = factor(per1$nombre, levels = per1$nombre)),
            inherit.aes = FALSE, na.rm = TRUE, aes(x = x, y = y, fill = per)) +
  scale_fill_manual(values = setNames(per1$color, per1$nombre),
                    labels = sprintf("%s (%s): %.1f–%.1f Ma", per1$nombre, per1$abrev,
                                     per1$inicio, per1$fin),
                    name = "Periodo geológico", drop = FALSE,
                    guide = guide_legend(order = 5, override.aes = list(colour = "grey40")))

# ---- Símbolos: fósiles, tallo y corona ----------------------------
niv1 <- c(TIPO_FOS, TIPO_TAL, TIPO_THE)
esp1 <- data.frame(node = c(nodos_fosil, nodo_tallo, nodo_thele),
                   tipo = factor(c(rep(TIPO_FOS, 5), TIPO_TAL, TIPO_THE), levels = niv1))
pts <- merge(p$data[, c("node", "x", "y")], esp1, by = "node")
p <- p + new_scale_fill() +
  geom_point(data = pts, inherit.aes = FALSE,
             aes(x = x, y = y, shape = tipo, fill = tipo), color = "black", size = 3, stroke = 0.4) +
  scale_shape_manual(values = setNames(c(23, 24, 21), niv1), name = "Símbolos") +
  scale_fill_manual(values = setNames(c("#E3B505", "white", "#D55E00"), niv1), name = "Símbolos") +
  guides(shape = guide_legend(order = 1), fill = guide_legend(order = 1))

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

ggsave("figura_arbol_circular.pdf", p, width = 34, height = 28, units = "cm", device = cairo_pdf)
ggsave("figura_arbol_circular.png", p, width = 34, height = 28, units = "cm", dpi = 600)
cat("Figura principal guardada.\n")

# =============================================================
# FIGURA 2 – suplementaria
# =============================================================
p2 <- revts(ggtree(td, size = 0.1, ladderize = FALSE))
d  <- p2$data
lim <- function(v, f) { v <- suppressWarnings(as.numeric(unlist(v)))
                        if (length(v) == 2 && all(!is.na(v))) f(v) else NA }
d$ic_min <- sapply(d$height_0.95_HPD, lim, f = min)
d$ic_max <- sapply(d$height_0.95_HPD, lim, f = max)
d_int <- d[!d$isTip & !is.na(d$ic_min), ]

capas2 <- p2$layers
p2$layers <- list()
p2 <- p2 + geom_rect(data = periodos, inherit.aes = FALSE,
                     aes(xmin = -inicio, xmax = -fin, ymin = 0, ymax = n + 1), fill = periodos$gris)
p2$layers <- c(p2$layers, capas2)

niv2 <- c(TIPO_SEC, TIPO_FOS, TIPO_TAL, TIPO_THE)
esp2 <- data.frame(node = c(nodo_raiz, nodos_fosil, nodo_tallo, nodo_thele),
                   tipo = factor(c(TIPO_SEC, rep(TIPO_FOS, 5), TIPO_TAL, TIPO_THE), levels = niv2))
pts2 <- merge(d[, c("node", "x", "y")], esp2, by = "node")
ETQ_IC <- "Intervalo de confianza del 95% de la edad del nodo"
etq_ley2 <- c(
  bquote("Calibración secundaria de la raíz (243.9 Ma; Sánchez-García" ~ italic("et al.") ~ "2020)"),
  TIPO_FOS,
  gsub("\n", " ", TIPO_TAL),
  gsub("\n", " ", TIPO_THE))
etq_ley2 <- as.expression(etq_ley2)

nombre_orden <- c(names(ordenes), THELE)
nodos_orden  <- sapply(nombre_orden, function(o) getMRCA(tr, tt(o)))
d_edad <- d[d$node %in% unique(c(nodos_orden, nodo_tallo, nodo_raiz)), c("node", "x", "y")]
d_edad$etq <- sprintf("(%.1f)", -d_edad$x)

x_bar <- 45
barras <- do.call(rbind, lapply(nombre_orden, function(o) {
  ys <- d$y[d$isTip & d$label %in% tt(o)]
  data.frame(orden = o, ymin = min(ys), ymax = max(ys), ymed = mean(range(ys)))
}))

alto <- 30
p2 <- p2 +
  geom_segment(data = d_int, inherit.aes = FALSE,
               aes(x = -ic_max, xend = -ic_min, y = y, yend = y, color = ETQ_IC),
               alpha = 0.55, size = 0.9) +
  scale_color_manual(values = setNames("steelblue", ETQ_IC), name = NULL) +
  geom_point(data = pts2, inherit.aes = FALSE,
             aes(x = x, y = y, shape = tipo, fill = tipo), color = "black", size = 2.6) +
  scale_shape_manual(values = setNames(c(22, 23, 24, 21), niv2), breaks = niv2,
                     labels = etq_ley2, name = "Símbolos") +
  scale_fill_manual(values = setNames(c("black", "gold", "white", "#d7191c"), niv2), breaks = niv2,
                    labels = etq_ley2, name = "Símbolos") +
  geom_text(data = d_edad, inherit.aes = FALSE,
            aes(x = x, y = y, label = etq), vjust = -0.6, hjust = 1.1, size = 2.6, fontface = "bold") +
  geom_tiplab(size = 0.6, offset = 1) +
  geom_segment(data = barras, inherit.aes = FALSE,
               aes(x = x_bar, xend = x_bar, y = ymin, yend = ymax), size = 1.3) +
  geom_text(data = barras, inherit.aes = FALSE,
            aes(x = x_bar + 3, y = ymed, label = orden), hjust = 0, size = 5, fontface = "bold") +
  geom_rect(data = periodos, inherit.aes = FALSE,
            aes(xmin = -inicio, xmax = -fin, ymin = -10 - alto, ymax = -10),
            fill = periodos$color, color = "white") +
  geom_text(data = periodos, inherit.aes = FALSE,
            aes(x = -(inicio + fin) / 2, y = -10 - alto / 2,
                label = ifelse(inicio - fin > 15, nombre, abrev)), size = 3.6) +
  scale_x_continuous(breaks = -seq(0, 250, 25), labels = seq(0, 250, 25),
                     limits = c(-edad_raiz - 8, 140)) +
  labs(title = TITULO_SUP, subtitle = NOTA_SUP,
       x = "Tiempo (millones de años antes del presente, Ma)") +
  theme_tree2() +
  guides(shape = guide_legend(nrow = 2, byrow = TRUE, order = 1),
         fill  = guide_legend(nrow = 2, byrow = TRUE, order = 1),
         color = guide_legend(order = 2)) +
  theme(plot.title = element_text(size = 16, face = "bold"),
        plot.subtitle = element_text(size = 12, face = "italic"),
        legend.position = "top", legend.box = "vertical", legend.box.just = "center",
        legend.text = element_text(size = 11), legend.title = element_text(size = 11, face = "bold"),
        axis.title.x = element_text(size = 12), axis.text.x = element_text(size = 11))

ggsave("figura_suplementaria_IC95.pdf", p2, width = 16,
       height = max(20, n * 0.045), units = "in", limitsize = FALSE)
cat("Figura suplementaria guardada.\n")
