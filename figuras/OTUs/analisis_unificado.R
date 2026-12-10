# ================================================================
#  Analisis de OTUs de Thelephoraceae por pais:
#    A) Red circular de OTUs compartidos entre paises
#    B) Curvas de acumulacion de OTUs por pais (con banderas)
#    C) Dendrograma UPGMA de paises (distancia de Jaccard)
#
# ================================================================


# ================================================================
#  0. PAQUETES
# ================================================================
options(pkgType = "binary")
paquetes <- c("dplyr", "readxl", "tidyr", "ggplot2",
              "igraph", "ggraph",
              "iNEXT", "cowplot", "countrycode", "magick",
              "vegan", "ggdendro")
for (p in paquetes) {
  if (!requireNamespace(p, quietly = TRUE))
    install.packages(p, type = "binary")
}
library(dplyr);    library(readxl);     library(tidyr)
library(ggplot2);  library(igraph);     library(ggraph)
library(iNEXT);    library(cowplot);    library(countrycode)
library(magick);   library(vegan);      library(ggdendro)


# ================================================================
#  1. PARAMETROS Y RUTAS (compartidos por las 3 figuras)
# ================================================================
MIN_OTUS        <- 5     # incluir paises con >= 5 OTUs
MIN_COMPARTIDOS <- 1     # (solo para la red circular) incluir todas las conexiones

# -- Paises excluidos del analisis --------------------------------
EXCLUIR_PAISES <- c("Bolivia")   # pocos registros, sin OTUs compartidos

# -- Escalas de letra y tamano de figura ---------------------------
ESCALA_TEXTO  <- 1.6     
ESCALA_TAMANO <- 1.3     

# -- Rutas ----------------------------------------------------------
ruta_excel <- "C:/Users/andre/Documents/Mapas_Thelephoraceae/Thelephoraceae_OTUs_98_sin_eucalyptus.xlsx"
dir_base   <- "C:/Users/andre/Documents/Mapas_Thelephoraceae/"
dir_salida <- paste0(dir_base, "unificado/")
dir.create(dir_salida, showWarnings = FALSE, recursive = TRUE)

# Region de cada pais (usada en las figuras A y B)
col_region <- c("Norteamérica"="#009E73","Caribe"="#E69F00",
                "Centroamérica"="#0072B2","Sudamérica"="#CC79A7")
region_de <- c(
  "Canada"="Norteamérica","United States"="Norteamérica","USA"="Norteamérica",
  "Mexico"="Norteamérica",
  "Cuba"="Caribe","Puerto Rico"="Caribe","Dominica"="Caribe",
  "Barbados"="Caribe","Republica Dominicana"="Caribe",
  "Costa Rica"="Centroamérica","Guatemala"="Centroamérica","Panama"="Centroamérica",
  "Colombia"="Sudamérica","Argentina"="Sudamérica","Brazil"="Sudamérica",
  "Guyana"="Sudamérica","Ecuador"="Sudamérica","Bolivia"="Sudamérica",
  "Chile"="Sudamérica","Venezuela"="Sudamérica")
orden_region <- c("Norteamérica","Caribe","Centroamérica","Sudamérica")

# Region de cada pais ( usada en la figura C )
col_region_c <- c("Norteamerica"    = "#009E73",
                  "Caribe"          = "#E69F00",
                  "Centroamerica"   = "#0072B2",
                  "Sudamerica"      = "#CC79A7")
region_de_c <- c(
  "Canada"="Norteamerica","United States"="Norteamerica","USA"="Norteamerica",
  "Mexico"="Norteamerica",
  "Cuba"="Caribe","Puerto Rico"="Caribe","Dominica"="Caribe",
  "Barbados"="Caribe","Republica Dominicana"="Caribe",
  "Costa Rica"="Centroamerica","Guatemala"="Centroamerica","Panama"="Centroamerica",
  "Colombia"="Sudamerica","Argentina"="Sudamerica","Brazil"="Sudamerica",
  "Guyana"="Sudamerica","Ecuador"="Sudamerica","Bolivia"="Sudamerica",
  "Chile"="Sudamerica","Venezuela"="Sudamerica")
orden_region_c <- c("Norteamerica","Caribe","Centroamerica","Sudamerica")


# ================================================================
#  2. CARGAR DATOS Y CONSTRUIR pais x OTU (compartido)
# ================================================================
df <- read_excel(ruta_excel) %>%
  rename(otu = OTU, pais = Country, localidad = Locality) %>%
  mutate(pais = trimws(pais),
         pais = case_when(pais %in% c("Mexico","México") ~ "Mexico", TRUE ~ pais))

pres <- df %>%
  filter(!is.na(pais), pais != "", !is.na(otu), otu != "",
         !is.na(localidad), localidad != "") %>%
  filter(!pais %in% EXCLUIR_PAISES) %>%
  distinct(pais, localidad, otu)

paises_ok <- pres %>%
  group_by(pais) %>%
  summarise(no = n_distinct(otu), .groups = "drop") %>%
  filter(no >= MIN_OTUS) %>%
  pull(pais)

cat("\nPaises incluidos en el analisis (>=", MIN_OTUS, "OTUs, sin Bolivia):\n")
print(paises_ok)


# ================================================================
#  A. RED CIRCULAR DE OTUs COMPARTIDOS
# ================================================================
cat("\n== A) Generando red circular ==\n")

ruta_png_A <- paste0(dir_salida, "red_otus_circular.png")
ruta_pdf_A <- paste0(dir_salida, "red_otus_circular.pdf")

pa <- pres %>% filter(pais %in% paises_ok) %>%
  distinct(pais, otu) %>% mutate(v = 1L) %>%
  pivot_wider(names_from = pais, values_from = v, values_fill = 0) %>%
  as.data.frame()
rownames(pa) <- pa$otu; pa$otu <- NULL
pa <- as.matrix(pa)

compartidos <- crossprod(pa)          # pais x pais (diagonal = riqueza)
riqueza_A   <- diag(compartidos)

# OTUs unicos (exclusivos) por pais
otus_en_n_paises <- rowSums(pa)
unicos <- sapply(colnames(pa), function(pp)
  sum(pa[, pp] == 1 & otus_en_n_paises == 1))

nodos <- data.frame(
  pais    = names(riqueza_A),
  riqueza = as.integer(riqueza_A),
  unicos  = as.integer(unicos[names(riqueza_A)]),
  region  = factor(unname(region_de[names(riqueza_A)]), levels = orden_region)) %>%
  arrange(region, desc(riqueza))
orden_paises <- nodos$pais

comp_tri <- compartidos
comp_tri[!upper.tri(comp_tri)] <- NA
aristas <- as.data.frame(as.table(comp_tri))
names(aristas) <- c("from", "to", "peso")
aristas <- aristas[!is.na(aristas$peso) & aristas$peso >= MIN_COMPARTIDOS, ]
aristas$from <- as.character(aristas$from)
aristas$to   <- as.character(aristas$to)

aristas$categoria <- cut(
  aristas$peso,
  breaks = c(0, 10, 30, 70, 120, Inf),
  labels = c("1-10", "11-30", "31-70", "71-120", ">120"))

g <- graph_from_data_frame(aristas, vertices = nodos[, c("pais","riqueza","unicos","region")],
                           directed = FALSE)

fig_A <- ggraph(g, layout = "linear", circular = TRUE) +
  geom_edge_arc(aes(colour = categoria, width = categoria, alpha = categoria)) +
  scale_edge_colour_manual(
    values = c("1-10"   = "#cccccc",
               "11-30"  = "#9ecae1",
               "31-70"  = "#3182bd",
               "71-120" = "#08519c",
               ">120"   = "#08306b"),
    name = "OTUs compartidos") +
  scale_edge_width_manual(
    values = c("1-10" = 0.5, "11-30" = 1.4, "31-70" = 2.4,
               "71-120" = 3.3, ">120" = 4.2),
    name = "OTUs compartidos") +
  scale_edge_alpha_manual(
    values = c("1-10" = 0.5, "11-30" = 0.75, "31-70" = 0.9,
               "71-120" = 0.97, ">120" = 1),
    name = "OTUs compartidos") +
  geom_node_point(aes(size = riqueza, fill = region),
                  shape = 21, colour = "white", stroke = 1) +
  scale_size(range = c(8, 22), guide = "none") +
  scale_fill_manual(values = col_region, name = "Region") +
  geom_node_text(aes(label = unicos), size = 3.5 * ESCALA_TEXTO,
                 fontface = "bold", colour = "white") +
  geom_node_text(aes(label = name), size = 4 * ESCALA_TEXTO,
                 fontface = "bold", nudge_y = 0.12, repel = FALSE) +
  labs(title = "Red de OTUs compartidos de Thelephoraceae entre paises",
       subtitle = "Numero dentro del nodo = OTUs unicos del pais | grosor y color de la linea = OTUs compartidos") +
  coord_fixed(clip = "off") +
  theme_void(base_size = 13 * ESCALA_TEXTO) +
  theme(plot.title = element_text(face = "bold", size = 20 * ESCALA_TEXTO),
        plot.subtitle = element_text(colour = "grey40", size = 13 * ESCALA_TEXTO),
        legend.position = "right",
        legend.title = element_text(size = 15 * ESCALA_TEXTO, face = "bold"),
        legend.text  = element_text(size = 13 * ESCALA_TEXTO),
        legend.key.size = unit(1 * ESCALA_TEXTO, "cm"),
        plot.margin = margin(20, 40, 20, 40)) +
  guides(fill = guide_legend(override.aes = list(size = 7 * ESCALA_TEXTO)))

ggsave(ruta_png_A, fig_A, width = 12 * ESCALA_TAMANO, height = 10 * ESCALA_TAMANO,
       dpi = 300, bg = "white")
ggsave(ruta_pdf_A, fig_A, width = 12 * ESCALA_TAMANO, height = 10 * ESCALA_TAMANO,
       device = cairo_pdf)

cat("  PNG :", ruta_png_A, "\n")
cat("  PDF :", ruta_pdf_A, "\n")
cat("  OTUs unicos por pais:\n"); print(unicos[orden_paises])
cat("  Aristas dibujadas (>=", MIN_COMPARTIDOS, "compartidos):", nrow(aristas), "\n")


# ================================================================
#  B. CURVAS DE ACUMULACION POR PAIS CON BANDERAS
# ================================================================
cat("\n== B) Generando curvas por pais con banderas ==\n")

dir_flags <- paste0(dir_salida, "banderas/")
dir.create(dir_flags, showWarnings = FALSE)
ruta_png_B <- paste0(dir_salida, "curvas_por_pais_riqueza_banderas.png")
ruta_pdf_B <- paste0(dir_salida, "curvas_por_pais_riqueza_banderas.pdf")

inc_list <- lapply(paises_ok, function(pp) {
  sub <- pres %>% filter(pais == pp)
  c(n_distinct(sub$localidad),
    sub %>% count(otu, name = "f") %>% pull(f) %>% sort(decreasing = TRUE))
})
names(inc_list) <- paises_ok

riqueza_B <- sapply(inc_list, function(v) length(v) - 1)   # OTUs = largo - 1 (el T)

orden_df <- data.frame(
  pais    = names(riqueza_B),
  riqueza = as.integer(riqueza_B),
  region  = factor(unname(region_de[names(riqueza_B)]), levels = orden_region)) |>
  (\(d) d[order(d$region, -d$riqueza), ])()
paises_ord <- orden_df$pais

# Descargar banderas (flagcdn.com) 
iso2 <- countrycode(paises_ord, "country.name", "iso2c")
names(iso2) <- paises_ord
flag_path <- setNames(rep(NA_character_, length(paises_ord)), paises_ord)
for (pp in paises_ord) {
  code <- tolower(iso2[[pp]])
  dest <- paste0(dir_flags, code, ".png")
  if (!file.exists(dest)) {
    url <- paste0("https://flagcdn.com/w160/", code, ".png")
    ok <- tryCatch({ download.file(url, dest, mode = "wb", quiet = TRUE); TRUE },
                   error = function(e) FALSE)
    if (!ok) next
  }
  if (file.exists(dest)) flag_path[[pp]] <- dest
}

hacer_panel <- function(pp) {
  out_c <- iNEXT(inc_list[pp], q = 0, datatype = "incidence_freq", endpoint = NULL)
  reg   <- unname(region_de[pp])
  cc    <- col_region[[reg]]

  g <- ggiNEXT(out_c, type = 1) +
    scale_colour_manual(values = setNames(cc, pp)) +
    scale_fill_manual(values   = setNames(cc, pp)) +
    scale_shape_manual(values  = 19) +
    guides(shape = "none", colour = "none", fill = "none", linetype = "none") +
    labs(title = paste0(pp, "  (", riqueza_B[[pp]], " OTUs)"),
         x = NULL, y = NULL) +
    theme_bw(base_size = 10 * ESCALA_TEXTO) +
    theme(legend.position = "none",
          plot.title = element_text(face = "bold", size = 11 * ESCALA_TEXTO),
          panel.grid.minor = element_blank())

  panel <- ggdraw(g)
  if (!is.na(flag_path[[pp]])) {
    panel <- panel + draw_image(flag_path[[pp]],
                                x = 0.80, y = 0.16, width = 0.16, height = 0.13)
  }
  panel
}

cat("Generando paneles por pais...\n")
paneles <- lapply(paises_ord, hacer_panel)

grid_paneles <- plot_grid(plotlist = paneles, ncol = 4)
titulo <- ggdraw() + draw_label(
  "Curvas de acumulacion de OTUs de Thelephoraceae por pais (ordenadas por riqueza)",
  fontface = "bold", size = 15 * ESCALA_TEXTO)
subtit <- ggdraw() + draw_label(
  "q0 = riqueza | linea solida = rarefaccion, punteada = extrapolacion | eje X = localidades, eje Y = OTUs",
  size = 10 * ESCALA_TEXTO, colour = "grey40")
fig_B <- plot_grid(titulo, subtit, grid_paneles,
                   ncol = 1, rel_heights = c(0.05, 0.03, 1))

n_filas <- ceiling(length(paises_ord) / 4)
alto_B  <- (3.0 * n_filas + 1) * ESCALA_TAMANO
ancho_B <- 15 * ESCALA_TAMANO

ggsave(ruta_png_B, fig_B, width = ancho_B, height = alto_B, dpi = 300,
       bg = "white", limitsize = FALSE)
ggsave(ruta_pdf_B, fig_B, width = ancho_B, height = alto_B,
       device = cairo_pdf, limitsize = FALSE)

cat("  PNG :", ruta_png_B, "\n")
cat("  PDF :", ruta_pdf_B, "\n")
cat("  Orden por riqueza:\n"); print(riqueza_B[paises_ord])


# ================================================================
#  C. DENDROGRAMA UPGMA DE PAISES 
# ================================================================
cat("\n== C) Generando dendrograma UPGMA ==\n")

ruta_png_C <- paste0(dir_salida, "upgma_paises.png")
ruta_pdf_C <- paste0(dir_salida, "upgma_paises.pdf")

comm_bin <- pres %>% filter(pais %in% paises_ok) %>%
  distinct(pais, otu) %>% mutate(v = 1L) %>%
  pivot_wider(names_from = otu, values_from = v, values_fill = 0) %>%
  as.data.frame()
rownames(comm_bin) <- comm_bin$pais; comm_bin$pais <- NULL
comm_bin <- as.matrix(comm_bin)

dist_jac <- vegdist(comm_bin, method = "jaccard", binary = TRUE)
hc <- hclust(dist_jac, method = "average")   # average = UPGMA

# Estirar visualmente la zona alta (0.85-1.0)
POT <- 6
hc$height <- hc$height ^ POT

ddata <- dendro_data(hc, type = "rectangle")
labs_c <- label(ddata)
labs_c$region <- factor(unname(region_de_c[as.character(labs_c$label)]),
                        levels = orden_region_c)

# Traducir nombres de paises a espanol
nombre_es <- c("USA"="Estados Unidos","United States"="Estados Unidos",
               "Mexico"="Mexico","Canada"="Canada","Cuba"="Cuba",
               "Puerto Rico"="Puerto Rico","Dominica"="Dominica","Barbados"="Barbados",
               "Costa Rica"="Costa Rica","Guatemala"="Guatemala","Panama"="Panama",
               "Colombia"="Colombia","Argentina"="Argentina","Brazil"="Brasil",
               "Guyana"="Guyana","Ecuador"="Ecuador",
               "Chile"="Chile","Venezuela"="Venezuela")
labs_c$label_es <- ifelse(is.na(nombre_es[as.character(labs_c$label)]),
                          as.character(labs_c$label), nombre_es[as.character(labs_c$label)])

ticks_reales <- c(0.85, 0.90, 0.95, 1.0)
ticks_pos    <- ticks_reales ^ POT
sep <- max(hc$height) * 0.03

fig_C <- ggplot() +
  geom_segment(data = segment(ddata),
               aes(x = x, y = y, xend = xend, yend = yend),
               colour = "grey45", linewidth = 0.7) +
  geom_point(data = labs_c, aes(x = x, y = y, colour = region),
             size = 3 * ESCALA_TEXTO, show.legend = TRUE) +
  geom_text(data = labs_c, aes(x = x, y = y - sep, label = label_es, colour = region),
            hjust = 0, size = 4.3 * ESCALA_TEXTO, fontface = "bold", show.legend = FALSE) +
  coord_flip(clip = "off") +
  scale_y_reverse(breaks = ticks_pos, labels = ticks_reales,
                  expand = expansion(mult = c(0.03, 0.28)),
                  name = "Distancia de Jaccard") +
  scale_x_continuous(breaks = NULL, name = NULL, expand = expansion(add = 0.7)) +
  scale_colour_manual(values = col_region_c, name = "Region") +
  guides(colour = guide_legend(override.aes = list(label = "", size = 4 * ESCALA_TEXTO))) +
  labs(title = "Similitud de composicion de OTUs entre paises (UPGMA)",
       subtitle = "Agrupamiento por distancia de Jaccard (diversidad beta): valores mas bajos = mayor proporcion de OTUs compartidos") +
  theme_minimal(base_size = 13 * ESCALA_TEXTO) +
  theme(panel.grid.major.y = element_blank(),
        panel.grid.minor    = element_blank(),
        plot.title          = element_text(face = "bold", size = 20 * ESCALA_TEXTO),
        plot.subtitle       = element_text(colour = "grey40", size = 13 * ESCALA_TEXTO),
        legend.position     = "top",
        legend.title        = element_text(face = "bold", size = 15 * ESCALA_TEXTO),
        legend.text         = element_text(size = 13 * ESCALA_TEXTO),
        plot.margin         = margin(15, 60, 15, 15))

ggsave(ruta_png_C, fig_C, width = 11 * ESCALA_TAMANO, height = 9 * ESCALA_TAMANO,
       dpi = 300, bg = "white")
ggsave(ruta_pdf_C, fig_C, width = 11 * ESCALA_TAMANO, height = 9 * ESCALA_TAMANO,
       device = cairo_pdf)

cat("  PNG :", ruta_png_C, "\n")
cat("  PDF :", ruta_pdf_C, "\n")


# ================================================================
#  RESUMEN FINAL
# ================================================================
cat("\n================================================================\n")
cat("Listo! Las 3 figuras\n")
cat("se guardaron en:\n  ", dir_salida, "\n")
cat("================================================================\n")
