# ================================================================
#  Mapa de distribucion y riqueza de OTUs de Thelephoraceae en America
#
#  Archivo de entrada: Thelephoraceae_OTUs98_sin_eucalyptus.xlsx
#
#  1. Carga el Excel con las coordenadas de cada registro
#  2. Calcula riqueza de OTUs por localidad
#  3. Mapa con orografia (relieve/elevacion) como fondo
#  4. Capa de calor con stat_density_2d
#  5. Guarda en PNG y PDF
#
#  Columnas del Excel que se usan:
#   OTU, Locality, Country, Biome, Latitude, Longitude
# ================================================================


# -- 0. INSTALAR Y CARGAR PAQUETES --------------------------------
options(pkgType = "binary")

paquetes <- c("sf", "dplyr", "readxl",
              "rnaturalearth", "rnaturalearthdata",
              "ggplot2", "scales", "terra", "tidyterra",
              "cowplot",
              "elevatr",       # raster de elevacion
              "ggnewscale")    # doble escala fill en ggplot2

for (p in paquetes) {
  if (!requireNamespace(p, quietly = TRUE))
    install.packages(p, type = "binary")
}

library(sf);               library(dplyr)
library(readxl)
library(rnaturalearth);    library(rnaturalearthdata)
library(ggplot2);          library(scales)
library(terra);            library(tidyterra)
library(cowplot);          library(elevatr)
library(ggnewscale)


# -- 1. RUTAS -----------------------------------------------------
ruta_excel  <- "C:/Users/andre/Documents/Mapas_Thelephoraceae/Thelephoraceae_OTUs98_sin_eucalyptus.xlsx"

# Archivos de salida con orografia
ruta_mapa2  <- "C:/Users/andre/Documents/Mapas_Thelephoraceae/mapa_diversidad_OTU_orografia_OTUs98.png"
ruta_pdf    <- "C:/Users/andre/Documents/Mapas_Thelephoraceae/mapa_diversidad_OTU_orografia_OTUs98.pdf"


# -- 2. CARGAR Y RENOMBRAR COLUMNAS -------------------------------
df <- read_excel(ruta_excel)

cat("Columnas detectadas en el Excel:\n")
print(names(df))

df <- df %>%
  rename(
    lon_orig  = Longitude,
    lat_orig  = Latitude,
    pais      = Country,
    localidad = Locality,
    bioma     = Biome,
    otu       = OTU
  )

# Forzar coordenadas a numerico (por si Excel las leyo como texto)
df <- df %>%
  mutate(
    lon_orig = suppressWarnings(as.numeric(lon_orig)),
    lat_orig = suppressWarnings(as.numeric(lat_orig))
  )

cat("\nRegistros totales :", nrow(df), "\n")
cat("OTUs unicos       :", n_distinct(df$otu), "\n")


# -- 3. MAPA MUNDIAL ----------------------------------------------
mundo <- ne_countries(scale = "medium", returnclass = "sf") %>%
  select(name, geometry)

crs_geo       <- st_crs(4326)
st_crs(mundo) <- crs_geo

america_bbox  <- st_bbox(c(xmin = -170, xmax = -30,
                            ymin =  -60, ymax =  85), crs = crs_geo)
mundo_america <- st_crop(mundo, america_bbox)


# -- 3b. RASTER DE ELEVACION PARA OROGRAFIA -----------------------
cat("\nDescargando raster de elevacion (puede tardar 1-2 min)...\n")

bbox_america <- st_as_sf(
  st_as_sfc(st_bbox(c(xmin = -170, xmax = -30,
                       ymin =  -60, ymax =  85),
                    crs = crs_geo))
)

# z=4 da buena resolucion para America completa; 
elev_rast  <- get_elev_raster(locations = bbox_america, z = 4, clip = "tile")
elev_terra <- rast(elev_rast)
elev_terra <- crop(elev_terra, vect(bbox_america))

# El oceano queda transparente (valores negativos -> NA)
elev_terra[elev_terra < 0] <- NA

# Convertir a data.frame para geom_raster
elev_df        <- as.data.frame(elev_terra, xy = TRUE)
names(elev_df) <- c("x", "y", "elev")
elev_df        <- elev_df[!is.na(elev_df$elev), ]

cat("Raster de elevacion listo. Filas en tierra:", nrow(elev_df), "\n")


# -- 4. FILTRAR REGISTROS SIN COORDENADAS -------------------------
n_antes   <- nrow(df)
df_limpio <- df %>% filter(!is.na(lon_orig), !is.na(lat_orig))
n_despues <- nrow(df_limpio)

cat("\nRegistros con coordenada valida :", n_despues, "\n")
cat("Registros descartados (sin lat/lon o no numericas):",
    n_antes - n_despues, "\n")


# -- 5. RIQUEZA DE OTUs POR LOCALIDAD -----------------------------
riqueza <- df_limpio %>%
  mutate(lon_r = round(lon_orig, 2),
         lat_r = round(lat_orig, 2)) %>%
  group_by(lon_r, lat_r) %>%
  summarise(n_OTUs      = n_distinct(otu),
            n_registros = n(),
            .groups     = "drop")

cat("\nLocalidades unicas         :", nrow(riqueza), "\n")
cat("Riqueza maxima en un punto :", max(riqueza$n_OTUs), "\n")


# -- 6. PREPARAR DATOS PARA MAPA DE CALOR -------------------------
riqueza_expandida <- riqueza[rep(seq_len(nrow(riqueza)), riqueza$n_OTUs), ]


# -- 7. PANEL DE LEYENDA (etiquetas dinamicas segun el max real) --
max_otu <- max(riqueza$n_OTUs)
lab_top <- max_otu
lab_4   <- round(max_otu * 0.75)
lab_3   <- round(max_otu * 0.50)
lab_2   <- round(max_otu * 0.25)
lab_1   <- 1

panel_derecho <- ggplot() +
  theme_void() +
  annotate("text", x = 0.5, y = 0.74,
           label = "OTU richness\n(per sampling locality)",
           size = 3.2, hjust = 0.5, fontface = "bold") +
  annotate("rect", xmin = 0.15, xmax = 0.55,
           ymin = 0.18, ymax = 0.68,
           fill = "transparent", colour = "grey30", linewidth = 0.5) +
  geom_tile(data = data.frame(
              y = seq(0.18, 0.68, length.out = 100),
              x = 0.35,
              v = seq(0, 1, length.out = 100)),
            aes(x = x, y = y, fill = v),
            width = 0.40, height = 0.006) +
  scale_fill_gradientn(
    colours = c("#4b0082","#b22222","#ff4500",
                "#ff8c00","#ffd700","#ffff00"),
    guide   = "none") +
  annotate("text", x=0.60, y=0.68, label=lab_top, size=3.2, hjust=0) +
  annotate("text", x=0.60, y=0.58, label=lab_4,   size=3.2, hjust=0) +
  annotate("text", x=0.60, y=0.46, label=lab_3,   size=3.2, hjust=0) +
  annotate("text", x=0.60, y=0.33, label=lab_2,   size=3.2, hjust=0) +
  annotate("text", x=0.60, y=0.18, label=lab_1,   size=3.2, hjust=0) +
  xlim(0, 1.3) + ylim(0, 1)


# -- 8. MAPA CON OROGRAFIA ----------------------------------------
mapa_sin_leyenda <- ggplot() +

  # Fondo oceano (azul claro)
  geom_sf(data = mundo_america, fill = "#a8d8ea", colour = NA) +

  # Orografia: raster de elevacion con paleta tipo relieve fisico
  geom_raster(data = elev_df,
              aes(x = x, y = y, fill = elev),
              interpolate = TRUE) +
  scale_fill_gradientn(
    colours  = c("#2d6a1f",   # tierras bajas, verde oscuro
                 "#6b9e3e",   # llanuras, verde medio
                 "#c8b86a",   # mesetas, dorado
                 "#c4a882",   # zonas altas, beige
                 "#e8e0d0",   # nieves perpetuas/picos, casi blanco
                 "#ffffff"),  # cimas maximas, blanco
    values   = scales::rescale(c(0, 300, 1200, 2500, 4500, 6900)),
    na.value = "#a8d8ea",     # oceano
    guide    = "none"
  ) +

  # Segunda escala fill para la capa de densidad de OTUs
  new_scale_fill() +

  # Capa de calor OTUs
  stat_density_2d(
    data    = riqueza_expandida,
    aes(x = lon_r, y = lat_r, fill = after_stat(density)),
    geom    = "raster",
    contour = FALSE,
    h       = c(3, 3),
    n       = 400
  ) +
  scale_fill_gradientn(
    colours  = c("transparent", "#4b0082", "#b22222",
                 "#ff4500", "#ff8c00", "#ffd700", "#ffff00"),
    values   = scales::rescale(c(0, 0.00001, 0.003,
                                  0.007, 0.011, 0.016, 0.022)),
    na.value = "transparent",
    guide    = "none"
  ) +

  # Bordes de paises encima
  geom_sf(data = mundo_america, fill = NA, colour = "white", linewidth = 0.2) +

  coord_sf(xlim = c(-170, -30), ylim = c(-60, 85), expand = FALSE) +

  labs(
    title    = "Distribution and OTU richness of Thelephoraceae in America",
    subtitle = paste0(nrow(riqueza), " sampled localities  |  ",
                      n_distinct(df_limpio$otu), " OTUs total"),
    x = "Longitude", y = "Latitude"
  ) +

  theme_bw(base_size = 12) +
  theme(
    panel.background = element_rect(fill = "#a8d8ea", colour = NA),
    panel.grid.major = element_line(colour = "white", linewidth = 0.15,
                                    linetype = "dotted"),
    panel.grid.minor = element_blank(),
    panel.border     = element_rect(colour = "grey30", linewidth = 0.6),
    plot.title       = element_text(size = 13, face = "bold",
                                    margin = margin(b = 4)),
    plot.subtitle    = element_text(size = 10, colour = "grey40",
                                    margin = margin(b = 8)),
    plot.background  = element_rect(fill = "white", colour = NA),
    legend.position  = "none"
  )


# -- 9. UNIR Y GUARDAR PNG + PDF ----------------------------------
plot_final <- plot_grid(
  mapa_sin_leyenda,
  panel_derecho,
  ncol       = 2,
  rel_widths = c(10, 1.6)
)

ggsave(ruta_mapa2, plot_final,
       width = 13, height = 10, dpi = 300, bg = "white")

ggsave(ruta_pdf, plot_final,
       width = 13, height = 10, device = cairo_pdf)

cat("\n-- Archivos generados --\n")
cat("  Mapa PNG :", ruta_mapa2, "\n")
cat("  Mapa PDF :", ruta_pdf,   "\n")
cat("\nListo!\n")
