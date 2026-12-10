# =====================================================================
#  areas_DEC Configuración de las 6 áreas del DEC y el mapa
#
#  Construye las áreas a partir de las capas ORIGINALES:
#    - Morrone et al. (2022): NeotropicMap_Geo.shp   (provincias 1–57)
#    - Romano (2017) / Morrone (2015): región Andina  (Patagonia)
#  y genera:
#    - areas_DEC_v2.tif   raster de áreas (para codificar registros)
#    - areas_DEC_v2.gpkg  polígonos de las 6 áreas
#    - asignacion_provincias_v2.csv  (qué provincia fue a qué área)
#    - mapa_areas_DEC_v2.png / .pdf 
# =====================================================================

if (.Platform$OS.type == "windows") options(pkgType = "binary")
for (p in c("sf", "terra", "ggplot2", "dplyr", "maps", "mapdata", "elevatr"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressMessages({ library(sf); library(terra); library(ggplot2); library(dplyr)
                   library(maps); library(mapdata) })
sf_use_s2(FALSE)

# ---------------------------- CONFIGURACIÓN --------------------------
dir_mapas   <- "C:/Users/andre/Documents/DEC/Mapas_areas"
morrone_shp <- file.path(dir_mapas, "NeotropicMap_Geo.shp")
romano_shp  <- file.path(dir_mapas, "Romano GM - Data in Brief - Andean region.shp")
relieve_tif <- file.path(dir_mapas, "relieve_america.tif")   # si no existe, se descarga

idioma       <- "es"     # "es" o "en"
resolucion   <- 0.05     # tamaño de celda en grados (~5 km)
umbral_andes <- 1000     # m s.n.m.: desde aquí, las provincias cuentan como Andes
xlim <- c(-170, -30); ylim <- c(-57, 84)

# Provincias de Morrone et al. (2022), numeradas como en su mapa de ecoregiones -> área
#   A Neártica | B Neotropical septentrional | C Antillana | D Andina |
#   E Neotropical meridional | F Patagónica (F se toma de Romano 2017, ver abajo)
asignacion <- c(
  "1" = "B",  "2" = "B",  "3" = "A",  "4" = "A",  "5" = "B",            # Zona de Transición Mexicana
  "6" = "C",  "7" = "C",  "8" = "C",  "9" = "C", "10" = "C", "11" = "C", "12" = "C",  # Antillas
  "13" = "B", "14" = "B", "15" = "B", "16" = "B", "17" = "B",           # dominio Mesoamericano
  setNames(rep("E", 33), as.character(18:50)),                          # Pacífico, Brasileña, Chaqueña
  "39" = "D",                                                           # Yungas
  "51" = "D", "52" = "D", "53" = "D", "54" = "D", "55" = "D", "56" = "D", "57" = "D")  # ZTS
asignacion <- asignacion[!duplicated(names(asignacion), fromLast = TRUE)]

# Provincias que mezclan cordillera y tierras bajas: se dividen por altitud
andes_por_altitud <- c(18, 20, 22, 24, 29, 33, 38)  # Cauca, Ecuadorian, Guajira, Magdalena,
                                                    # Western Ecuador, Napo, Ucayali
# Subregiones de la región Andina (Romano 2017) que forman el área F Patagónica
romano_F <- c("Subantarctic", "Patagonian", "Central Chilean")
# ---------------------------------------------------------------------

nombres_prov <- c("Chiapas Highlands", "Sierra Madre del Sur", "Sierra Madre Occidental",
  "Sierra Madre Oriental", "Transmexican Volcanic Belt", "Bahama", "Cayman Islands", "Cuban",
  "Hispaniola", "Jamaica", "Lesser Antilles", "Puerto Rico", "Balsas Basin", "Mosquito",
  "Pacific Lowlands", "Veracruzan", "Yucatan Peninsula", "Cauca", "Choco-Darien", "Ecuadorian",
  "Galapagos Islands", "Guajira", "Guatuso-Talamanca", "Magdalena", "Puntarenas-Chiriqui",
  "Sabana", "Trinidad", "Venezuelan", "Western Ecuador", "Guianan Lowlands", "Guianan", "Imeri",
  "Napo", "Para", "Roraima", "Madeira", "Rondonia", "Ucayali", "Yungas", "Xingu-Tapajos",
  "Caatinga", "Cerrado", "Chaco", "Pampean", "Araucaria Forest", "Atlantic",
  "Chapada Diamantina", "Esteros del Ibera", "Parana Forest", "Southern Espinhaco",
  "Atacama", "Comechingones", "Cuyan High Andean", "Desert", "Monte", "Paramo", "Puna")
codigo <- c(A = 1, B = 2, C = 3, D = 4, E = 5, F = 6)
letra  <- names(codigo)

# ---- 1. Capas originales --------------------------------------------
arregla <- function(x) { x <- st_make_valid(x); x[!st_is_empty(x), ] }
explota <- function(x) suppressWarnings(st_cast(st_cast(x, "MULTIPOLYGON"), "POLYGON"))
mor <- arregla(st_read(morrone_shp, quiet = TRUE))
mor$prov <- trimws(sub(" [Pp]rovince$", "", mor$Provincias))
mor$id   <- match(mor$prov, nombres_prov)
if (any(is.na(mor$id) & mor$prov != "N/A"))
  stop("Provincias sin número: ", paste(mor$prov[is.na(mor$id) & mor$prov != "N/A"], collapse = ", "))

rom <- st_read(romano_shp, quiet = TRUE); suppressWarnings(st_crs(rom) <- 4326); rom <- arregla(rom)

plantilla <- rast(ext(c(xlim, ylim)), res = resolucion, crs = "EPSG:4326")

# Raster con el número de provincia de Morrone
prov_r <- rasterize(vect(mor[!is.na(mor$id), ]), plantilla, field = "id", touches = TRUE)
area_r <- classify(prov_r, cbind(as.numeric(names(asignacion)), codigo[asignacion]))

# ---- 2. Andes por altitud ---------------------------------------------
if (file.exists(relieve_tif)) {
  elev <- rast(relieve_tif)
} else {
  message("Descargando relieve...")
  caja <- st_as_sf(st_as_sfc(st_bbox(c(xmin = xlim[1], xmax = xlim[2],
                                       ymin = ylim[1], ymax = ylim[2]), crs = 4326)))
  elev <- rast(elevatr::get_elev_raster(caja, z = 4, clip = "tile"))
  elev <- crop(elev, ext(c(xlim, ylim)))
  if (res(elev)[1] < 0.06) elev <- aggregate(elev, fact = round(0.06 / res(elev)[1]), fun = mean)
  writeRaster(elev, relieve_tif, overwrite = TRUE)
}
elev_g <- resample(elev, plantilla, method = "bilinear")
ladera <- prov_r %in% andes_por_altitud
area_r[ladera & elev_g >= umbral_andes] <- codigo[["D"]]
area_r[ladera & elev_g <  umbral_andes] <- codigo[["E"]]

# ---- 3. Neártica (Romano) ---------------
na_norte <- explota(mor[mor$prov == "N/A", ])
na_norte <- na_norte[suppressWarnings(st_coordinates(st_point_on_surface(na_norte)))[, 2] > 15, ]
area_r <- cover(area_r, rasterize(vect(na_norte), plantilla, field = codigo[["A"]], touches = TRUE))
area_r <- cover(area_r, rasterize(vect(rom[rom$Sub_region %in% romano_F, ]), plantilla,
                                  field = codigo[["F"]], touches = TRUE))

# Tierra firme de América (para EUA, Canadá, Groenlandia)
mundo <- st_as_sf(map("worldHires", plot = FALSE, fill = TRUE)); suppressWarnings(st_crs(mundo) <- 4326)
mundo <- explota(arregla(mundo))
pt <- suppressWarnings(st_coordinates(st_point_on_surface(mundo)))
mundo <- mundo[pt[, 1] > xlim[1] & pt[, 1] < xlim[2] & pt[, 2] > ylim[1] & pt[, 2] < ylim[2] &
               !(pt[, 1] < -140 & pt[, 2] < 30) &            # sin Hawái
               !(pt[, 1] > -33  & pt[, 2] > 30), ]            # sin Azores
tierra <- rasterize(vect(mundo), plantilla, field = 1, touches = TRUE)
tierra <- cover(tierra, classify(area_r, cbind(1:6, 1)))     # incluye lo que ya tiene área

# Norteamérica sin área -> Neártica
y_celda <- init(plantilla, "y")
area_r[is.na(area_r) & !is.na(tierra) & y_celda > 24] <- codigo[["A"]]

# Bordes entre capas, costas: área de la celda vecina más frecuente
for (i in 1:60) {
  faltan <- is.na(area_r) & !is.na(tierra)
  if (global(faltan, "sum", na.rm = TRUE)[1, 1] == 0) break
  vecinos <- focal(area_r, w = 3, fun = "modal", na.rm = TRUE, na.policy = "only")
  area_r <- mask(vecinos, tierra)
}
# Islas aisladas (~1° alrededor)
for (i in 1:10) {
  if (global(is.na(area_r) & !is.na(tierra), "sum", na.rm = TRUE)[1, 1] == 0) break
  area_r <- mask(focal(area_r, w = 41, fun = "modal", na.rm = TRUE, na.policy = "only"), tierra)
}
area_r <- mask(area_r, tierra)
cat("Celdas sin área (solo islas oceánicas remotas, a >1° de cualquier área):",
    global(is.na(area_r) & !is.na(tierra), "sum", na.rm = TRUE)[1, 1], "\n")
names(area_r) <- "area"
writeRaster(area_r, file.path(dir_mapas, "areas_DEC_v2.tif"), overwrite = TRUE, datatype = "INT1U")

# ---- 4. Polígonos y tabla de asignación -----------------------------------
areas <- st_as_sf(as.polygons(area_r, dissolve = TRUE))
areas$area <- letra[areas$area]
nom <- list(es = c(A = "Neártica", B = "Neotropical septentrional", C = "Antillana",
                   D = "Andina", E = "Neotropical meridional", F = "Patagónica"),
            en = c(A = "Nearctic", B = "Northern Neotropical", C = "Antillean",
                   D = "Andean", E = "Southern Neotropical", F = "Patagonian"))[[idioma]]
areas$etq <- paste(areas$area, nom[areas$area])
st_write(areas, file.path(dir_mapas, "areas_DEC_v2.gpkg"), delete_dsn = TRUE, quiet = TRUE)

tabla <- data.frame(numero = 1:57, provincia = nombres_prov,
                    area = asignacion[as.character(1:57)],
                    nota = ifelse(1:57 %in% andes_por_altitud,
                                  paste0("D si >= ", umbral_andes, " m; E por debajo"), ""))
tabla <- rbind(tabla, data.frame(numero = NA, provincia = paste("Romano 2017:", romano_F),
                                 area = "F", nota = ""))
write.csv(tabla, file.path(dir_mapas, "asignacion_provincias_v2.csv"), row.names = FALSE,
          fileEncoding = "UTF-8")

# ---- 5. Mapa (mismo estilo que mapa_areas_DEC) ------------------------------
col_area <- c(A = "#3E7CC9", B = "#E07B39", C = "#A24DBF",
              D = "#C9A227", E = "#2E9455", F = "#D0466A")
oceano <- "#DCE9F2"

elev_m <- elev_g; elev_m[elev_m < 0 | is.na(elev_m)] <- 0
somb <- shade(terrain(elev_m, "slope", unit = "radians") * 3,
              terrain(elev_m, "aspect", unit = "radians"), angle = 40, direction = 315)
s <- values(somb)[, 1]; s[is.na(s)] <- sin(40 * pi / 180)
q <- quantile(s, c(0.01, 0.99), na.rm = TRUE)
luz <- pmin(1, pmax(0, (s - q[1]) / diff(q)))

cod <- values(area_r)[, 1]
rgb0 <- col2rgb(ifelse(is.na(cod), oceano, col_area[letra[cod]])) / 255
f <- 0.55 + 0.6 * luz; f[is.na(cod)] <- 1
rgb1 <- sweep(rgb0, 2, f, "*"); rgb1[rgb1 > 1] <- 1
img <- as.raster(matrix(rgb(rgb1[1, ], rgb1[2, ], rgb1[3, ]),
                        nrow = nrow(area_r), ncol = ncol(area_r), byrow = TRUE))

mapa <- ggplot() +
  annotation_raster(img, xmin = xlim[1], xmax = xlim[2], ymin = ylim[1], ymax = ylim[2],
                    interpolate = TRUE) +
  geom_sf(data = areas, aes(fill = etq), colour = NA, alpha = 0) +
  geom_sf(data = areas, fill = NA, colour = alpha("white", 0.7), linewidth = 0.08) +
  scale_fill_manual(values = setNames(col_area[areas$area], areas$etq),
                    name = if (idioma == "es") "Área" else "Area",
                    guide = guide_legend(override.aes = list(alpha = 1, colour = NA))) +
  coord_sf(xlim = xlim, ylim = ylim, expand = FALSE) +
  scale_x_continuous(breaks = seq(-160, -40, 20)) +
  scale_y_continuous(breaks = seq(-40, 80, 20)) +
  theme_bw(base_size = 11) +
  theme(panel.background  = element_rect(fill = oceano, colour = NA),
        panel.grid        = element_line(colour = "white", linewidth = 0.2, linetype = "dotted"),
        panel.border      = element_rect(fill = NA, colour = "grey30", linewidth = 0.5),
        axis.title        = element_blank(),
        axis.text         = element_text(colour = "grey30", size = 8),
        legend.position   = c(0.03, 0.04), legend.justification = c(0, 0),
        legend.background = element_rect(fill = alpha("white", 0.92), colour = NA),
        legend.key.size   = unit(0.5, "cm"),
        legend.title      = element_text(face = "bold", size = 10),
        legend.text       = element_text(size = 9))

salida <- file.path(dir_mapas, "mapa_areas_DEC_v2")
ggsave(paste0(salida, ".png"), mapa, width = 7.5, height = 8, dpi = 300, bg = "white")
ggsave(paste0(salida, ".pdf"), mapa, width = 7.5, height = 8, device = cairo_pdf)
cat("Listo. Archivos en", dir_mapas, "\n")
