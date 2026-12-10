# =====================================================================
#  00_comun.R
#  Parámetros, lectura del DEC (RevBayes)
#  Figuras DEC — Thelephoraceae en América
#
#  Este archivo NO se corre solo: lo cargan 01_circular.R,
#  02_rectangular.R y 03_historia.R con source().
# =====================================================================

suppressPackageStartupMessages({
  library(treeio); library(ggtree); library(ape)
  library(ggplot2); library(dplyr); library(tidyr)
  library(sf); library(patchwork)
})
options(warn = 1)
sf::sf_use_s2(FALSE)

# ---------------------------------------------------------------------
# 1. RUTAS
# ---------------------------------------------------------------------
if (!exists("dir_res"))      dir_res      <- "C:/Users/andre/Documents/DEC/resultados/fijo"
if (!exists("archivo_ase"))  archivo_ase  <- file.path(dir_res, "DEC_fijo_c1234.ase.tre")
if (!exists("archivo_lab"))  archivo_lab  <- file.path(dir_res, "DEC_fijo.state_labels.txt")
if (!exists("archivo_gpkg")) archivo_gpkg <- "C:/Users/andre/Documents/DEC/Mapas_areas/areas_DEC_v2.gpkg"
if (!exists("dir_fig"))      dir_fig      <- file.path(dir_res, "figuras")
dir.create(dir_fig, showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------------
# 2. ÁREAS, NOMBRES Y COLORES
#    El orden de 'areas' es el orden de los dígitos en state_labels
#    (100000 = A, 010000 = B, ...).
# ---------------------------------------------------------------------
areas <- c("A", "B", "C", "D", "E", "F")
nombres_area <- c(A = "Neártica",
                  B = "Neotropical septentrional",
                  C = "Antillana",
                  D = "Andina",
                  E = "Neotropical meridional",
                  F = "Patagónica")
col_area <- c(A = "#3A78C4",   # azul
              B = "#E07B39",   # naranja
              C = "#A24BC2",   # morado
              D = "#C9A32B",   # dorado
              E = "#2E8B57",   # verde
              F = "#CF4368")   # rosa-rojo
col_genero <- c(Odontia = "#F39C34", Thelephora = "#7A4A26")

# Colores de rangos combinados (AB, ABE...) en sectores y ramas:
#   "distinto" = cada combinación con un color propio y distinto de los
#                demás (paleta_comb).
modo_color_rangos <- "distinto"
#  Colores de alto contraste (Kelly 1965 + extras), sin tonos cercanos a los
#  6 colores de área. Puedes cambiar el orden o agregar colores.
paleta_comb <- c("#00B8C4", "#8C564B", "#F3C300", "#1B2A6B", "#8DB600", "#E68FAC",
                 "#2B3D26", "#A1CAF1", "#882D17", "#C2B280", "#604E97", "#F99379",
                 "#848482", "#DCD300", "#654522", "#B3446C", "#7FE0C8", "#000000")
col_otros <- "#C8C8C8"
col_comb_gris <- "#8E8E8E"

# Puntos del mapa (lon, lat). 
#  - centros_manual: de dónde salen / a dónde llegan las flechas
#  - pos_etiquetas : dónde va la etiqueta de área (solo 1.er periodo)
centros_manual <- list(A = c(-97, 42),  B = c(-92, 16.5), C = c(-77, 21.5),
                       D = c(-75, -9),  E = c(-54, -8),   F = c(-69.5, -47))
pos_etiquetas  <- list(A = c(-120, 56), B = c(-112, 13),  C = c(-62, 27),
                       D = c(-92, -14), E = c(-42, -31),  F = c(-88, -46))

# Pares de áreas VECINAS. Las dispersiones entre áreas no vecinas
# (larga distancia) se dibujan PUNTEADAS.
adyacentes <- c("AB", "AC", "BC", "BE", "CE", "DE", "DF", "EF")
es_adyacente <- function(a, b) paste0(pmin(a, b), pmax(a, b)) %in% adyacentes

# ---------------------------------------------------------------------
# 3. PARÁMETROS GENERALES
# ---------------------------------------------------------------------
mostrar_titulos   <- TRUE   # FALSE = sin títulos
umbral_otros      <- 0.05   # sectores con pp < umbral se suman en "otros"
pp_min_dispersion <- 0.5    # solo se cuentan dispersiones con pp(inicio) x pp(final)

# ---------------------------------------------------------------------
# 4. EVENTOS GEOLÓGICOS Y CLIMÁTICOS (solo figuras del script 03)
#    ini = fin  -> línea punteada;  ini > fin -> franja sombreada
#    tipo: "geo" (café), "frío" (azul), "cálido" (rojo)
# ---------------------------------------------------------------------
eventos_geo <- data.frame(
  etq  = c("Chicxulub", "Antillas emergidas", "EOT", "MMCO", "Istmo de Panamá", "iNHG"),
  desc = c("Impacto del meteorito de Chicxulub",
           "Tierra emergida en las Antillas",
           "Transición Eoceno–Oligoceno (enfriamiento)",
           "Óptimo climático del Mioceno medio (calentamiento)",
           "Cierre del Istmo de Panamá",
           "Intensificación de la glaciación del hemisferio norte"),
  ini  = c(66, 37, 33.9, 17, 3.0, 2.58),
  fin  = c(66, 37, 33.9, 14, 2.8, 2.58),
  tipo = c("geo", "geo", "frío", "cálido", "geo", "frío"),
  explicar = c(TRUE, FALSE, TRUE, TRUE, FALSE, TRUE))
col_tipo_evento <- c(geo = "#7A5C2E", "frío" = "#2B6CB0", "cálido" = "#C0392B")

# =====================================================================
#  FUNCIONES
# =====================================================================

tit <- function(x) if (isTRUE(mostrar_titulos)) x else NULL

rango_letras <- function(bits) {
  vapply(strsplit(bits, ""), function(b) {
    l <- paste(areas[b == "1"], collapse = "")
    if (l == "") "Ø" else l
  }, character(1))
}

nombre_rango <- function(r) {
  ifelse(r %in% areas, paste(r, nombres_area[r]), r)
}

orden_rangos <- function(r) {
  r <- unique(r)
  otros <- "otros" %in% r
  r <- setdiff(r, "otros")
  r <- r[order(nchar(r), r)]
  if (otros) c(r, "otros") else r
}

colores_rangos <- function(rangos) {
  rangos <- orden_rangos(rangos)
  comb <- setdiff(rangos, c(areas, "otros", "Ø"))
  out <- c(col_area[intersect(rangos, areas)])
  if (length(comb)) {
    if (modo_color_rangos == "mezcla") {
      cc <- vapply(comb, function(r) {
        a <- strsplit(r, "")[[1]]
        m <- rowMeans(col2rgb(col_area[a]))
        rgb(m[1], m[2], m[3], maxColorValue = 255)
      }, character(1))
    } else if (modo_color_rangos == "gris") {
      cc <- setNames(rep(col_comb_gris, length(comb)), comb)
    } else {
      cc <- if (exists("col_comb")) col_comb[comb] else rep(NA_character_, length(comb))
      cc[is.na(cc)] <- col_otros
      names(cc) <- comb
    }
    out <- c(out, cc)
  }
  if ("Ø" %in% rangos) out <- c(out, "Ø" = "white")
  if ("otros" %in% rangos) out <- c(out, otros = col_otros)
  out[rangos]
}

# --- color fijo para cada combinación --------
#  Se ordenan por importancia (suma de probabilidades en todos los nodos)
asignar_colores_comb <- function(D) {
  l <- D$end[!D$end$rango %in% c(areas, "otros", "Ø") & D$end$pp >= umbral_otros, ]
  peso <- sort(tapply(l$pp, l$rango, sum), decreasing = TRUE)
  n <- min(length(peso), length(paleta_comb))
  if (length(peso) > n)
    message(length(peso) - n, " combinaciones raras se muestran como 'Otros rangos' (gris)")
  setNames(paleta_comb[seq_len(n)], names(peso)[seq_len(n)])
}
con_color_propio <- function(r) r %in% c(areas, "Ø") |
  (modo_color_rangos != "distinto") | (exists("col_comb") & r %in% names(col_comb))

# --- tabla larga de probabilidades (end_ o start_) ---------------------
tabla_larga <- function(d, pref, estado2rango) {
  cols <- grep(paste0("^", pref, "_state_[0-9]+$"), names(d), value = TRUE)
  out <- lapply(cols, function(cl) {
    data.frame(node   = d$node,
               estado = suppressWarnings(as.integer(as.character(d[[cl]]))),
               pp     = suppressWarnings(as.numeric(as.character(d[[paste0(cl, "_pp")]]))))
  })
  out <- do.call(rbind, out)
  out <- out[!is.na(out$estado) & !is.na(out$pp) & out$pp > 0, ]
  out$rango <- unname(estado2rango[as.character(out$estado)])
  if (any(is.na(out$rango)))
    stop("Hay estados en el ase.tre que no aparecen en state_labels: ",
         paste(unique(out$estado[is.na(out$rango)]), collapse = ", "))
  oc <- paste0(pref, "_state_other_pp")
  if (oc %in% names(d)) {
    o <- data.frame(node = d$node, estado = NA_integer_,
                    pp = suppressWarnings(as.numeric(as.character(d[[oc]]))),
                    rango = "otros")
    out <- rbind(out, o[!is.na(o$pp) & o$pp > 0, ])
  }
  out %>% group_by(node, rango) %>% summarise(pp = sum(pp), .groups = "drop")
}

agrupar_otros <- function(larga, umbral = umbral_otros) {
  larga %>%
    mutate(rango = ifelse(pp < umbral | rango == "otros", "otros", rango)) %>%
    group_by(node, rango) %>% summarise(pp = sum(pp), .groups = "drop")
}

tabla_map <- function(larga) {
  larga %>% filter(rango != "otros") %>%
    group_by(node) %>% arrange(desc(pp), .by_group = TRUE) %>%
    summarise(rango2 = if (n() > 1) rango[2] else NA_character_,
              pp2    = if (n() > 1) pp[2] else NA_real_,
              rango  = rango[1], pp = pp[1], .groups = "drop") %>%
    select(node, rango, pp, rango2, pp2)
}

prob_areas <- function(larga, n_nodos) {
  m <- matrix(0, n_nodos, length(areas), dimnames = list(NULL, areas))
  l <- larga[larga$rango != "otros" & larga$rango != "Ø", ]
  for (a in areas) {
    s <- l[grepl(a, l$rango, fixed = TRUE), ] %>% group_by(node) %>%
      summarise(p = sum(pp), .groups = "drop")
    m[s$node, a] <- s$p
  }
  m
}

# --- carga de todo -------------------------------------------------------
cargar_datos <- function() {
  message("Leyendo ", basename(archivo_ase), " ...")
  ase <- treeio::read.beast(archivo_ase)
  phy <- ase@phylo
  N   <- Ntip(phy); nn <- N + phy$Nnode

  lab <- read.csv(archivo_lab, colClasses = "character")
  names(lab) <- tolower(trimws(names(lab)))
  estado2rango <- setNames(rango_letras(trimws(lab$range)), trimws(lab$state))

  d <- as.data.frame(ase@data)
  d$node <- as.integer(as.character(d$node))

  end   <- tabla_larga(d, "end",   estado2rango)
  start <- tabla_larga(d, "start", estado2rango)

  prof <- node.depth.edgelength(phy)
  raiz <- max(prof)
  edad <- raiz - prof
  edad[edad < 0] <- 0

  n_puntas <- node.depth(phy, method = 1)

  # --- géneros (Odontia / Thelephora incl. Tomentella) ----------------
  tips <- phy$tip.label
  gen  <- sub("_.*", "", tips)
  od   <- tips[gen == "Odontia"]
  grupo <- ifelse(gen == "Odontia", "Odontia", "Thelephora")
  if (length(od) >= 2) {
    m_od <- getMRCA(phy, od)
    clado_od <- extract.clade(phy, m_od)$tip.label
    if (length(clado_od) < N / 2) {
      grupo <- ifelse(tips %in% clado_od, "Odontia", "Thelephora")
    } else warning("Odontia no forma un clado pequeño: se asigna grupo solo por nombre.")
  }
  message(sprintf("Puntas: %d | Odontia: %d | Thelephora (+Tomentella): %d",
                  N, sum(grupo == "Odontia"), sum(grupo == "Thelephora")))
  grupos <- data.frame(node = seq_len(N), label = tips, grupo = grupo)

  # --- orientación: Odontia abajo, linajes viejos primero -------------
  right <- FALSE
  for (r in c(FALSE, TRUE)) {
    pd <- ggtree(phy, ladderize = TRUE, right = r)$data
    yo <- pd$y[pd$isTip & pd$label %in% grupos$label[grupos$grupo == "Odontia"]]
    if (length(yo) == 0 || mean(yo) < max(pd$y) / 2) { right <- r; break }
  }

  list(ase = ase, phy = phy, N = N, nn = nn, raiz = raiz, edad = edad,
       n_puntas = n_puntas, end = end, start = start,
       map_end = tabla_map(end), map_start = tabla_map(start),
       pa_end = prob_areas(end, nn), pa_start = prob_areas(start, nn),
       grupos = grupos, right = right)
}

# --- presencia de cada área en las puntas (matriz N x 6, lógica) ---------
presencia_puntas <- function(D) {
  r <- D$map_end$rango[match(seq_len(D$N), D$map_end$node)]
  r[is.na(r)] <- ""
  m <- vapply(areas, function(a) grepl(a, r, fixed = TRUE), logical(D$N))
  matrix(m, nrow = D$N, dimnames = list(NULL, areas))
}

# --- todos los nodos de un clado (incluye el nodo) -----------------------
nodos_clado <- function(phy, n) {
  out <- n; fr <- n
  while (length(fr)) {
    fr <- phy$edge[phy$edge[, 1] %in% fr, 2]
    out <- c(out, fr)
  }
  out
}

# --- pasteles como polígonos -----------
pie_poligonos <- function(df, rx, ry, n = 48) {
  df <- df[df$pp > 0, ]
  if (!nrow(df)) return(NULL)
  df$id <- as.character(df$id)
  partes <- split(df, df$id)
  out <- lapply(partes, function(s) {
    s <- s[order(-s$pp), ]
    p <- s$pp / sum(s$pp)
    a1 <- cumsum(c(0, head(p, -1))); a2 <- cumsum(p)
    do.call(rbind, lapply(seq_len(nrow(s)), function(i) {
      th  <- seq(a1[i], a2[i], length.out = max(3, ceiling(n * p[i]) + 1)) * 2 * pi
      ang <- pi / 2 - th
      if (p[i] > 0.999) {
        data.frame(grupo = paste(s$id[1], i), rango = s$rango[i],
                   x = s$x[1] + rx * cos(ang), y = s$y[1] + ry * sin(ang))
      } else {
        data.frame(grupo = paste(s$id[1], i), rango = s$rango[i],
                   x = c(s$x[1], s$x[1] + rx * cos(ang)),
                   y = c(s$y[1], s$y[1] + ry * sin(ang)))
      }
    }))
  })
  do.call(rbind, out)
}

# --- escala geológica ------------------------------------------------------
epocas <- data.frame(
  nombre = c("Cretácico tardío", "Paleoceno", "Eoceno", "Oligoceno",
             "Mioceno", "Plioceno", "Pleistoceno"),
  abrev  = c("Ks", "Pa", "Eo", "Ol", "Mi", "Pl", "Ps"),
  inicio = c(100.5, 66, 56, 33.9, 23.03, 5.333, 2.58),
  fin    = c(66, 56, 33.9, 23.03, 5.333, 2.58, 0),
  color  = c("#A6D84A", "#FDA75F", "#FDB46C", "#FEC07A", "#FFE619", "#FFFF99", "#FFF2AE"))

periodos <- data.frame(
  nombre = c("Cretácico", "Paleógeno", "Neógeno", "Cuaternario"),
  abrev  = c("K", "Pg", "N", "Q"),
  inicio = c(145, 66, 23.03, 2.58),
  fin    = c(66, 23.03, 2.58, 0),
  color  = c("#7FC64E", "#FD9A52", "#FFE619", "#F9F97F"))

# época a la que pertenece una edad (Ma)
epoca_de <- function(t) vapply(t, function(x) {
  i <- which(epocas$inicio > x & epocas$fin <= x)
  if (!length(i)) i <- if (x >= max(epocas$inicio)) 1 else nrow(epocas)
  epocas$nombre[i[1]]
}, "")

# nombre de un intervalo: "Mioceno" o "Mioceno–Pleistoceno"
nombre_intervalo <- function(ini, fin) {
  a <- epoca_de(ini - 1e-6); b <- epoca_de(fin + 1e-6)
  if (a == b) a else paste0(a, "–", b)
}

bandas_fondo <- function(ymin, ymax, raiz) {
  e <- epocas[epocas$fin < raiz, ]
  e$inicio <- pmin(e$inicio, raiz * 1.02)
  e$f <- rep(c("grey93", "white"), length.out = nrow(e))
  geom_rect(data = e, aes(xmin = -inicio, xmax = -fin, ymin = ymin, ymax = ymax),
            fill = e$f, inherit.aes = FALSE)
}

#  Tira geológica: fila superior = épocas, fila inferior = periodos
barra_tiempo <- function(xlim, paso = 10, tam = 2.6, con_epocas = TRUE) {
  prep <- function(e, y0, y1) {
    e <- e[e$fin < -xlim[1], ]
    e$inicio <- pmin(e$inicio, -xlim[1])
    e$ancho <- e$inicio - e$fin
    e$txt <- ifelse(e$ancho > diff(xlim) * 0.09, e$nombre, e$abrev)
    e$txt[e$ancho < diff(xlim) * 0.022] <- ""
    e$y0 <- y0; e$y1 <- y1
    e
  }
  g <- ggplot()
  if (con_epocas) {
    ee <- rbind(prep(epocas, 1, 2), prep(periodos, 0, 1))
    g <- g + geom_rect(data = ee, aes(xmin = -inicio, xmax = -fin, ymin = y0, ymax = y1),
                       fill = ee$color, color = "grey30", linewidth = 0.2) +
      geom_text(data = ee, aes(x = -(inicio + fin) / 2, y = (y0 + y1) / 2, label = txt),
                size = tam)
  } else {
    g <- g + annotate("segment", x = xlim[1], xend = 0, y = 2, yend = 2, linewidth = 0.4)
  }
  g + scale_x_continuous(breaks = -seq(0, 200, paso), labels = seq(0, 200, paso),
                         name = "Edad (Ma)") +
    coord_cartesian(xlim = xlim, ylim = c(0, 2), expand = FALSE, clip = "off") +
    theme_void() +
    theme(axis.text.x = element_text(size = 8, margin = margin(t = 2)),
          axis.ticks.x = element_line(linewidth = 0.3),
          axis.ticks.length.x = unit(2, "pt"),
          axis.title.x = element_text(size = 9, margin = margin(t = 3)))
}

# --- eventos geológicos / climáticos -----------------------------------------
#  Eventos que caen dentro (o a 'margen' Ma) de un intervalo
eventos_en <- function(ini, fin, margen = 0.5, e = eventos_geo) {
  e[e$ini >= fin - margen & e$fin <= ini + margen, , drop = FALSE]
}

#  Capas para el árbol: franja (eventos con duración) + líneas punteadas
lineas_eventos <- function(e = eventos_geo) {
  if (is.null(e) || !nrow(e)) return(list())
  capas <- list()
  b <- e[e$ini > e$fin, , drop = FALSE]
  if (nrow(b))
    capas <- c(capas, list(annotate("rect", xmin = -b$ini, xmax = -b$fin, ymin = -Inf,
                                    ymax = Inf, fill = col_tipo_evento[b$tipo], alpha = 0.16)))
  x  <- c(e$ini, b$fin)
  cl <- col_tipo_evento[c(e$tipo, b$tipo)]
  c(capas, list(geom_vline(xintercept = -x, color = cl, linetype = "22", linewidth = 0.45)))
}

#  Etiquetas de los eventos sobre el árbol. 
barra_eventos <- function(xlim, e = eventos_geo, tam = 2.5, ancho_in = 6) {
  e <- e[e$fin < -xlim[1] & e$ini > -xlim[2], , drop = FALSE]
  base <- ggplot() + coord_cartesian(xlim = xlim, ylim = c(0, 3), expand = FALSE,
                                     clip = "off") + theme_void()
  if (!nrow(e)) return(base)
  e$x <- -(e$ini + e$fin) / 2
  e <- e[order(e$x), ]
  w <- nchar(e$etq) * tam * 0.021 / ancho_in * diff(xlim)
  pad <- diff(xlim) * 0.006
  e$hj <- 0.5; e$niv <- 0
  puestos <- data.frame(izq = numeric(), der = numeric(), niv = numeric(), x = numeric())
  opciones <- expand.grid(hj = c(0.5, 1, 0), niv = 0:2)
  for (i in seq_len(nrow(e))) {
    elegido <- NULL
    for (o in seq_len(nrow(opciones))) {
      hj <- opciones$hj[o]; nv <- opciones$niv[o]
      iz <- e$x[i] - w[i] * hj - pad; de <- iz + w[i] + 2 * pad
      if (iz < xlim[1] - diff(xlim) * 0.01 || de > xlim[2] + diff(xlim) * 0.005) next  # se sale
      lineas <- puestos$x[puestos$niv >= nv]                              # líneas que llegan a este nivel
      if (any(lineas > iz & lineas < de)) next
      mismo <- puestos[puestos$niv == nv, ]
      if (nrow(mismo) && any(mismo$izq < de & mismo$der > iz)) next       # se encima
      abajo <- puestos[puestos$niv < nv, ]
      if (nrow(abajo) && any(abajo$izq < e$x[i] & abajo$der > e$x[i])) next  # su línea cruza otra etiqueta
      elegido <- c(hj, nv); break
    }
    if (is.null(elegido)) elegido <- c(0.5, min(2, nrow(puestos)))
    e$hj[i] <- elegido[1]; e$niv[i] <- elegido[2]
    iz <- e$x[i] - w[i] * e$hj[i] - pad
    puestos <- rbind(puestos, data.frame(izq = iz, der = iz + w[i] + 2 * pad, niv = e$niv[i],
                                         x = e$x[i]))
  }
  e$yt <- 0.25 + e$niv * 0.95
  e$col <- col_tipo_evento[e$tipo]
  base +
    geom_segment(data = e, aes(x = x, xend = x, y = 0, yend = yt - 0.05),
                 color = e$col, linewidth = 0.35) +
    geom_text(data = e, aes(x = x + (0.5 - hj) * pad * 2, y = yt, label = etq, hjust = hj),
              vjust = 0, size = tam, color = e$col, fontface = "bold")
}

#  Texto corto que explica las líneas del árbol (solo los eventos mostrados)
texto_lineas <- function(e, epocas_lineas = TRUE) {
  partes <- c(if (epocas_lineas) "Líneas grises: límites entre épocas",
              if (nrow(e)) paste0(e$etq, ifelse(e$ini > e$fin,
                                                sprintf(" (%s–%s Ma)", e$ini, e$fin),
                                                sprintf(" (%s Ma)", e$ini)),
                                  ifelse(e$explicar, paste0(": ", tolower(substr(e$desc, 1, 1)), substring(e$desc, 2)), "")))
  paste0(paste(partes, collapse = ". "), ".")
}

# --- leyenda de rangos (cuadros + texto) --------------------------------------
#  El eje x está en milímetros
leyenda_rangos <- function(rangos, ncol = 1, titulo = "Rango de áreas", tam = 3,
                           ancho_in = NULL) {
  rangos <- orden_rangos(ifelse(con_color_propio(rangos), rangos, "otros"))
  if (modo_color_rangos == "gris") {           # una sola entrada para combinaciones
    comb <- setdiff(rangos, c(areas, "otros", "Ø"))
    if (length(comb)) rangos <- c(intersect(rangos, areas), comb[1],
                                  intersect(rangos, c("Ø", "otros")))
  }
  cols <- colores_rangos(rangos)
  n <- length(rangos); nr <- ceiling(n / ncol)
  df <- data.frame(r = rangos, i = seq_len(n) - 1)
  df$col <- df$i %/% nr; df$fila <- df$i %% nr
  df$txt <- nombre_rango(df$r)
  df$txt[df$r == "otros"] <- "Otros rangos"
  if (modo_color_rangos == "gris")
    df$txt[!df$r %in% c(areas, "otros", "Ø")] <- "2 o más áreas"
  cuadro <- tam * 1.2; sep <- tam * 0.6; car <- tam * 0.47; hueco_col <- tam * 1.6
  anchos <- cuadro + sep + tapply(nchar(df$txt), df$col, max) * car + hueco_col
  if (length(anchos) > 2) anchos[-1] <- max(anchos[-1])
  x0 <- c(0, cumsum(anchos))[seq_along(anchos)]
  df$x <- x0[df$col + 1]
  total <- sum(anchos)
  xmax <- if (is.null(ancho_in)) total else max(total, ancho_in * 25.4)
  ggplot(df) +
    geom_point(aes(x = x + cuadro / 2, y = -fila, fill = r), shape = 22,
               size = tam * 1.25, stroke = 0.25, color = "grey30") +
    geom_text(aes(x = x + cuadro + sep, y = -fila, label = txt), hjust = 0, size = tam) +
    annotate("text", x = 0, y = 1.1, label = titulo, hjust = 0, fontface = "bold",
             size = tam * 1.12) +
    scale_fill_manual(values = cols, guide = "none") +
    coord_cartesian(xlim = c(0, xmax), ylim = c(-nr + 0.4, 1.7), expand = FALSE,
                    clip = "off") +
    theme_void()
}

# --- ancho real (pulgadas) de las leyendas -------------------
ancho_leyenda_rangos <- function(rangos, ncol = 1, tam = 3) {
  r <- orden_rangos(ifelse(con_color_propio(rangos), rangos, "otros"))
  txt <- ifelse(r == "otros", "Otros rangos", nombre_rango(r))
  nr <- ceiling(length(r) / ncol); col <- (seq_along(r) - 1) %/% nr
  a <- tam * 1.2 + tam * 0.6 + tapply(nchar(txt), col, max) * tam * 0.47 + tam * 1.6
  if (length(a) > 2) a[-1] <- max(a[-1])
  sum(a) / 25.4
}
ancho_leyenda_genero <- function(tam = 2.7)
  (tam * 1.2 + tam * 0.6 + nchar("Thelephora (incl. Tomentella)") * tam * 0.47 + tam) / 25.4

# --- leyenda del género (mismo tamaño de cuadros y letra que las de rangos) --
leyenda_genero <- function(tam = 2.7, titulo = "Género", ancho_in = NULL) {
  df <- data.frame(g = names(col_genero), fila = c(0, 1),
                   txt = c("Odontia", "Thelephora (incl. Tomentella)"))
  cuadro <- tam * 1.2; sep <- tam * 0.6
  xmax <- max(cuadro + sep + max(nchar(df$txt)) * tam * 0.47 + tam,
              if (is.null(ancho_in)) 0 else ancho_in * 25.4)
  ggplot(df) +
    geom_point(aes(x = cuadro / 2, y = -fila, fill = g), shape = 22, size = tam * 1.25,
               stroke = 0.25, color = "grey30") +
    geom_text(aes(x = cuadro + sep, y = -fila, label = txt), hjust = 0, size = tam,
              fontface = "italic") +
    annotate("text", x = 0, y = 1.1, label = titulo, hjust = 0, fontface = "bold",
             size = tam * 1.12) +
    scale_fill_manual(values = col_genero, guide = "none") +
    coord_cartesian(xlim = c(0, xmax), ylim = c(-1.6, 1.7), expand = FALSE, clip = "off") +
    theme_void()
}

#  Mapa pequeño con los colores de las 6 áreas (para las leyendas)
#  lim = c(lon_min, lon_max, lat_min, lat_max) recorta el mapa (NULL = todo)
mapa_mini <- function(mp, tam = 2.6, lat_max = 75, lim = NULL) {
  m <- mp$m; bb <- mp$bbox
  ce <- data.frame(area = names(centros_manual),
                   x = vapply(centros_manual, `[`, 0, 1), y = vapply(centros_manual, `[`, 0, 2))
  g <- ggplot()
  if (!is.null(mp$fondo))
    g <- g + geom_sf(data = mp$fondo, fill = "grey93", color = NA)
  g + geom_sf(data = m, aes(fill = area), color = "white", linewidth = 0.1) +
    scale_fill_manual(values = col_area, guide = "none") +
    geom_text(data = ce, aes(x, y, label = area), fontface = "bold", size = tam,
              color = "grey10") +
    coord_sf(xlim = if (is.null(lim)) c(bb["xmin"], bb["xmax"]) else lim[1:2],
             ylim = if (is.null(lim)) c(bb["ymin"], min(bb["ymax"], lat_max)) else lim[3:4],
             expand = FALSE) +
    theme_void()
}

#  Sombras de color + líneas punteadas por época
sombras_epocas <- function(raiz, ymin, ymax, alfa = 0.25) {
  e <- epocas[epocas$fin < raiz, ]
  e$inicio <- pmin(e$inicio, raiz * 1.015)
  lim <- e$fin[e$fin > 0]
  list(annotate("rect", xmin = -e$inicio, xmax = -e$fin, ymin = ymin, ymax = ymax,
                fill = e$color, alpha = alfa),
       annotate("segment", x = -lim, xend = -lim, y = ymin, yend = ymax,
                linetype = "22", color = "grey45", linewidth = 0.3))
}

#  Solo las líneas punteadas en los límites de las épocas (árboles del script 03)
lineas_epocas <- function(raiz) {
  lim <- epocas$fin[epocas$fin > 0 & epocas$fin < raiz]
  annotate("segment", x = -lim, xend = -lim, y = -Inf, yend = Inf,
           linetype = "22", color = "grey60", linewidth = 0.3)
}

#  Nombres de las épocas
#  ancho_x = rango del eje x del panel; ancho_in = ancho del panel en pulgadas
etiquetas_epocas <- function(raiz, y, tam, ancho_x, ancho_in) {
  e <- epocas[epocas$fin < raiz, ]
  e$inicio <- pmin(e$inicio, raiz)
  u <- tam * 0.021 / ancho_in * ancho_x            # ancho de un carácter en unidades del eje
  w <- e$inicio - e$fin
  data.frame(x = -(e$inicio + e$fin) / 2, y = y,
             txt = ifelse(w > nchar(e$nombre) * u * 1.15, e$nombre,
                          ifelse(w > 2.6 * u, e$abrev, "")))
}

# --- mapa ------------------------------------------------------------------
#  Antillas
caja_norte_cuba <- c(-80.6, -70.5, 20.6, 27.8)   # lon mín, lon máx, lat mín, lat máx
zona_norte_cuba <- function(m) {
  mc <- m[m$area == "C", ]
  if (!nrow(mc)) return(NULL)
  p <- suppressWarnings(st_cast(st_cast(st_make_valid(mc), "MULTIPOLYGON"), "POLYGON"))
  cuba <- p[which.max(as.numeric(st_area(st_set_crs(st_geometry(p), NA)))), ]
  b <- caja_norte_cuba
  caja <- st_as_sfc(st_bbox(c(xmin = b[1], xmax = b[2], ymin = b[3], ymax = b[4]),
                            crs = st_crs(m)))
  suppressWarnings(st_difference(caja, st_buffer(st_geometry(cuba), 0.08)))
}
quitar_norte_cuba <- function(m) {
  z <- zona_norte_cuba(m)
  if (is.null(z)) return(m)
  ok <- m$area != "C"
  mc <- suppressWarnings(st_cast(st_cast(st_make_valid(m[!ok, ]), "MULTIPOLYGON"), "POLYGON"))
  pc <- suppressWarnings(st_point_on_surface(mc))
  fuera <- lengths(suppressMessages(st_intersects(pc, z))) > 0
  g <- st_union(st_geometry(mc[!fuera, ]))
  nueva <- m[which(!ok)[1], "area"]
  st_geometry(nueva) <- g
  rbind(m[ok, "area"], nueva)
}

leer_mapa <- function() {
  m <- st_read(archivo_gpkg, quiet = TRUE)
  m <- st_make_valid(m)
  m <- m[m$area %in% areas, ]
  m <- quitar_norte_cuba(m[, "area"])
  cen <- suppressWarnings(st_coordinates(st_point_on_surface(m)))
  centros <- data.frame(area = m$area, x = cen[, 1], y = cen[, 2])
  if (exists("centros_manual") && !is.null(centros_manual)) {
    for (a in names(centros_manual))
      centros[centros$area == a, c("x", "y")] <- centros_manual[[a]]
  }
  fondo <- NULL
  if (requireNamespace("rnaturalearth", quietly = TRUE)) {
    fondo <- tryCatch({
      w <- rnaturalearth::ne_countries(scale = 110, returnclass = "sf")
      st_make_valid(st_transform(w, st_crs(m)))
    }, error = function(e) NULL)
  }
  list(m = m, centros = centros, bbox = st_bbox(m), fondo = fondo)
}

# --- mapas paleogeográficos (Fig. 3) --------------------------------------
#  Tierra/mar: PaleoDEMs de PALEOMAP (Scotese y Wright, 2018), 1°, cada 5 Ma.
#  Posición de las áreas: polígonos del gpkg rotados con el modelo PALEOMAP
#  vía GPlates Web Service (paquete rgplates). Solo se colorea la parte de
#  cada área que estaba emergida (así se ve, p. ej., el Istmo abierto).
#  La primera vez descarga ~9 MB y consulta el servicio en línea; después
#  todo queda guardado en 'dir_paleo' y ya no necesita internet.
#  Requiere: install.packages(c("terra", "rgplates", "httr2"))
url_paleodem <- paste0("https://www.earthbyte.org/webdav/ftp/Data_Collections/",
                       "Scotese_Wright_2018_PaleoDEM/",
                       "Scotese_Wright_2018_Maps_1-88_1degX1deg_PaleoDEMS_nc.zip")
modelo_paleo <- "PALEOMAP"
url_paleodem_fino <- paste0("https://www.earthbyte.org/webdav/ftp/Data_Collections/",
                            "Scotese_Wright_2018_PaleoDEM/paleoDEM_0.2Deg_grids.zip")
usar_dem_fino   <- TRUE  # costas con los PaleoDEM de 0.2° (~22 km; descarga única de ~267 MB).
                         # FALSE = solo los de 1° (más borrosos; el Istmo no se alcanza a ver)
sigma_clase     <- 0.7   # suavizado de los límites ENTRE áreas (grados)
exagera_relieve <- 15    # sombreado del relieve
lat_max_paleo   <- 88    # límite norte de los mapas de época (88 = sin recortar)
col_tierra      <- "#E6DCC3" 
col_altitud     <- c("#B9CFA0", "#D9D3A1", "#CDB487", "#A98B6A", "#EFEAE2") # bajo -> alto
alfa_area_mapa  <- 1.00    # intensidad del color de área sobre el relieve (1 = color vivo)
colorear_mar    <- FALSE # TRUE = océano con tonos por profundidad
col_mar         <- c("#8FB2CE", "#A6C3DA", "#BCD3E5", "#D3E4EF", "#E8F2F7") # profundo -> somero
alfa_area_mar   <- 0.35  # tinte de las partes SUMERGIDAS de un área ya colonizada (Antillas / Istmo)
proyeccion_mapa <- "plana"       # mapas de época: "plana", "ortografica" o "mollweide"
contorno_areas  <- TRUE  # contorno punteado de las partes sumergidas de cada área
prof_mar_area   <- -1500 # profundidad máxima (m) del mar que se asigna a un área
areas_sumergidas <- character(0) # áreas cuyas partes sumergidas se marcan
areas_huella    <- c("C") # áreas dibujadas con su forma actual llevada a su posición en esa
                          # época 
ancho_lon_paleo <- 135   # ancho MÍNIMO (grados de longitud) de los mapas de época; el marco
                         # se agranda si hace falta para que ningún continente salga cortado
margen_paleo    <- 7     # margen (grados) alrededor de la tierra en los mapas de época
lon_oeste_paleo <- -200  # el PaleoDEM se extiende al oeste de -180° (Alaska/Beringia antiguas)
lat_min_paleo   <- -62   # límite sur de los mapas de época
sigma_relleno   <- 2.5   # suavizado (grados) para rellenar huecos dentro de un área
dist_america    <- 2     # distancia (grados) para asignar una celda de tierra a América
estilo_mapa     <- "plano" # "plano" = colores vivos con relieve suave;
                           # "relieve" = sombreado 
                           # En ambos, la tierra sin linajes lleva colores de orografía (col_altitud)
istmo_caja      <- c(-86, -77, 6.5, 11.5) # Istmo de Panamá hoy (lon mín, lon máx, lat mín, lat máx)
istmo_hasta     <- 2.8   # antes de esta edad (Ma) se dibuja la posición del Istmo (punteado)
istmo_pasos     <- list(c(-85.0, -84.3), c(-80.3, -79.3), c(-78.2, -77)) # pasos marinos
                         # (lon actual) que se quitan del Istmo antes del cierre: San Carlos
                         # (Nicaragua–Costa Rica), Canal de Panamá y Darién–Atrato
options(dem_fino_fallo = NULL)  # reinicia el aviso de una sesión anterior
suavizado_costa <- 8     # para la costa de 1°
sigma_costa     <- 0.5   # suavizado de la costa de 1°
if (!exists("dir_paleo")) dir_paleo <- file.path(dirname(archivo_gpkg), "paleogeografia")

paleodem_archivos <- function(fino = FALSE) {
  dd <- if (fino) file.path(dir_paleo, "fino_0.2") else dir_paleo
  dir.create(dd, showWarnings = FALSE, recursive = TRUE)
  listar <- function() {
    f <- list.files(dd, "\\.(nc|tif|tiff|grd)$", recursive = TRUE, full.names = TRUE,
                    ignore.case = TRUE)
    if (!fino) f <- f[!grepl("fino_0.2", f, fixed = TRUE)]
    f
  }
  ncs <- listar()
  if (!length(ncs)) {
    zipf <- file.path(dd, if (fino) "paleodem_02deg.zip" else "paleodem_nc.zip")
    if (!file.exists(zipf)) {
      message(if (fino) "Descargando PaleoDEMs de 0.2° (~267 MB, solo la primera vez)..." else
        "Descargando PaleoDEMs de PALEOMAP (~9 MB, solo la primera vez)...")
      op <- options(timeout = 3600); on.exit(options(op))
      utils::download.file(if (fino) url_paleodem_fino else url_paleodem, zipf, mode = "wb")
    }
    utils::unzip(zipf, exdir = dd)
    ncs <- listar()
  }
  edad <- suppressWarnings(as.numeric(sub(".*[_-]([0-9]+(\\.[0-9]+)?) ?Ma.*$", "\\1",
                                          basename(ncs))))
  if (all(is.na(edad)))
    stop("no reconozco las edades en los nombres de los PaleoDEM (", basename(ncs[1]), ")")
  data.frame(archivo = ncs[!is.na(edad)], edad = edad[!is.na(edad)])
}

leer_dem <- function(f) {
  dem <- terra::rast(f)
  if (terra::nlyr(dem) > 1) dem <- dem[[1]]
  if (terra::ext(dem)[2] > 181) dem <- terra::rotate(dem)
  terra::crs(dem) <- "EPSG:4326"
  if (lon_oeste_paleo < -180) {        # copia de 160–180°E desplazada a -200…-180°
    e <- as.vector(terra::ext(dem))
    w <- terra::crop(dem, terra::ext(lon_oeste_paleo + 360, 180, e[[3]], e[[4]]))
    dem <- terra::merge(terra::shift(w, dx = -360), dem)
  }
  dem
}

#  Rota coordenadas (matriz lon, lat) a una edad, en grupos pequeños para el
#  servicio en línea. Los puntos que no caen en ninguna placa se quedan igual.
rotar_puntos <- function(xy, edad, modelo = modelo_paleo, n = 250, inverso = FALSE,
                         rellenar = !inverso) {
  xy0 <- xy
  xy[, 1] <- ((xy[, 1] + 180) %% 360) - 180
  grupos <- split(seq_len(nrow(xy)), ceiling(seq_len(nrow(xy)) / n))
  out <- do.call(rbind, lapply(seq_along(grupos), function(g) {
    i <- grupos[[g]]
    if (length(grupos) > 1) message(sprintf("  rotando puntos: grupo %d de %d", g, length(grupos)))
    r <- if (inverso) rgplates::reconstruct(xy[i, , drop = FALSE], from = edad, model = modelo) else
      rgplates::reconstruct(xy[i, , drop = FALSE], age = edad, model = modelo)
    r <- matrix(as.numeric(as.matrix(r)[, 1:2]), ncol = 2)
    if (nrow(r) != length(i)) {       # el servicio devolvió otro número de puntos
      message("  aviso: el servicio devolvió ", nrow(r), " de ", length(i), " puntos")
      r <- matrix(NA_real_, length(i), 2)
    }
    r
  }))
  if (rellenar) out[is.na(out)] <- xy0[is.na(out)]
  out
}

#  Islas (polígonos) actuales de un área llevadas a su posición en una edad:
#  cada isla se mueve como un bloque rígido según la rotación de su centro.
huella_areas <- function(m, edad, modelo = modelo_paleo) {
  if (edad == 0) return(NULL)             # en el presente las islas ya están en el mapa
  mh <- m[m$area %in% areas_huella, "area"]
  if (!nrow(mh)) return(NULL)
  mover_rigido(mh, edad, modelo)
}

#  Istmo de Panamá llevado a su posición
#  antes del cierre: se dibuja punteado y semitransparente (arco de islas).
huella_istmo <- function(m, edad, modelo = modelo_paleo) {
  if (edad <= istmo_hasta) return(NULL)
  bx <- st_bbox(c(xmin = istmo_caja[1], xmax = istmo_caja[2], ymin = istmo_caja[3],
                  ymax = istmo_caja[4]), crs = st_crs(4326))
  mi <- suppressWarnings(st_crop(st_make_valid(m[, "area"]), bx))
  for (ps in istmo_pasos) {               # abre los pasos marinos
    corte <- st_as_sfc(st_bbox(c(xmin = ps[1], xmax = ps[2], ymin = istmo_caja[3] - 1,
                                 ymax = istmo_caja[4] + 1), crs = st_crs(4326)))
    mi <- suppressWarnings(st_difference(mi, corte))
  }
  mi <- mi[!st_is_empty(mi), ]
  if (!nrow(mi)) return(NULL)
  mover_rigido(mi, edad, modelo)
}

mover_rigido <- function(mh, edad, modelo = modelo_paleo) {
  mh <- mh[st_geometry_type(mh) %in% c("POLYGON", "MULTIPOLYGON"), ]
  if (!nrow(mh)) return(NULL)
  ph <- suppressWarnings(st_cast(st_cast(st_make_valid(mh), "MULTIPOLYGON"), "POLYGON"))
  ph <- suppressWarnings(st_simplify(ph, dTolerance = 0.02, preserveTopology = TRUE))
  ph <- ph[!st_is_empty(ph), ]
  if (edad == 0) return(ph)
  cen <- suppressWarnings(st_coordinates(st_point_on_surface(ph)))[, 1:2, drop = FALSE]
  pc <- rotar_puntos(cen, edad, modelo, rellenar = FALSE)
  pc[!is.na(pc[, 1]) & pc[, 1] > 60, 1] <- pc[!is.na(pc[, 1]) & pc[, 1] > 60, 1] - 360
  d <- pc - cen
  ok <- stats::complete.cases(d)
  if (!any(ok)) return(NULL)
  g <- st_geometry(ph)[ok]
  g2 <- st_sfc(lapply(seq_along(g), function(i) g[[i]] + d[which(ok)[i], ]), crs = 4326)
  st_sf(area = ph$area[ok], x0 = cen[ok, 1], y0 = cen[ok, 2], dx = d[ok, 1], dy = d[ok, 2],
        geometry = g2)
}

#  Devuelve un objeto como leer_mapa() pero para la edad (Ma) más cercana
#  disponible. Cada celda de tierra del PaleoDEM se "regresa" al presente
#  (rotación inversa) para saber a qué área pertenece; así cada área se
#  colorea exactamente sobre la tierra de esa época. 
mapa_paleo <- function(mp, edad_obj, modelo = modelo_paleo) {
  for (pk in c("terra", "rgplates"))
    if (!requireNamespace(pk, quietly = TRUE)) stop("falta el paquete '", pk, "'")
  tab <- paleodem_archivos()
  edad <- tab$edad[which.min(abs(tab$edad - edad_obj))]
  cache <- file.path(dir_paleo, sprintf("mapa_v21_%s_%sMa_%s.rds", modelo, edad,
                                        if (usar_dem_fino) "fino" else "1g"))
  if (file.exists(cache)) return(readRDS(cache))
  message(sprintf("Paleogeografía a %s Ma (%s)...", edad, modelo))

  m <- mp$m
  if (!is.na(st_crs(m)) && !isTRUE(st_is_longlat(m))) m <- st_transform(m, 4326)
  m <- st_make_valid(m[, "area"]); st_crs(m) <- 4326

  # 1) PaleoDEM y celdas de tierra
  dem <- terra::crop(leer_dem(tab$archivo[tab$edad == edad][1]), terra::ext(lon_oeste_paleo, 20, -78, 88))
  xyz <- terra::as.data.frame(dem, xy = TRUE, na.rm = TRUE)
  tierra_xy <- as.matrix(xyz[xyz[[3]] > 0, 1:2])

  # 2) cada celda de tierra -> posición actual -> área (0 = tierra sin área)
  hoy <- if (edad > 0) rotar_puntos(tierra_xy, edad, modelo, inverso = TRUE) else tierra_xy
  ok <- stats::complete.cases(hoy)
  clase <- rep(0L, nrow(tierra_xy))
  if (any(ok)) {
    pts <- st_as_sf(data.frame(x = hoy[ok, 1], y = hoy[ok, 2]), coords = c("x", "y"), crs = 4326)
    hit <- suppressMessages(st_intersects(pts, m))
    clase[ok] <- vapply(hit, function(h) if (length(h)) match(m$area[h[1]], areas) else 0L, 0L)
  }
  if (!any(clase > 0)) stop("ninguna celda de tierra cayó en las áreas al regresarla al presente")
  #  ¿la celda está HOY en América? (para no dibujar África, Europa...)
  #  América = la celda HOY cae dentro (o a menos de 'dist_america' grados) de las
  #  áreas del gpkg, o en Groenlandia. Así se quitan África, Europa, Siberia,
  #  Antártida, etc., sin importar su longitud.
  groen <- hoy[, 1] >= -75 & hoy[, 1] <= -10 & hoy[, 2] >= 59.5 &
    !(hoy[, 1] > -25 & hoy[, 2] < 67)            # Groenlandia sí, Islandia no
  groen[is.na(groen)] <- FALSE
  america <- clase > 0 | groen
  cand <- which(ok & !america)
  if (length(cand)) {
    u <- suppressWarnings(st_simplify(st_union(m), dTolerance = 0.05))
    pc <- st_as_sf(data.frame(x = hoy[cand, 1], y = hoy[cand, 2]), coords = c("x", "y"),
                   crs = 4326)
    cerca <- lengths(suppressMessages(st_is_within_distance(   # distancia en grados
      st_set_crs(pc, NA), st_set_crs(st_sf(geometry = u), NA), dist = dist_america))) > 0
    america[cand[cerca]] <- TRUE
  }
  sib <- ok & (hoy[, 1] > 150 | hoy[, 1] < -169) & hoy[, 2] > 60   # Chukotka/Siberia
  sib[is.na(sib)] <- FALSE
  america[sib] <- FALSE
  #  Tierra americana que hoy queda fuera de los polígonos (p. ej. el este de
  #  Groenlandia o islas del Ártico): toma el área de la celda con área más cercana,
  #  en vez de verse sin color de área
  #  islas al norte de Cuba: no se dibujan
  z_nc <- zona_norte_cuba(m)
  if (!is.null(z_nc) && any(ok)) {
    pz <- st_as_sf(data.frame(x = hoy[ok, 1], y = hoy[ok, 2]), coords = c("x", "y"), crs = 4326)
    en_z <- lengths(suppressMessages(st_intersects(pz, st_set_crs(z_nc, 4326)))) > 0
    america[which(ok)[en_z]] <- FALSE; clase[which(ok)[en_z]] <- 0L
  }
  sin_a <- which((america | !ok) & clase == 0); con_a <- which(clase > 0)
  inventada <- rep(FALSE, length(clase)); inventada[sin_a] <- TRUE   # fuera de tus áreas
  if (length(sin_a) && length(con_a)) {
    p0 <- st_as_sf(data.frame(x = tierra_xy[sin_a, 1], y = tierra_xy[sin_a, 2]), coords = c("x", "y"))
    p1 <- st_as_sf(data.frame(x = tierra_xy[con_a, 1], y = tierra_xy[con_a, 2]), coords = c("x", "y"))
    clase[sin_a] <- clase[con_a[st_nearest_feature(p0, p1)]]
  }

  # 2b) mar somero cerca de las áreas -> posición actual -> área. Así se ubican
  #     las partes de cada área que en esa época estaban sumergidas (Antillas,
  #     Istmo), con la misma rotación que la tierra (quedan bien alineadas).
  ca <- tierra_xy[clase > 0, , drop = FALSE]
  sel_m <- xyz[[3]] <= 0 & xyz[[3]] > prof_mar_area &
    xyz[[1]] >= min(ca[, 1]) - 8 & xyz[[1]] <= max(ca[, 1]) + 8 &
    xyz[[2]] >= min(ca[, 2]) - 8 & xyz[[2]] <= max(ca[, 2]) + 8
  mar_xy <- as.matrix(xyz[sel_m, 1:2])
  clase_m <- rep(0L, nrow(mar_xy))
  if (nrow(mar_xy)) {
    hoy_m <- if (edad > 0) rotar_puntos(mar_xy, edad, modelo, inverso = TRUE) else mar_xy
    ok_m <- stats::complete.cases(hoy_m)
    if (any(ok_m)) {
      pts_m <- st_as_sf(data.frame(x = hoy_m[ok_m, 1], y = hoy_m[ok_m, 2]),
                        coords = c("x", "y"), crs = 4326)
      hit_m <- suppressMessages(st_intersects(pts_m, m))
      clase_m[ok_m] <- vapply(hit_m, function(h) if (length(h)) match(m$area[h[1]], areas) else 0L, 0L)
    }
  }
  r_cls <- terra::rast(dem); terra::values(r_cls) <- NA
  r_cls[terra::cellFromXY(r_cls, tierra_xy)] <- clase
  r_inv <- terra::rast(r_cls); terra::values(r_inv) <- 0
  r_inv[terra::cellFromXY(r_inv, tierra_xy[inventada, , drop = FALSE])] <- 1
  if (edad == 0) {                     # presente: las áreas exactas del gpkg
    m_v <- terra::vect(m); m_v$k <- match(m$area, areas)
    r_g <- terra::rasterize(m_v, r_cls, field = "k", touches = TRUE)
    r_cls <- terra::cover(r_g, r_cls)
  }
  con_area <- tierra_xy[clase > 0, , drop = FALSE]
  cx <- mean(stats::quantile(con_area[, 1], c(0.02, 0.98)))   # sin celdas sueltas
  am_xy <- tierra_xy[america, , drop = FALSE]      # región amplia de trabajo
  r_cls <- terra::crop(r_cls, terra::ext(max(min(am_xy[, 1]) - 10, lon_oeste_paleo),
                                         min(max(am_xy[, 1]) + 10, 20),
                                         max(min(am_xy[, 2]) - 10, -78),
                                         min(max(am_xy[, 2]) + 10, 88)))

  r_am <- terra::rast(r_cls); terra::values(r_am) <- NA
  ca_am <- terra::cellFromXY(r_am, tierra_xy)
  #  1 = América, 0 = otro continente, NA = la rotación no dio resultado (no vota)
  v_am <- ifelse(ok, as.integer(america), NA_integer_)
  r_am[ca_am[!is.na(ca_am)]] <- v_am[!is.na(ca_am)]
  if (edad == 0) r_am <- terra::cover(terra::ifel(!is.na(terra::crop(r_g, r_am)), 1L, NA), r_am)

  r_mar <- terra::rast(r_cls); terra::values(r_mar) <- NA
  cm <- terra::cellFromXY(r_mar, mar_xy)
  if (length(cm) && any(!is.na(cm))) r_mar[cm[!is.na(cm)]] <- clase_m[!is.na(cm)]

  # 3) peso de cada clase (0 = tierra sin área, 1–6 = áreas), suavizado en 1°
  clases <- c(0L, seq_along(areas))
  w1 <- terra::focalMat(r_cls, sigma_clase, "Gauss")
  pesos_m1 <- terra::rast(lapply(clases, function(k)
    terra::focal(terra::ifel(is.na(r_mar), 0, r_mar == k), w1, fun = "sum", na.rm = TRUE)))
  pesos1 <- terra::rast(lapply(clases, function(k)
    terra::focal(terra::ifel(is.na(r_cls), 0, r_cls == k), w1, fun = "sum", na.rm = TRUE)))
  am1 <- terra::rast(list(
    terra::focal(terra::ifel(is.na(r_am), 0, r_am == 1), w1, fun = "sum", na.rm = TRUE),
    terra::focal(terra::ifel(is.na(r_am), 0, r_am == 0), w1, fun = "sum", na.rm = TRUE)))
  w2 <- terra::focalMat(r_cls, sigma_relleno, "Gauss")
  pesos2 <- terra::rast(lapply(clases, function(k)
    terra::focal(terra::ifel(is.na(r_cls), 0, r_cls == k), w2, fun = "sum", na.rm = TRUE)))

  # 4) costa: PaleoDEM de 0.2° (nítida) o, si no hay, el de 1° suavizado
  #    (si falta el de 0.2° para UNA edad, solo esa edad usa el de 1°)
  dem_f <- NULL
  if (usar_dem_fino && !isTRUE(getOption("dem_fino_fallo"))) {
    tf <- tryCatch(paleodem_archivos(fino = TRUE), error = function(e) {
      options(dem_fino_fallo = TRUE)
      message("  PaleoDEM de 0.2° no disponible (", conditionMessage(e), "); se usa el de 1°.")
      NULL })
    if (!is.null(tf)) {
      af <- tf$edad[which.min(abs(tf$edad - edad))]
      if (abs(af - edad) <= 0.01) {
        dem_f <- tryCatch(terra::crop(leer_dem(tf$archivo[tf$edad == af][1]), terra::ext(r_cls)),
                          error = function(e) {
                            message("  no se pudo leer el PaleoDEM de 0.2° (", conditionMessage(e), ")")
                            NULL })
      } else message("  no hay PaleoDEM de 0.2° para ", edad, " Ma; se usa el de 1°.")
    }
  }
  if (!is.null(dem_f)) {
    message("  costa con PaleoDEM de 0.2°")
    pesos <- terra::resample(pesos1, dem_f, method = "bilinear")
    tierra_r <- dem_f > 0
    tol <- 0.06
  } else {
    fino <- terra::disagg(r_cls, fact = suavizado_costa, method = "near")
    d_bil <- terra::disagg(dem, fact = suavizado_costa, method = "bilinear")
    d_bil <- terra::crop(d_bil, fino)
    #  costa suavizada (filtro gaussiano) en vez de bloques de 1°
    d_s <- terra::focal(d_bil, terra::focalMat(d_bil, sigma_costa, "Gauss"), fun = "sum",
                        na.rm = TRUE)
    tierra_r <- terra::ifel(is.na(d_s), d_bil > 0, (d_s > 0) | (d_bil > 0))
    pesos <- terra::resample(pesos1, fino, method = "bilinear")
    tol <- 0.4 / suavizado_costa
    message("  costa con PaleoDEM de 1° (más gruesa)")
  }
  if (edad == 0) {                     # presente: toda la tierra del gpkg cuenta como tierra
    g_t <- terra::rasterize(terra::vect(m), tierra_r, touches = TRUE)
    tierra_r <- tierra_r | !is.na(g_t)
    gk <- terra::rasterize(m_v, tierra_r, field = "k", touches = TRUE)
  }
  am_f <- terra::resample(am1, tierra_r, method = "bilinear")
  tierra_r <- tierra_r & (am_f[[1]] >= am_f[[2]]) & (am_f[[1]] > 0.01)
  total <- sum(pesos)
  cls <- terra::ifel(tierra_r, terra::ifel(total > 1e-3, terra::which.max(pesos) - 1, 0), NA)
  if (edad > 0) {                      # huecos "sin área" rodeados por un área
    pb <- terra::resample(pesos2, tierra_r, method = "bilinear")
    pa <- pb[[2:(length(areas) + 1)]]
    frac <- sum(pa) / (sum(pb) + 1e-9)
    cls <- terra::ifel(!is.na(cls) & cls == 0 & frac > 0.5, terra::which.max(pa), cls)
  }
  if (edad == 0) cls <- terra::ifel(!is.na(gk), gk, cls)
  #  partes sumergidas de cada área (solo en el mar)
  pesos_m <- terra::resample(pesos_m1, tierra_r, method = "bilinear")
  cls_m <- terra::ifel(!tierra_r & sum(pesos_m) > 0.12, terra::which.max(pesos_m) - 1, NA)
  k_sum <- match(areas_sumergidas, areas)
  if (length(k_sum)) {
    ok_k <- Reduce(`|`, lapply(k_sum, function(k) cls_m == k))
    cls_m <- terra::ifel(ok_k, cls_m, NA)
  } else cls_m <- terra::ifel(cls_m > 99, cls_m, NA)

  # relieve: elevación, sombreado y área de cada celda (se colorea al graficar)
  dem_r <- if (!is.null(dem_f)) dem_f else terra::resample(dem, cls, method = "bilinear")
  dem_r <- terra::ifel(!is.na(cls) & dem_r <= 0, 5, dem_r)   # tierra con elevación > 0
  dem_r <- terra::ifel(is.na(cls) & dem_r > 0, -1, dem_r)    # tierra fuera de América: no se dibuja
  et <- as.vector(terra::ext(terra::trim(terra::ifel(!is.na(cls), 1, NA))))
  x1 <- et[[1]] - margen_paleo; x2 <- et[[2]] + margen_paleo
  if (x2 - x1 < ancho_lon_paleo) { cx <- (x1 + x2) / 2
    x1 <- cx - ancho_lon_paleo / 2; x2 <- cx + ancho_lon_paleo / 2 }
  y1 <- max(min(et[[3]] - margen_paleo, lat_min_paleo), -80)
  y2 <- min(et[[4]] + margen_paleo, lat_max_paleo)
  marco <- terra::ext(x1, x2, y1, y2)
  ext_m <- terra::intersect(marco, terra::ext(dem_r))
  dem_r <- terra::crop(dem_r, ext_m); cls_r <- terra::crop(cls, ext_m)
  mar_k <- terra::crop(cls_m, ext_m)
  pend <- terra::terrain(dem_r * exagera_relieve, "slope", unit = "radians")
  orie <- terra::terrain(dem_r * exagera_relieve, "aspect", unit = "radians")
  sh <- terra::shade(pend, orie, angle = 40, direction = 315)
  q <- stats::quantile(terra::values(sh), c(0.02, 0.98), na.rm = TRUE)
  sh <- terra::clamp((sh - q[1]) / (q[2] - q[1]), 0, 1)
  ee <- as.vector(terra::ext(dem_r))
  relieve <- list(ext = ee, nr = terra::nrow(dem_r), nc = terra::ncol(dem_r),
                  elev = terra::values(dem_r)[, 1], cls = terra::values(cls_r)[, 1],
                  shade = terra::values(sh)[, 1], mar_cls = terra::values(mar_k)[, 1],
                  inventada = terra::values(terra::resample(terra::crop(r_inv, r_inv),
                                                            dem_r, method = "near"))[, 1] > 0)
  relieve$shade[is.na(relieve$shade)] <- 0.5
  pol <- st_as_sf(terra::as.polygons(cls, dissolve = TRUE))
  names(pol)[1] <- "k"
  st_crs(pol) <- 4326
  pol <- st_make_valid(suppressWarnings(st_simplify(pol, dTolerance = tol)))
  fondo <- st_make_valid(suppressMessages(st_union(pol)))
  m2 <- pol[pol$k > 0, ]
  m2$area <- areas[m2$k]
  m2 <- m2[, "area"]
  #  contorno de las partes sumergidas de las áreas
  pol_m <- NULL
  if (!all(is.na(terra::values(mar_k)))) {
    pol_m <- st_as_sf(terra::as.polygons(mar_k, dissolve = TRUE))
    names(pol_m)[1] <- "k"; st_crs(pol_m) <- 4326
    pol_m <- st_make_valid(suppressWarnings(st_simplify(pol_m, dTolerance = tol)))
    pol_m$area <- areas[pol_m$k]
    pol_m <- pol_m[, "area"]
  }

  # 5) centros de flechas y etiquetas: rotación directa (pocos puntos)
  ce <- mp$centros
  pe <- data.frame(area = names(pos_etiquetas), x = vapply(pos_etiquetas, `[`, 0, 1),
                   y = vapply(pos_etiquetas, `[`, 0, 2))
  xy <- rbind(as.matrix(ce[, c("x", "y")]), as.matrix(pe[, c("x", "y")]))
  pr <- if (edad > 0) rotar_puntos(xy, edad, modelo) else xy
  pr[pr[, 1] > 60, 1] <- pr[pr[, 1] > 60, 1] - 360
  n_c <- nrow(ce)
  centros <- data.frame(area = ce$area, x = pr[seq_len(n_c), 1], y = pr[seq_len(n_c), 2])
  pos_etq <- lapply(seq_len(nrow(pe)), function(i) pr[n_c + i, ])
  names(pos_etq) <- pe$area

  #  las áreas dibujadas con sus islas movidas (Antillas): su punto de flechas se
  #  mueve igual que la isla más cercana a él, para que las flechas salgan y
  #  lleguen a las islas
  hu <- huella_areas(m, edad, modelo)
  if (!is.null(hu) && nrow(hu)) for (a in intersect(areas_huella, centros$area)) {
    h <- hu[hu$area == a, ]
    if (!nrow(h)) next
    c0 <- ce[ce$area == a, ]
    j <- which.min((h$x0 - c0$x)^2 + (h$y0 - c0$y)^2)
    centros[centros$area == a, c("x", "y")] <- c(c0$x + h$dx[j], c0$y + h$dy[j])
  }

  mv <- as.vector(marco)
  bb <- st_bbox(c(xmin = mv[[1]], ymin = mv[[3]], xmax = mv[[2]], ymax = mv[[4]]),
                crs = st_crs(4326))
  out <- list(m = m2, centros = centros, bbox = bb, fondo = st_sf(geometry = fondo),
              pos_etq = pos_etq, edad = edad, relieve = relieve,
              areas_mar = pol_m, huella = hu,
              istmo = huella_istmo(m, edad, modelo))
  saveRDS(out, cache)
  out
}

#  Imagen del relieve: mar por profundidad, tierra sombreada y teñida con el
#  color de cada área según 'alfa' (0 = sin linajes todavía)
pintar_relieve <- function(R, alfa) {
  el <- R$elev; k <- R$cls; sh <- R$shade
  out <- rep("#FFFFFF00", length(el))               # mar: sin color (transparente)
  if (isTRUE(colorear_mar)) {
    mar <- !is.na(el) & el <= 0
    pos <- 1 - sqrt(pmin(6000, -el[mar]) / 6000)
    out[mar] <- rgb(grDevices::colorRamp(col_mar)(pos), maxColorValue = 255)
  }
  out[!is.na(el) & !is.na(k) & el <= 0] <- "#FFFFFF00"
  #  partes sumergidas de un área ya colonizada: tinte suave del color del área
  if (!is.null(R$mar_cls)) {
    im <- which(!is.na(el) & el <= 0 & !is.na(R$mar_cls) & R$mar_cls > 0)
    if (length(im)) {
      km <- R$mar_cls[im]
      am <- alfa[areas[km]]; am[is.na(am)] <- 0
      am <- am * alfa_area_mar
      t_ok <- am > 0
      if (any(t_ok)) {
        b  <- if (isTRUE(colorear_mar)) t(col2rgb(out[im[t_ok]])) else
          matrix(255, sum(t_ok), 3)
        ca <- t(col2rgb(col_area[areas[km[t_ok]]]))
        out[im[t_ok]] <- rgb(am[t_ok] * ca + (1 - am[t_ok]) * b, maxColorValue = 255)
      }
    }
  }
  tie <- !is.na(el) & el > 0
  ki <- k[tie]; ki[is.na(ki)] <- 0
  a <- ifelse(ki > 0, alfa[areas[pmax(ki, 1)]], 0); a[is.na(a)] <- 0
  a <- a * alfa_area_mapa
  alt <- pmin(1, sqrt(pmax(el[tie], 0) / 4000))
  plano <- identical(estilo_mapa, "plano")
  base <- grDevices::colorRamp(col_altitud)(alt)
  ca <- t(col2rgb(col_area[areas[pmax(ki, 1)]]))
  mezcla <- a * ca + (1 - a) * base
  f <- if (plano) 0.86 + 0.26 * sh[tie] else 0.62 + 0.55 * sh[tie]
  v <- mezcla * f; v[v > 255] <- 255
  out[tie] <- rgb(v, maxColorValue = 255)
  as.raster(matrix(out, nrow = R$nr, ncol = R$nc, byrow = TRUE))
}

#  número de dispersiones
fmt_peso <- function(p) ifelse(abs(p - round(p)) < 0.05, as.character(round(p)),
                               sprintf("%.1f", p))

# --- puntos de tierra de cada área (para anclar las flechas) ---------------
#  Devuelve area, x, y, interior (a >= ~1.5° de la orilla del área).
puntos_area <- function(mp) {
  r <- NULL
  if (!is.null(mp$relieve)) {
    R <- mp$relieve
    r <- terra::rast(nrows = R$nr, ncols = R$nc, extent = terra::ext(as.numeric(R$ext)))
    v <- R$cls; v[is.na(R$elev) | R$elev <= 0 | (!is.na(v) & v == 0)] <- NA
    if (!is.null(R$inventada)) v[!is.na(R$inventada) & R$inventada] <- NA   # sin flechas ahí
    terra::values(r) <- v
  } else if (!is.null(mp$m) && nrow(mp$m)) {
    b <- mp$bbox
    r0 <- terra::rast(extent = terra::ext(b[["xmin"]], b[["xmax"]], b[["ymin"]], b[["ymax"]]),
                      resolution = 0.25)
    vv <- terra::vect(mp$m); vv$k <- match(mp$m$area, areas)
    r <- terra::rasterize(vv, r0, field = "k")
  }
  out <- list()
  if (!is.null(r)) {
    fa <- max(1, round(0.5 / terra::res(r)[1]))
    if (fa > 1) r <- terra::aggregate(r, fa, fun = "modal", na.rm = TRUE)
    n_er <- max(1, round(1.5 / terra::res(r)[1]))          # ~1.5° hacia adentro
    n_er2 <- max(1, round(0.6 / terra::res(r)[1]))         # ~0.6° hacia adentro
    for (k in seq_along(areas)) {
      mk <- terra::ifel(!is.na(r) & r == k, 1, NA)
      xy <- terra::crds(mk, na.rm = TRUE)
      if (!nrow(xy)) next
      er <- terra::focal(terra::ifel(is.na(mk), 0, 1), w = 2 * n_er + 1, fun = "min",
                         na.rm = FALSE)
      xi <- terra::crds(terra::ifel(!is.na(er) & er == 1, 1, NA), na.rm = TRUE)
      #  nivel intermedio (~0.6° hacia adentro) para áreas angostas
      #  (Andes): si no tienen puntos interiores, la flecha sale de su parte central
      er2 <- terra::focal(terra::ifel(is.na(mk), 0, 1), w = 2 * n_er2 + 1, fun = "min",
                          na.rm = FALSE)
      xs <- terra::crds(terra::ifel(!is.na(er2) & er2 == 1, 1, NA), na.rm = TRUE)
      out[[length(out) + 1]] <- data.frame(area = areas[k], x = xy[, 1], y = xy[, 2],
                                           interior = FALSE, semi = FALSE)
      if (nrow(xs)) out[[length(out) + 1]] <- data.frame(area = areas[k], x = xs[, 1],
                                                         y = xs[, 2], interior = FALSE, semi = TRUE)
      if (nrow(xi)) out[[length(out) + 1]] <- data.frame(area = areas[k], x = xi[, 1],
                                                         y = xi[, 2], interior = TRUE, semi = TRUE)
    }
  }
  #  Antillas: las flechas llegan/salen SOLO del centro.
  h <- if (!is.null(mp$huella) && nrow(mp$huella)) mp$huella else if (!is.null(mp$m))
    suppressWarnings(st_cast(st_cast(st_make_valid(mp$m[mp$m$area %in% areas_huella, ]),
                                     "MULTIPOLYGON"), "POLYGON")) else NULL
  if (!is.null(h) && nrow(h)) {
    out <- lapply(out, function(d) d[!d$area %in% unique(h$area), , drop = FALSE])
    a_h <- as.numeric(st_area(st_set_crs(st_geometry(h), NA)))
    h <- h[a_h >= max(a_h) * 0.05, ]                        # solo islas no diminutas
    pc <- suppressWarnings(st_coordinates(st_point_on_surface(st_set_crs(st_geometry(h), NA))))
    out[[length(out) + 1]] <- data.frame(area = h$area, x = pc[, 1], y = pc[, 2],
                                         interior = TRUE, semi = TRUE)
  }
  if (!length(out)) return(NULL)
  do.call(rbind, out)
}

# --- proyección de los mapas de época -------------------------------------
crs_mapa <- function(bb) {
  lon0 <- mean(c(bb[["xmin"]], bb[["xmax"]])); lat0 <- mean(c(bb[["ymin"]], bb[["ymax"]]))
  switch(proyeccion_mapa,
         ortografica = sprintf("+proj=ortho +lat_0=%.2f +lon_0=%.2f +R=6371000 +units=m +no_defs",
                               lat0, lon0),
         mollweide = sprintf("+proj=moll +lon_0=%.2f +R=6371000 +units=m +no_defs", lon0),
         NULL)
}
a_proy <- function(x, y, P) {
  xy <- suppressWarnings(sf::sf_project("EPSG:4326", P, cbind(x, y), keep = TRUE, warn = FALSE))
  xy[!is.finite(xy)] <- NA
  xy
}
pj <- function(df, P) {                 # proyecta las columnas x, y de un data.frame
  if (is.null(P) || is.null(df) || !nrow(df)) return(df)
  xy <- a_proy(df$x, df$y, P)
  df$x <- xy[, 1]; df$y <- xy[, 2]
  df[!is.na(df$x) & !is.na(df$y), , drop = FALSE]
}
proyectar_imagen <- function(img, e, P) {
  M <- as.matrix(img)
  v <- t(col2rgb(as.vector(t(M)), alpha = TRUE))
  r <- terra::rast(nrows = nrow(M), ncols = ncol(M), nlyrs = 4,
                   extent = terra::ext(as.numeric(e)), crs = "EPSG:4326")
  terra::values(r) <- v
  rp <- terra::project(r, P, method = "bilinear")
  w <- terra::values(rp); w[is.na(w)] <- 0; w <- pmin(pmax(w, 0), 255)
  col <- rgb(w[, 1], w[, 2], w[, 3], w[, 4], maxColorValue = 255)
  list(img = as.raster(matrix(col, terra::nrow(rp), terra::ncol(rp), byrow = TRUE)),
       e = as.vector(terra::ext(rp)))
}

curva <- function(x1, y1, x2, y2, curv = 0.25, n = 40, recorte = c(0.10, 0.90)) {
  mx <- (x1 + x2) / 2; my <- (y1 + y2) / 2
  dx <- x2 - x1; dy <- y2 - y1
  cx <- mx - curv * dy; cy <- my + curv * dx
  t <- seq(recorte[1], recorte[2], length.out = n)
  data.frame(x = (1 - t)^2 * x1 + 2 * (1 - t) * t * cx + t^2 * x2,
             y = (1 - t)^2 * y1 + 2 * (1 - t) * t * cy + t^2 * y2)
}

cortes_peso <- function(mx) {
  b <- pretty(c(1, mx), n = 3)
  b <- unique(c(1, b[b >= 1 & b <= mx]))
  if (length(b) == 1 && mx > 1.5) b <- c(1, round(mx))
  b
}

#  mp       : salida de leer_mapa()
#  alfa     : intensidad (0–1) de cada área (vector con nombres A..F)
#  flechas  : data.frame desde, hacia, peso [, nueva (lógico)]
#  etiquetas: texto por área (vector con nombres), se dibuja en pos_etiquetas
#  contorno : áreas a contornear en negro (p. ej. el rango ancestral)
#  max_peso : peso máximo de la escala de grosor (para comparar figuras)
#  nota     : texto corto bajo el mapa
mapa_panel <- function(mp, alfa, flechas = NULL, etiquetas = NULL, contorno = NULL,
                       max_peso = NULL, numeros = TRUE, nota = NULL, alfa_min = 0.12) {
  m <- mp$m
  m$alfa <- alfa[m$area]
  m$alfa[is.na(m$alfa)] <- 0
  bb <- mp$bbox
  P <- if (!is.null(mp$relieve)) crs_mapa(bb) else NULL   # proyección (solo mapas de época)
  g <- ggplot()
  if (!is.null(mp$relieve)) {                         # mapa de época con relieve
    e <- mp$relieve$ext
    img <- pintar_relieve(mp$relieve, alfa)
    if (!is.null(P)) { pim <- proyectar_imagen(img, e, P); img <- pim$img; e <- pim$e }
    g <- g + annotation_raster(img, e[1], e[2], e[3], e[4], interpolate = TRUE)
    if (!is.null(mp$fondo))
      g <- g + geom_sf(data = mp$fondo, fill = NA, color = "grey45", linewidth = 0.2)
    if (!is.null(mp$huella) && nrow(mp$huella)) {
      a_h <- alfa[mp$huella$area]; a_h[is.na(a_h)] <- 0
      a_h <- a_h * alfa_area_mapa
      b_h <- col2rgb(col_altitud[1])[, 1]
      c_h <- t(col2rgb(col_area[mp$huella$area]))
      f_h <- rgb(a_h * c_h + (1 - a_h) * matrix(b_h, nrow(c_h), 3, byrow = TRUE),
                 maxColorValue = 255)
      g <- g + geom_sf(data = mp$huella, fill = f_h, color = NA)
    }
    if (!is.null(mp$istmo) && nrow(mp$istmo)) {
      a_i <- alfa[mp$istmo$area]; a_i[is.na(a_i)] <- 0
      g <- g + geom_sf(data = mp$istmo, fill = alpha(col_area[mp$istmo$area], 0.15 + 0.3 * a_i),
                       color = unname(col_area[mp$istmo$area]), linetype = "22",
                       linewidth = 0.35)
    }
    if (isTRUE(contorno_areas) && !is.null(mp$areas_mar) && nrow(mp$areas_mar))
      g <- g + geom_sf(data = mp$areas_mar, fill = NA, linetype = "22",
                       color = unname(col_area[mp$areas_mar$area]), linewidth = 0.3)
  } else {
    if (!is.null(mp$fondo))
      g <- g + geom_sf(data = mp$fondo, fill = "grey97", color = "grey85", linewidth = 0.1)
    g <- g +
      geom_sf(data = m, fill = "grey92", color = NA) +
      geom_sf(data = m, aes(fill = area, alpha = alfa_min + (1 - alfa_min) * alfa),
              color = "white", linewidth = 0.15) +
      scale_fill_manual(values = col_area, guide = "none") +
      scale_alpha_identity()
  }
  if (length(contorno))
    g <- g + geom_sf(data = m[m$area %in% contorno, ], fill = NA, color = "grey5",
                     linewidth = 0.6)
  if (!is.null(flechas) && nrow(flechas)) {
    cen <- mp$centros
    ancho_m <- diff(c(bb["xmin"], bb["xmax"]))
    flechas$tipo <- ifelse(es_adyacente(flechas$desde, flechas$hacia),
                           "Áreas vecinas", "Larga distancia")
    #  curvatura: las flechas que salen de la misma área se ordenan por
    #  dirección y se curvan hacia su propio lado, así no se cruzan ni se enciman
    a0 <- cen[match(flechas$desde, cen$area), ]; b0 <- cen[match(flechas$hacia, cen$area), ]
    flechas$ang <- atan2(b0$y - a0$y, b0$x - a0$x)
    flechas <- flechas %>% group_by(desde) %>%
      mutate(o = rank(ang, ties.method = "first") - (n() + 1) / 2,
             curv = ifelse(o >= 0, 1, -1) * (0.18 + 0.12 * abs(o))) %>%
      ungroup() %>% arrange(desc(peso)) %>% as.data.frame()
    #  flechas de ida y vuelta (A→B y B→A): ambas con curvatura positiva, así cada
    #  una se curva hacia su propio lado y quedan separadas
    ida_vuelta <- paste(flechas$hacia, flechas$desde) %in% paste(flechas$desde, flechas$hacia)
    flechas$curv[ida_vuelta] <- abs(flechas$curv[ida_vuelta])
    n_f <- nrow(flechas)

    #  1) cada flecha sale de un punto de TIERRA de su área de origen y llega a un
    #     punto de TIERRA de su área de destino
    pts <- puntos_area(mp)
    d_sep <- ancho_m * 0.08      # separación deseada entre extremos de flechas distintas
    l_min <- ancho_m * 0.08      # largo mínimo de una flecha (para que quepa su número)
    usados <- matrix(numeric(0), ncol = 2)
    elegir <- function(a) {
      if (is.null(pts)) return(NULL)
      z <- pts[pts$area == a, ]
      if (!nrow(z)) return(NULL)
      if (sum(z$interior) >= 3) z <- z[z$interior, ] else
        if (sum(z$semi) >= 3) z <- z[z$semi, ]     # áreas angostas (Andes)
      if (nrow(z) > 400) z <- z[round(seq(1, nrow(z), length.out = 400)), ]
      z
    }
    penal <- function(X, Y) {
      if (!nrow(usados)) return(rep(0, length(X)))
      d <- sqrt(outer(X, usados[, 1], "-")^2 + outer(Y, usados[, 2], "-")^2)
      rowSums(pmax(d_sep - d, 0))
    }
    #  número de cruces entre una curva y las ya colocadas
    cruces <- function(TR, lista) {
      if (!length(lista)) return(0)
      a1 <- TR[-nrow(TR), , drop = FALSE]; a2 <- TR[-1, , drop = FALSE]
      sum(vapply(lista, function(Q) {
        b1 <- Q[-nrow(Q), , drop = FALSE]; b2 <- Q[-1, , drop = FALSE]
        o <- function(p, q, r1, r2) {         # lado de cada punto r respecto a cada segmento p→q
          dx <- q[, 1] - p[, 1]; dy <- q[, 2] - p[, 2]
          sign(outer(dx, r2) - outer(dy, r1) - (dx * p[, 2] - dy * p[, 1]))
        }
        o1 <- o(a1, a2, b1[, 1], b1[, 2]); o2 <- o(a1, a2, b2[, 1], b2[, 2])
        o3 <- t(o(b1, b2, a1[, 1], a1[, 2])); o4 <- t(o(b1, b2, a2[, 1], a2[, 2]))
        sum(o1 * o2 < 0 & o3 * o4 < 0)
      }, 0))
    }
    #  flechas que corren cerca de otra flecha
    cerca <- function(TR, lista) {
      if (!length(lista)) return(0)
      Q <- do.call(rbind, lista)
      d <- sqrt(outer(TR[, 1], Q[, 1], "-")^2 + outer(TR[, 2], Q[, 2], "-")^2)
      sum(apply(d, 1, min) < ancho_m * 0.02) / 4
    }
    trazo <- function(x1, y1, x2, y2, cu) {
      L <- sqrt((x2 - x1)^2 + (y2 - y1)^2) + 1e-9
      as.matrix(curva(x1, y1, x2, y2, curv = cu, n = 40,
                      recorte = c(min(0.1, 0.4 / L), 1 - min(0.1, 0.4 / L))))
    }
    curvas_opc <- c(0.12, -0.12, 0.22, -0.22, 0.35, -0.35, 0.5, -0.5, 0.7, -0.7)
    #  tierra de cada área en una malla de 0.5°: para que una flecha no atraviese
    #  áreas que no son ni su origen ni su destino
    #   malla precalculada (rápida): en cada celda de 0.5° se guarda qué
    #  áreas hay a ~1° o menos (bits), para que la flecha no pase encima ni rozando
    #  otras áreas (p. ej. Florida) y se curve hacia el lado libre
    M_ar <- NULL
    if (!is.null(pts)) {
      gx <- round(pts$x * 2); gy <- round(pts$y * 2)
      x0 <- min(gx) - 3; y0 <- min(gy) - 3
      M_ar <- matrix(0L, max(gx) - x0 + 4, max(gy) - y0 + 4)
      for (k in seq_along(areas)) {
        sel <- pts$area == areas[k]
        if (!any(sel)) next
        L <- matrix(FALSE, nrow(M_ar), ncol(M_ar))
        for (dx in -2:2) for (dy in -2:2)
          L[cbind(gx[sel] - x0 + 1 + dx, gy[sel] - y0 + 1 + dy)] <- TRUE
        M_ar <- M_ar + L * 2L^(k - 1L)
      }
    }
    sobre_otras <- function(TR, a, b) {
      if (is.null(M_ar)) return(0)
      ix <- round(TR[, 1] * 2) - x0 + 1; iy <- round(TR[, 2] * 2) - y0 + 1
      ok <- ix >= 1 & ix <= nrow(M_ar) & iy >= 1 & iy <= ncol(M_ar)
      if (!any(ok)) return(0)
      v <- M_ar[cbind(ix[ok], iy[ok])]
      propias <- sum(2L^(match(c(a, b), areas) - 1L))
      sum(bitwAnd(as.integer(v), 63L - as.integer(propias)) != 0)
    }
    centro_de <- function(a) data.frame(cen[cen$area == a, c("x", "y")], interior = TRUE)
    SS <- lapply(seq_len(n_f), function(i) {
      z <- elegir(flechas$desde[i]); if (is.null(z)) centro_de(flechas$desde[i]) else z })
    EE <- lapply(seq_len(n_f), function(i) {
      z <- elegir(flechas$hacia[i]); if (is.null(z)) centro_de(flechas$hacia[i]) else z })
    sol <- vector("list", n_f)
    #  busca, para la flecha i, la curvatura que no cruza
    #  ninguna otra flecha, lejos de los demás extremos
    buscar <- function(i, otras) {
      S <- SS[[i]]; E <- EE[[i]]
      ext <- do.call(rbind, lapply(otras, function(o) rbind(o$a, o$b)))
      usados <<- if (is.null(ext)) matrix(numeric(0), ncol = 2) else ext
      D <- sqrt(outer(S$x, E$x, "-")^2 + outer(S$y, E$y, "-")^2)
      base0 <- D + 4 * pmax(l_min - D, 0) + 3 * outer(penal(S$x, S$y), penal(E$x, E$y), "+")
      lst <- lapply(otras, `[[`, "TR")
      # la flecha sale y llega en la ZONA DE CONTACTO entre las dos
      #  áreas (los puntos más cercanos entre ellas, p. ej. Andes de Colombia <-> Istmo).
      tol0 <- max(ancho_m * 0.06, 0.35 * min(D))
      #  larga distancia (punteada)
      w_sobre <- if (es_adyacente(flechas$desde[i], flechas$hacia[i])) 0.02 else 0.001
      mejor <- NULL; m_costo <- Inf
      for (f_tol in c(1, 2.5)) {
        base <- base0; base[D > min(D) + f_tol * tol0] <- Inf
        top <- order(base)[seq_len(min(80, sum(is.finite(base))))]
        #  primero el costo barato (distancia, curvatura, pasar
        #  sobre otras áreas) de todas las opciones; luego se revisan los cruces en
        #  orden de costo y se para en cuanto ninguna opción restante puede ganar
        cand <- expand.grid(t = top, cu = curvas_opc)
        TRs <- vector("list", nrow(cand)); barato <- numeric(nrow(cand))
        for (j in seq_len(nrow(cand))) {
          w <- arrayInd(cand$t[j], dim(base))
          TRs[[j]] <- trazo(S$x[w[1]], S$y[w[1]], E$x[w[2]], E$y[w[2]], cand$cu[j])
          # solo se curva para no cruzar áreas
          barato[j] <- base[cand$t[j]] + ancho_m * 0.08 * abs(cand$cu[j]) +
            ancho_m * w_sobre * sobre_otras(TRs[[j]], flechas$desde[i], flechas$hacia[i])
        }
        for (j in order(barato)) {
          if (barato[j] >= m_costo) break
          nc <- cruces(TRs[[j]], lst)
          if (1e3 * nc + barato[j] >= m_costo) next
          nc <- nc + cerca(TRs[[j]], lst)
          cst <- 1e3 * nc + barato[j]
          if (cst < m_costo) { m_costo <- cst
            w <- arrayInd(cand$t[j], dim(base))
            mejor <- list(a = c(S$x[w[1]], S$y[w[1]]), b = c(E$x[w[2]], E$y[w[2]]),
                          cu = cand$cu[j], TR = TRs[[j]], nc = nc) }
        }
        if (!is.null(mejor) && mejor$nc == 0) break
      }
      mejor
    }
    for (i in seq_len(n_f)) sol[[i]] <- buscar(i, sol[seq_len(i - 1)])
    #  pasadas de mejora: cada flecha se vuelve a colocar viendo a TODAS las demás
    for (pasada in 1:3) {
      cambio <- FALSE
      for (i in seq_len(n_f)) {
        otras <- sol[-i]
        actual <- cruces(sol[[i]]$TR, lapply(otras, `[[`, "TR")) +
          cerca(sol[[i]]$TR, lapply(otras, `[[`, "TR"))
        if (actual == 0) next
        nueva <- buscar(i, otras)
        if (nueva$nc < actual) { sol[[i]] <- nueva; cambio <- TRUE }
      }
      if (!cambio) break
    }
    for (i in seq_len(n_f)) {
      flechas$x1[i] <- sol[[i]]$a[1]; flechas$y1[i] <- sol[[i]]$a[2]
      flechas$x2[i] <- sol[[i]]$b[1]; flechas$y2[i] <- sol[[i]]$b[2]
      flechas$curv[i] <- sol[[i]]$cu
    }
    l_f <- sqrt((flechas$x2 - flechas$x1)^2 + (flechas$y2 - flechas$y1)^2) + 1e-9
    mxp <- if (is.null(max_peso)) max(flechas$peso) else max_peso
    ancho_l <- function(p) 0.35 + 1.55 * p / mxp
    rc <- lapply(l_f, function(L) c(min(0.1, 0.4 / L), 1 - min(0.1, 0.4 / L)))
    cv <- do.call(rbind, lapply(seq_len(n_f), function(i)
      cbind(curva(flechas$x1[i], flechas$y1[i], flechas$x2[i], flechas$y2[i],
                  curv = flechas$curv[i], recorte = rc[[i]]),
            id = i, peso = flechas$peso[i], tipo = flechas$tipo[i])))
    g <- g +
      geom_path(data = pj(cv, P), aes(x, y, group = id, linewidth = peso, linetype = tipo),
                color = "grey15", alpha = 0.8, lineend = "round", linejoin = "round",
                arrow = arrow(length = unit(1.8, "mm"), type = "closed")) +
      scale_linewidth(range = c(0.35, 1.9), limits = c(0, mxp), guide = "none") +
      scale_linetype_manual(values = c("Áreas vecinas" = "solid", "Larga distancia" = "22"),
                            name = NULL,
                            guide = guide_legend(override.aes = list(linewidth = 0.6)))
    if (numeros) {
      #  3) número DENTRO de su propia flecha (recuadro blanco),
      #     en el tramo donde no pasa ninguna otra flecha, lejos de las puntas y de
      #     los demás números. 
      d_lab <- ancho_m * 0.045           # entre números
      d_otr <- ancho_m * 0.022           # entre el número y cualquier OTRA flecha
      d_pta <- ancho_m * 0.035           # entre el número y cualquier punta de flecha
      puntas <- do.call(rbind, lapply(split(cv, cv$id), function(z) z[nrow(z), c("x", "y")]))
      puestos <- matrix(numeric(0), ncol = 2)
      dmin <- function(px, py, X, Y) if (!length(X)) Inf else min(sqrt((X - px)^2 + (Y - py)^2))
      guias <- list()
      lab <- do.call(rbind, lapply(seq_len(n_f), function(i) {
        cc <- curva(flechas$x1[i], flechas$y1[i], flechas$x2[i], flechas$y2[i],
                    curv = flechas$curv[i], recorte = c(0.2, 0.72), n = 27)
        otras <- cv[cv$id != i, ]
        puntuar <- function(px, py) {
          d_o <- if (nrow(otras)) min(vapply(split(otras, otras$id), function(z)
            dmin(px, py, z$x, z$y) - ancho_m * 0.003 * ancho_l(z$peso[1]), 0)) else Inf
          min(d_o / d_otr,
              dmin(px, py, puntas$x, puntas$y) / d_pta,
              dmin(px, py, puestos[, 1], puestos[, 2]) / d_lab,
              min(px - bb[["xmin"]], bb[["xmax"]] - px, py - bb[["ymin"]], bb[["ymax"]] - py) /
                (ancho_m * 0.03))
        }
        orden <- order(abs(seq_len(nrow(cc)) - (nrow(cc) + 1) / 2))   # del centro hacia afuera
        h_on <- vapply(orden, function(k) puntuar(cc$x[k], cc$y[k]), 0)
        #  siempre DENTRO de su flecha
        k <- orden[if (any(h_on >= 1)) which(h_on >= 1)[1] else which.max(h_on)]
        px <- cc$x[k]; py <- cc$y[k]
        puestos <<- rbind(puestos, c(px, py))
        data.frame(x = px, y = py,
                   txt = ifelse(flechas$peso[i] < 1, "<1", as.character(round(flechas$peso[i]))))
      }))
      if (length(guias)) {
        gd <- do.call(rbind, guias)
        if (!is.null(P)) {
          a1 <- a_proy(gd$x, gd$y, P); a2 <- a_proy(gd$xend, gd$yend, P)
          gd <- data.frame(x = a1[, 1], y = a1[, 2], xend = a2[, 1], yend = a2[, 2])
          gd <- gd[stats::complete.cases(gd), ]
        }
        g <- g + geom_segment(data = gd, aes(x, y, xend = xend, yend = yend),
                              color = "grey25", linewidth = 0.25)
      }
      g <- g + geom_label(data = pj(lab, P), aes(x, y, label = txt), size = 2.2, fontface = "bold",
                          label.padding = unit(0.08, "lines"), label.size = 0.2,
                          label.r = unit(0.08, "lines"), fill = "white", color = "grey10")
    }
  }
  if (!is.null(etiquetas)) {
    pe <- if (!is.null(mp$pos_etq)) mp$pos_etq else pos_etiquetas
    ce <- data.frame(area = names(pe),
                     x = vapply(pe, `[`, 0, 1),
                     y = vapply(pe, `[`, 0, 2))
    ce <- ce[ce$area %in% names(etiquetas), ]
    ce$txt <- etiquetas[ce$area]
    ce <- pj(ce, P)
    g <- g + geom_label(data = ce, aes(x, y, label = txt), size = 2.6, fontface = "bold",
                        color = col_area[ce$area], fill = alpha("white", 0.9),
                        label.padding = unit(0.15, "lines"), label.size = 0.25,
                        lineheight = 0.95)
  }
  coord <- if (is.null(P)) {
    coord_sf(xlim = c(bb["xmin"], bb["xmax"]), ylim = c(bb["ymin"], bb["ymax"]),
             expand = FALSE, crs = 4326, default_crs = 4326)
  } else {
    sx <- seq(bb[["xmin"]], bb[["xmax"]], length.out = 80)
    sy <- seq(bb[["ymin"]], bb[["ymax"]], length.out = 80)
    bx <- a_proy(c(sx, rep(bb[["xmax"]], 80), rev(sx), rep(bb[["xmin"]], 80)),
                 c(rep(bb[["ymin"]], 80), sy, rep(bb[["ymax"]], 80), rev(sy)), P)
    xr <- range(c(bx[, 1], e[1:2]), na.rm = TRUE); yr <- range(c(bx[, 2], e[3:4]), na.rm = TRUE)
    coord_sf(xlim = xr, ylim = yr, expand = FALSE, crs = P, default_crs = NULL)
  }
  g + coord +
    labs(x = NULL, y = NULL, caption = nota) +
    theme_void(base_size = 9) +
    theme(plot.caption = element_text(size = 7, color = "grey30", hjust = 0.5),
          legend.position = "bottom", legend.box = "vertical",
          legend.text = element_text(size = 7), legend.title = element_text(size = 7.5),
          legend.key.width = unit(0.9, "cm"), legend.key.height = unit(0.35, "cm"),
          legend.spacing.y = unit(0, "pt"), legend.margin = margin(0, 0, 0, 0),
          legend.box.spacing = unit(2, "pt"))
}

# --- dispersiones aproximadas por rama -----------------------------------
#  Para cada rama: rango MAP al inicio (start_state del nodo hijo) vs.
#  rango MAP al final (end_state). Cada área ganada cuenta como UNA
#  dispersión, solo si
#  pp_inicio x pp_final >= pp_min_dispersion. Resumen aproximado;
#  los conteos formales requieren mapeo estocástico (BSM).
dispersiones <- function(D, nodos = NULL) {
  phy <- D$phy
  ed <- phy$edge
  if (!is.null(nodos)) ed <- ed[ed[, 2] %in% nodos, , drop = FALSE]
  ms <- D$map_start; me <- D$map_end
  s <- ms[match(ed[, 2], ms$node), ]; e <- me[match(ed[, 2], me$node), ]
  out <- lapply(seq_len(nrow(ed)), function(i) {
    if (is.na(s$rango[i]) || is.na(e$rango[i]) || s$rango[i] == "Ø") return(NULL)
    a_s <- strsplit(s$rango[i], "")[[1]]; a_e <- strsplit(e$rango[i], "")[[1]]
    gan <- setdiff(a_e, a_s)
    if (!length(gan)) return(NULL)
    pp_ev <- s$pp[i] * e$pp[i]
    if (pp_ev < pp_min_dispersion) return(NULL)
    expand.grid(desde = a_s, hacia = gan, stringsAsFactors = FALSE) %>%
      mutate(peso = 1 / length(a_s), pp = round(pp_ev, 3), nodo = ed[i, 2],
             edad = (D$edad[ed[i, 1]] + D$edad[ed[i, 2]]) / 2,
             edad_nodo = D$edad[ed[i, 2]],      # nodo donde aparece el área nueva
             edad_padre = D$edad[ed[i, 1]])
  })
  out <- do.call(rbind, out)
  if (is.null(out)) out <- data.frame(desde = character(), hacia = character(),
                                      peso = numeric(), pp = numeric(), nodo = integer(),
                                      edad = numeric(), edad_nodo = numeric(),
                                      edad_padre = numeric())
  out
}

#  Un área que aparece en un nodo confiable (pp del rango MAP >= pp_min_dispersion)
#  sin que ninguna dispersión registrada en su linaje la explique (porque pasó por
#  nodos con rango incierto o el cambio quedó en la cladogénesis). Se registra
#  como dispersión desde las áreas que ya tenía el linaje, y se fecha en el
#  PRIMER nodo del linaje donde el área ya aparece en el rango más probable.
llegadas_faltantes <- function(D, disp) {
  phy <- D$phy; me <- D$map_end
  r_end <- me$rango[match(seq_len(D$nn), me$node)]
  p_end <- me$pp[match(seq_len(D$nn), me$node)]
  areas_de <- function(r) if (is.na(r) || r %in% c("Ø", "otros")) character(0) else
    strsplit(r, "")[[1]]
  gan_reg <- split(disp$hacia, disp$nodo)            # áreas ya ganadas en cada rama
  ed <- reorder(phy, "cladewise")$edge               # de la raíz hacia las puntas
  padre <- setNames(phy$edge[, 1], phy$edge[, 2])
  r0 <- D$N + 1
  linaje <- vector("list", D$nn); visto <- vector("list", D$nn)
  linaje[[r0]] <- areas_de(r_end[r0]); visto[[r0]] <- integer(0)
  out <- list()
  for (i in seq_len(nrow(ed))) {
    p <- ed[i, 1]; h <- ed[i, 2]
    av <- union(linaje[[p]], gan_reg[[as.character(h)]])
    vs <- visto[[p]]
    ah <- areas_de(r_end[h])
    for (a in setdiff(ah, c(av, names(vs)))) vs[a] <- h      # primer nodo donde aparece
    if (!is.na(p_end[h]) && p_end[h] >= pp_min_dispersion) {
      for (a in setdiff(ah, av)) if (length(av)) {
        n0 <- if (a %in% names(vs)) unname(vs[a]) else h
        out[[length(out) + 1]] <- data.frame(
          desde = av, hacia = a, peso = 1 / length(av), pp = round(p_end[h], 3), nodo = n0,
          edad = (D$edad[padre[as.character(n0)]] + D$edad[n0]) / 2,
          edad_nodo = D$edad[n0], edad_padre = D$edad[padre[as.character(n0)]],
          stringsAsFactors = FALSE)
      }
      linaje[[h]] <- ah; visto[[h]] <- integer(0)
    } else {
      linaje[[h]] <- av; visto[[h]] <- vs
    }
  }
  if (!length(out)) return(disp[0, ])
  out <- do.call(rbind, out)
  out[!duplicated(out[, c("desde", "hacia", "nodo")]), ]    # un evento por nodo
}

resumir_flechas <- function(disp, min_peso = 0.5, max_n = 8) {
  if (!nrow(disp)) return(data.frame(desde = character(), hacia = character(),
                                     peso = numeric()))
  disp %>% group_by(desde, hacia) %>% summarise(peso = sum(peso), .groups = "drop") %>%
    filter(peso >= min_peso) %>% arrange(desc(peso)) %>% head(max_n)
}

# --- proporción de linajes en cada área durante un intervalo -------------
ocupacion <- function(D, t_ini, t_fin, n_t = 7) {
  ed <- D$phy$edge
  ts <- seq(t_ini, t_fin, length.out = n_t + 2)[-c(1, n_t + 2)]
  res <- sapply(ts, function(t) {
    vivos <- ed[D$edad[ed[, 1]] > t & D$edad[ed[, 2]] <= t, 2]
    if (!length(vivos)) return(setNames(rep(0, length(areas)), areas))
    pa <- (D$pa_start[vivos, , drop = FALSE] + D$pa_end[vivos, , drop = FALSE]) / 2
    colMeans(pa)
  })
  rowMeans(matrix(res, nrow = length(areas), dimnames = list(areas, NULL)))
}

# --- guardar en PDF y PNG ---------------------------------------------------
dispositivo_pdf <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf

guardar <- function(p, nombre, ancho, alto, dpi = 300) {
  f_pdf <- file.path(dir_fig, paste0(nombre, ".pdf"))
  f_png <- file.path(dir_fig, paste0(nombre, ".png"))
  ggsave(f_pdf, p, width = ancho, height = alto, units = "in",
         device = dispositivo_pdf, limitsize = FALSE)
  ggsave(f_png, p, width = ancho, height = alto, units = "in", dpi = dpi,
         bg = "white", limitsize = FALSE)
  message("Guardado: ", f_pdf, " / .png")
}
