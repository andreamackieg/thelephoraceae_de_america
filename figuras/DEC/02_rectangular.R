# =====================================================================
#  02_rectangular.R — Figura suplementaria: árbol completo (DEC)  
#   - sectores en los nodos con las probabilidades de los rangos
#   - matriz de 6 recuadros por terminal (A–F)
#   - nombres de las secuencias
#   - sombra de color + línea punteada por época, con su nombre arriba
#   - leyenda: áreas y combinaciones (colores distintos) + mapa + género
#   - orden: Odontia como outgroup, luego los linajes más viejos de Thelephora
#  Salidas:
#   (a) Fig2_DEC_rectangular_completo.pdf/.png  -> una sola hoja larga
#   (b) Fig2_DEC_rectangular_paginas.pdf        -> varias páginas carta
#       + PNG por página en la carpeta Fig2_paginas_png/
# =====================================================================

if (!exists("dir_scripts")) dir_scripts <- "C:/Users/andre/Documents/DEC/scripts_figuras"
source(file.path(dir_scripts, "00_comun.R"), encoding = "UTF-8")

# ---- parámetros propios de esta figura ---------------------------------
puntas_por_pagina <- 80       # versión por páginas
ancho_pagina <- 8.5; alto_pagina <- 11
ancho_largo  <- 11            # versión de una sola hoja
frac_etiquetas <- 0.45        # fracción del ancho para matriz + nombres
radio_pie   <- 0.42           # radio 
edad_min_pies <- 0            # solo sectores en nodos más viejos que esto (Ma)
mostrar_hombros <- TRUE       # sectores pequeños con start_state
con_epocas      <- TRUE       # tira de épocas y periodos geológicos abajo
sombras        <- TRUE       # sombra de color por época detrás de las ramas
alfa_sombras   <- 0.22       # transparencia de las sombras (0 = invisible, 1 = sólido)
colorear_ramas  <- FALSE      # TRUE = ramas con el color del rango MAP
mostrar_genero  <- TRUE       # barra Odontia / Thelephora junto a la matriz
hacer_png_paginas <- TRUE
titulo_fig2 <- "DEC de Thelephoraceae en América"

D <- if (exists("D", envir = globalenv(), inherits = FALSE) && is.list(D)) D else cargar_datos()
phy <- D$phy; raiz <- D$raiz; N <- D$N
col_comb <- asignar_colores_comb(D)

# ---- base del árbol ----------------------------------------------------
p0 <- ggtree(phy, ladderize = TRUE, right = D$right, size = 0.2, color = "grey15")
p0 <- revts(p0)
pd <- p0$data
pd$edad <- -pd$x
pd$x_padre <- pd$x[match(pd$parent, pd$node)]

xmin <- -raiz * 1.015
xmax <- raiz * frac_etiquetas / (1 - frac_etiquetas)
w_col <- raiz * 0.016                                   # ancho de cada recuadro
x_col <- raiz * 0.012 + (seq_along(areas) - 1) * w_col   # columnas A–F
x_gen <- max(x_col) + w_col * 1.1
x_txt <- if (mostrar_genero) x_gen + w_col * 0.9 else max(x_col) + w_col * 0.9

if (colorear_ramas) {
  pd <- pd %>% left_join(D$map_end %>% select(node, rango_rama = rango), by = "node")
  p0$data <- pd
  p0 <- p0 + aes(color = rango_rama)
}

# sectores (end_state) en nodos internos
pies_end <- D$end %>% agrupar_otros() %>%
  inner_join(pd %>% filter(!isTip, edad >= edad_min_pies) %>% select(node, x, y), by = "node") %>%
  rename(id = node)
# hombros (start_state) a la altura del padre
pies_start <- D$start %>% agrupar_otros() %>%
  inner_join(pd %>% filter(!is.na(x_padre), node != parent, edad >= edad_min_pies) %>%
               select(node, x = x_padre, y), by = "node") %>%
  rename(id = node)

puntas <- pd %>% filter(isTip) %>% select(node, label, y) %>%
  left_join(D$grupos %>% select(node, grupo), by = "node")
pres <- presencia_puntas(D)
matriz <- do.call(rbind, lapply(seq_along(areas), function(i)
  data.frame(node = puntas$node, y = puntas$y, x = x_col[i],
             valor = ifelse(pres[puntas$node, i], areas[i], "vacío"))))

rangos_fig <- orden_rangos(c(areas, pies_end$rango, if (mostrar_hombros) pies_start$rango))
cols <- c(colores_rangos(rangos_fig), "vacío" = "white", col_genero)

# ---- función que arma el panel del árbol para un rango de y -------------
#  ylim = rango de puntas; arriba se agrega una fila con las letras A–F
panel_arbol <- function(ylim, alto_panel, ancho_panel, tam_txt) {
  ylim2 <- c(ylim[1], ylim[2] + 1.6)
  rx <- radio_pie * (diff(c(xmin, xmax)) / ancho_panel) / (diff(ylim2) / alto_panel)
  en_rango <- function(df) df[df$y > ylim[1] - 2 & df$y < ylim[2] + 2, ]
  dentro   <- function(df) df[df$y > ylim[1] & df$y < ylim[2], ]
  poly <- pie_poligonos(en_rango(pies_end), rx, radio_pie)
  pt <- dentro(puntas); mt <- dentro(matriz)
  cab <- data.frame(x = x_col, y = ylim[2] + 0.85, a = areas)
  p <- p0
  if (sombras) p$layers <- c(sombras_epocas(raiz, ylim[1] - 1, ylim[2], alfa_sombras), p$layers)
  et <- etiquetas_epocas(raiz, ylim[2] + 0.85, tam_txt * 1.15, diff(c(xmin, xmax)), ancho_panel)
  if (mostrar_hombros) {
    poly_s <- pie_poligonos(en_rango(pies_start), rx * 0.6, radio_pie * 0.6)
    if (!is.null(poly_s))
      p <- p + geom_polygon(data = poly_s, aes(x, y, group = grupo, fill = rango),
                            color = "grey25", linewidth = 0.05, inherit.aes = FALSE)
  }
  if (!is.null(poly))
    p <- p + geom_polygon(data = poly, aes(x, y, group = grupo, fill = rango),
                          color = "grey20", linewidth = 0.06, inherit.aes = FALSE)
  p <- p +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = ylim[2], ymax = Inf, fill = "white") +
    geom_tile(data = mt, aes(x = x, y = y, fill = valor), width = w_col * 0.88,
              height = 0.82, color = "grey55", linewidth = 0.05, inherit.aes = FALSE) +
    geom_tile(data = cab, aes(x = x, y = y, fill = a), width = w_col * 0.88, height = 1.1,
              inherit.aes = FALSE) +
    geom_text(data = cab, aes(x = x, y = y, label = a), color = "white", fontface = "bold",
              size = tam_txt * 1.15, inherit.aes = FALSE) +
    geom_text(data = et, aes(x = x, y = y, label = txt), color = "grey25", fontface = "bold",
              size = tam_txt * 1.15, inherit.aes = FALSE)
  if (mostrar_genero)
    p <- p + geom_tile(data = pt, aes(x = x_gen, y = y, fill = grupo), width = w_col * 0.7,
                       height = 1, inherit.aes = FALSE)
  p + scale_fill_manual(values = cols, guide = "none") +
    scale_color_manual(values = cols, na.value = "grey15", guide = "none") +
    geom_text(data = pt, aes(x = x_txt, y = y, label = label), hjust = 0,
              size = tam_txt, inherit.aes = FALSE) +
    coord_cartesian(xlim = c(xmin, xmax), ylim = ylim2, expand = FALSE) +
    theme_tree() + theme(plot.margin = margin(2, 4, 0, 4))
}

mp <- leer_mapa()
ley_genero <- leyenda_genero(tam = 2.6)
n_rangos <- length(orden_rangos(ifelse(con_color_propio(rangos_fig), rangos_fig, "otros")))

# =====================================================================
#  (a) Versión de una sola hoja larga
# =====================================================================
ncol_ley <- 4
filas_ley <- ceiling(n_rangos / ncol_ley)
alto_header <- max(1.5, 0.55 + (filas_ley + 1.5) * 0.17); alto_barra <- 0.6
pulg_punta <- min(0.07, (199 - alto_header - alto_barra - 0.2) / (N + 1.6))  # límite de 200 in del PDF
alto_arbol <- (N + 1.6) * pulg_punta
alto_total <- alto_header + alto_arbol + alto_barra

arbol <- panel_arbol(c(0.5, N + 0.5), alto_arbol, ancho_largo - 0.3, tam_txt = 1.2)
ancho_mapa <- alto_header - 0.45
piezas <- list(leyenda_rangos(rangos_fig, ncol = ncol_ley, tam = 2.5), mapa_mini(mp, tam = 2.2))
anchos <- c(6.2, ancho_mapa)
if (mostrar_genero) {
  #  misma altura de renglón que la leyenda de rangos
  piezas <- c(piezas, list(wrap_plots(ley_genero, plot_spacer(), ncol = 1,
                                      heights = c(3.3, max(0.1, filas_ley + 1.3 - 3.3)))))
  anchos <- c(anchos, 2.4)
}
cabecera <- wrap_plots(piezas, nrow = 1, widths = anchos)
fig2 <- wrap_elements(cabecera + plot_annotation(
            title = titulo_fig2,
            theme = theme(plot.title = element_text(size = 13, face = "bold")))) /
  arbol / barra_tiempo(c(xmin, xmax), con_epocas = con_epocas) +
  plot_layout(heights = c(alto_header, alto_arbol, alto_barra))

f_pdf <- file.path(dir_fig, "Fig2_DEC_rectangular_completo.pdf")
ggsave(f_pdf, fig2, width = ancho_largo, height = alto_total, units = "in",
       device = dispositivo_pdf, limitsize = FALSE)
dpi_largo <- min(150, floor(32000 / alto_total))
ggsave(sub("\\.pdf$", ".png", f_pdf), fig2, width = ancho_largo, height = alto_total,
       units = "in", dpi = dpi_largo, bg = "white", limitsize = FALSE)
message("Guardado: ", f_pdf, " / .png (", dpi_largo, " dpi)")

# =====================================================================
#  (b) Versión por páginas (carta)
# =====================================================================
n_pag <- ceiling(N / puntas_por_pagina)
alto_arbol_p <- alto_pagina - 1.1
dir_png <- file.path(dir_fig, "Fig2_paginas_png")
if (hacer_png_paginas) dir.create(dir_png, showWarnings = FALSE)

alto_ley_pag <- (ceiling(n_rangos / 3) + 1.6) * 0.21
pag_leyenda <- wrap_plots(c(list(leyenda_rangos(rangos_fig, ncol = 3, tam = 2.8,
                                                ancho_in = ancho_pagina - 0.8)),
                            if (mostrar_genero) list(leyenda_genero(tam = 2.8)),
                            list(wrap_plots(plot_spacer(), mapa_mini(mp, tam = 3.2), plot_spacer(),
                                            nrow = 1, widths = c(0.15, 0.7, 0.15)),
                                 plot_spacer())), ncol = 1,
                          heights = c(alto_ley_pag, if (mostrar_genero) 0.7, 5, 1)) +
  plot_annotation(title = titulo_fig2,
                  caption = sprintf("%d terminales en %d páginas.", N, n_pag))

f_pag <- file.path(dir_fig, "Fig2_DEC_rectangular_paginas.pdf")
dispositivo_pdf(f_pag, width = ancho_pagina, height = alto_pagina, onefile = TRUE)
print(pag_leyenda)
for (i in seq_len(n_pag)) {
  y1 <- (i - 1) * puntas_por_pagina + 0.5
  y2 <- min(i * puntas_por_pagina, N) + 0.5
  ylim <- c(y1, y1 + puntas_por_pagina)   # misma escala en todas las páginas
  pg <- panel_arbol(ylim, alto_arbol_p, ancho_pagina - 0.3, tam_txt = 1.9) /
    barra_tiempo(c(xmin, xmax), tam = 2.2, con_epocas = con_epocas) +
    plot_layout(heights = c(alto_arbol_p, 0.55)) +
    plot_annotation(caption = sprintf("Página %d de %d · terminales %d–%d",
                                      i, n_pag, ceiling(y1), floor(y2)),
                    theme = theme(plot.caption = element_text(size = 7, color = "grey40")))
  print(pg)
  if (hacer_png_paginas)
    ggsave(file.path(dir_png, sprintf("Fig2_pagina_%02d.png", i)), pg,
           width = ancho_pagina, height = alto_pagina, dpi = 300, bg = "white")
  if (i %% 5 == 0) message("  página ", i, "/", n_pag)
}
invisible(dev.off())
message("Guardado: ", f_pag, if (hacer_png_paginas) paste0(" y PNGs en ", dir_png))
