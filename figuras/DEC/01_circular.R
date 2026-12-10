# =====================================================================
#  01_circular.R — Figura 1: árbol circular completo (sin nombres)
#   - ramas coloreadas por el rango más probable (MAP)
#   - gráficos de sectores: raíz + nodos donde el linaje GANA un área
#     (colonizaciones; siempre se dibujan)
#   - puntos en todos los demás nodos (color = rango más probable)
#   - eje de tiempo EXPANDIDO hacia el presente (exp_tiempo > 1), para
#     que los clados recientes ocupen más espacio
#   - círculos de tiempo + escala geológica
#   - anillo externo: género (Odontia / Thelephora)
# =====================================================================

if (!exists("dir_scripts")) dir_scripts <- "C:/Users/andre/Documents/DEC/scripts_figuras"
source(file.path(dir_scripts, "00_comun.R"), encoding = "UTF-8")

# ---- parámetros propios de esta figura ---------------------------------
exp_tiempo     <- 1.6      # 1 = tiempo lineal; >1 amplía lo reciente (1.4–2.0 funciona bien)
hueco_grados   <- 16       # hueco del círculo (ahí va la escala geológica)
angulo_hueco   <- 0        # 0 = hueco a la derecha
grosor_rama    <- 0.18
min_puntas_pie <- 8        # clados grandes: nodos con >= este no. de puntas
min_puntas_clave <- 5      # colonizaciones: tamaño mínimo del clado
pp_min_clave   <- 0.5      # colonizaciones: pp mínima del rango en el nodo y en su ancestro
tam_punto      <- 0.55     # puntos de los demás nodos
radio_pie_rel  <- 0.019    # radio del sector como fracción del radio del árbol
separacion_pie <- 1.9      # distancia mínima entre centros (en radios)
max_pies       <- 180
circulos_ma    <- c(5, 10, 20, 40, 60, 80)
grosor_anillo  <- 0.028    # grosor del anillo de género (fracción del radio)
mostrar_genero <- TRUE     # anillo externo Odontia / Thelephora
lim_mapa_mini  <- c(-168, -28, -57, 78)  # recorte del mapa (lon mín, lon máx, lat mín, lat máx):
                                         # centrado en el continente
ancho_fig <- 14; alto_fig <- 11

D <- if (exists("D", envir = globalenv(), inherits = FALSE) && is.list(D)) D else cargar_datos()
phy <- D$phy; raiz <- D$raiz; N <- D$N
col_comb <- asignar_colores_comb(D)

# distancia desde la raíz (Ma) -> radio en la figura
radio <- function(x) raiz * (pmin(pmax(x, 0), raiz) / raiz)^exp_tiempo

# ---- coordenadas rectangulares -> polares -> cartesianas ---------------
pd <- ggtree(phy, ladderize = TRUE, right = D$right)$data
hueco <- hueco_grados * pi / 180
cen_h <- angulo_hueco * pi / 180
ang0  <- cen_h - hueco / 2
theta <- function(y) ang0 - (y - 0.5) / N * (2 * pi - hueco)
pd$th <- theta(pd$y)
pd$r  <- radio(pd$x)
pd$cx <- pd$r * cos(pd$th); pd$cy <- pd$r * sin(pd$th)
pd <- pd %>% left_join(D$map_end %>% select(node, rango_map = rango), by = "node")
pd$r_padre  <- pd$r[match(pd$parent, pd$node)]
pd$th_padre <- pd$th[match(pd$parent, pd$node)]

# ramas
ramas <- pd %>% filter(node != parent)
radial <- ramas %>% transmute(x = r_padre * cos(th), y = r_padre * sin(th),
                              xend = cx, yend = cy, rango = rango_map)
arcos <- do.call(rbind, lapply(seq_len(nrow(ramas)), function(i) {
  a1 <- ramas$th_padre[i]; a2 <- ramas$th[i]
  n  <- max(2, ceiling(abs(a2 - a1) / (pi / 180)))
  a  <- seq(a1, a2, length.out = n)
  data.frame(x = ramas$r_padre[i] * cos(a), y = ramas$r_padre[i] * sin(a),
             id = i, rango = ramas$rango_map[i])
}))

# ---- elección de sectores ------------------------------------------------
#  1) nodos clave: raíz + nodos que ganan un área respecto a su ancestro
#  2) clados grandes sin encimarse
me <- D$map_end
padre <- setNames(phy$edge[, 1], phy$edge[, 2])
int <- (N + 1):D$nn
r_n  <- me$rango[match(int, me$node)];                     pp_n  <- me$pp[match(int, me$node)]
r_p  <- me$rango[match(padre[as.character(int)], me$node)]; pp_p  <- me$pp[match(padre[as.character(int)], me$node)]
gana <- mapply(function(a, b) !is.na(a) && !is.na(b) &&
                 length(setdiff(strsplit(a, "")[[1]], strsplit(b, "")[[1]])) > 0, r_n, r_p)
clave <- c(N + 1, int[which(gana & pp_n >= pp_min_clave & pp_p >= pp_min_clave &
                              D$n_puntas[int] >= min_puntas_clave)])
message("Nodos con ganancia de área (sector obligatorio): ", length(clave) - 1)

r_pie <- raiz * radio_pie_rel
cand <- pd %>% filter(!isTip) %>%
  mutate(n_puntas = D$n_puntas[node], es_clave = node %in% clave) %>%
  filter(es_clave | n_puntas >= min_puntas_pie) %>%
  arrange(desc(es_clave), desc(n_puntas), desc(x))
elegidos <- integer(0); chicos <- integer(0); cx_e <- numeric(0); cy_e <- numeric(0)
for (i in seq_len(nrow(cand))) {
  d <- sqrt((cx_e - cand$cx[i])^2 + (cy_e - cand$cy[i])^2)
  if (!length(d) || all(d > separacion_pie * r_pie)) {
    if (length(elegidos) >= max_pies && !cand$es_clave[i]) next
    elegidos <- c(elegidos, cand$node[i]); cx_e <- c(cx_e, cand$cx[i]); cy_e <- c(cy_e, cand$cy[i])
  } else if (cand$es_clave[i]) chicos <- c(chicos, cand$node[i])
}
message("Sectores: ", length(elegidos), " completos + ", length(chicos), " reducidos")
pies_de <- function(nodos) D$end %>% agrupar_otros() %>% filter(node %in% nodos) %>%
  left_join(pd %>% select(node, x = cx, y = cy), by = "node") %>% rename(id = node)
pies <- pies_de(c(elegidos, chicos))
poly <- pie_poligonos(pies_de(elegidos), r_pie, r_pie)
poly_ch <- pie_poligonos(pies_de(chicos), r_pie * 0.6, r_pie * 0.6)
if (!is.null(poly_ch)) { poly_ch$grupo <- paste0("ch", poly_ch$grupo); poly <- rbind(poly, poly_ch) }

puntos <- pd %>% filter(!isTip, !node %in% c(elegidos, chicos), !is.na(rango_map))

# ---- círculos de tiempo --------------------------------------------------
circulo <- function(rad, id) {
  a <- seq(ang0, ang0 - (2 * pi - hueco), length.out = 360)
  data.frame(x = rad * cos(a), y = rad * sin(a), id = id)
}
tt <- circulos_ma[circulos_ma < raiz]
circ_t <- do.call(rbind, lapply(tt, function(t) circulo(radio(raiz - t), t)))
a_lab  <- cen_h - hueco * 0.25
tt_l   <- tt[radio(raiz - tt) > raiz * 0.12]
lab_t  <- data.frame(x = radio(raiz - tt_l) * cos(a_lab), y = radio(raiz - tt_l) * sin(a_lab),
                     txt = paste(tt_l, "Ma"))

# ---- escala geológica radial dentro del hueco ---------------------------
sector <- function(r1, r2, a1, a2, n = 20) {
  a <- seq(a1, a2, length.out = n)
  data.frame(x = c(r1 * cos(a), rev(r2 * cos(a))), y = c(r1 * sin(a), rev(r2 * sin(a))))
}
banda_geo <- function(tab, a1, a2, id) {
  tab <- tab[tab$fin < raiz, ]
  tab$inicio <- pmin(tab$inicio, raiz)
  r1 <- radio(raiz - tab$inicio); r2 <- radio(raiz - tab$fin)
  pol <- do.call(rbind, lapply(seq_len(nrow(tab)), function(i)
    cbind(sector(r1[i], r2[i], a1, a2), g = paste(id, i), color = tab$color[i])))
  am <- (a1 + a2) / 2
  largo <- r2 - r1
  rm <- r2 - 0.45 * largo
  ancho <- rm * (a2 - a1)
  u <- raiz / 95
  txt <- ifelse(largo > nchar(tab$nombre) * 1.2 * u & ancho >= 1.6 * u, tab$nombre,
                ifelse(largo > 2.5 * u & ancho >= 0.8 * u, tab$abrev, ""))
  ang_txt <- am * 180 / pi
  ang_txt <- ifelse(ang_txt > 90 & ang_txt < 270, ang_txt - 180, ang_txt)
  list(pol = pol, txt = data.frame(x = rm * cos(am), y = rm * sin(am), txt = txt, ang = ang_txt))
}
gr <- pi / 180
b_ep <- banda_geo(epocas,   cen_h + 0.3 * gr, cen_h + 3.7 * gr, "ep")
b_pe <- banda_geo(periodos, cen_h + 3.7 * gr, cen_h + 7.1 * gr, "pe")
geo_pol <- rbind(b_ep$pol, b_pe$pol)
geo_txt <- rbind(b_ep$txt, b_pe$txt)

# ---- anillo externo: género ------------------------------------------------
tips <- pd %>% filter(isTip) %>% arrange(y) %>%
  left_join(D$grupos %>% select(node, grupo), by = "node")
arco_pol <- function(y1, y2, r1, r2, id, valor) {
  n <- max(3, ceiling((y2 - y1) / N * 720))
  a <- seq(theta(y1), theta(y2), length.out = n)
  data.frame(x = c(r1 * cos(a), rev(r2 * cos(a))), y = c(r1 * sin(a), rev(r2 * sin(a))),
             id = id, valor = valor)
}
if (mostrar_genero) {
  tr <- rle(tips$grupo); fin_t <- cumsum(tr$lengths); ini_t <- fin_t - tr$lengths + 1
  anillo_gen <- do.call(rbind, lapply(seq_along(tr$values), function(j)
    arco_pol(tips$y[ini_t[j]] - 0.5, tips$y[fin_t[j]] + 0.5, raiz * 1.015,
             raiz * (1.015 + grosor_anillo), paste0("g", j), tr$values[j])))
}

# ---- figura ------------------------------------------------------------------
rangos_fig <- orden_rangos(c(areas, pd$rango_map[!is.na(pd$rango_map)], pies$rango))
cols <- colores_rangos(rangos_fig)
cols_todo <- c(cols, col_genero)

p <- ggplot() +
  geom_path(data = circ_t, aes(x, y, group = id), color = "grey82",
            linetype = "22", linewidth = 0.25) +
  geom_segment(data = radial, aes(x, y, xend = xend, yend = yend, color = rango),
               linewidth = grosor_rama, lineend = "round") +
  geom_path(data = arcos, aes(x, y, group = id, color = rango), linewidth = grosor_rama) +
  scale_color_manual(values = cols, na.value = "grey60", guide = "none") +
  geom_point(data = puntos, aes(cx, cy, fill = rango_map), shape = 21, size = tam_punto,
             stroke = 0.08, color = "grey20") +
  theme_void()
if (mostrar_genero)
  p <- p + geom_polygon(data = anillo_gen, aes(x, y, group = id, fill = valor))
p <- p +
  geom_polygon(data = poly, aes(x, y, group = grupo, fill = rango),
               color = "grey15", linewidth = 0.12) +
  geom_polygon(data = geo_pol, aes(x, y, group = g), fill = geo_pol$color,
               color = "grey35", linewidth = 0.15) +
  geom_text(data = geo_txt, aes(x, y, label = txt, angle = ang), size = 1.9) +
  geom_text(data = lab_t, aes(x, y, label = txt), size = 2.1, color = "grey35") +
  scale_fill_manual(values = cols_todo, guide = "none") +
  coord_equal(clip = "off") +
  theme_void() + theme(plot.margin = margin(0, 0, 0, 0))

# ---- columna derecha: mapa grande arriba, leyendas abajo -------
mp <- leer_mapa()
ancho_der <- ancho_fig * 1.3 / 4.3                    # ancho de la columna (pulgadas)
centrar <- function(g, w) {                            # al centro de la columna
  w <- min(w, ancho_der); s <- (ancho_der - w) / 2
  wrap_plots(plot_spacer(), g, plot_spacer(), nrow = 1, widths = c(s, w, s))
}
tam_ley <- 2.6
n_r <- length(orden_rangos(ifelse(con_color_propio(rangos_fig), rangos_fig, "otros")))
ley <- leyenda_rangos(rangos_fig, ncol = 2, titulo = "Rango de áreas", tam = tam_ley)

#  centro visual de las leyendas
ancho_txt_mm <- function(txt, tam, bold = FALSE) {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  vapply(txt, function(s) grid::convertWidth(grid::grobWidth(grid::textGrob(
    s, gp = grid::gpar(fontsize = tam * ggplot2::.pt, fontface = if (bold) 2 else 1))),
    "mm", valueOnly = TRUE), 0)
}
w_ley_est <- min(ancho_leyenda_rangos(rangos_fig, 2, tam_ley), ancho_der)
local({
  r <- orden_rangos(ifelse(con_color_propio(rangos_fig), rangos_fig, "otros"))
  txt <- ifelse(r == "otros", "Otros rangos", nombre_rango(r))
  nr <- ceiling(length(r) / 2); cl <- (seq_along(r) - 1) %/% nr
  cuadro <- tam_ley * 1.2; sep <- tam_ley * 0.6
  anchos <- cuadro + sep + tapply(nchar(txt), cl, max) * tam_ley * 0.47 + tam_ley * 1.6
  x0 <- c(0, cumsum(anchos))[seq_along(anchos)]
  w_real <- tapply(ancho_txt_mm(txt, tam_ley), cl, max)
  der <- max(x0 + cuadro + sep + w_real,
             ancho_txt_mm("Rango de áreas", tam_ley * 1.12, bold = TRUE))
  w_ley_vis <<- min(der / 25.4, w_ley_est)
})
centro_ley <- (ancho_der - w_ley_est) / 2 + w_ley_vis / 2

#  mapa: caja con la misma proporción que el mapa, centrada en las leyendas
lim_m <- if (is.null(lim_mapa_mini)) as.numeric(mp$bbox[c("xmin", "xmax", "ymin", "ymax")]) else
  lim_mapa_mini
asp_mapa <- diff(lim_m[3:4]) / diff(lim_m[1:2]) / cos(mean(lim_m[3:4]) * pi / 180)
w_mapa <- min(ancho_der * 0.96, 2 * min(centro_ley, ancho_der - centro_ley),
              (alto_fig * 0.5) / asp_mapa)
pieza_mapa <- wrap_plots(plot_spacer(),
                         mapa_mini(mp, tam = 3, lim = lim_mapa_mini) +
                           theme(plot.margin = margin(0, 0, 0, 0)),
                         plot_spacer(), nrow = 1,
                         widths = c(centro_ley - w_mapa / 2, w_mapa,
                                    ancho_der - centro_ley - w_mapa / 2))
piezas  <- list(pieza_mapa,
                centrar(ley, ancho_leyenda_rangos(rangos_fig, 2, tam_ley)))
alturas <- c(w_mapa * asp_mapa, (ceiling(n_r / 2) + 1.6) * 0.2)
if (mostrar_genero) {
  piezas  <- c(piezas, list(centrar(leyenda_genero(tam = tam_ley),
                                    ancho_leyenda_rangos(rangos_fig, 2, tam_ley))))
  alturas <- c(alturas, 0.75)
}
libre <- max(0.1, (alto_fig - 0.6 - sum(alturas)) / 2)
derecha <- wrap_plots(c(list(plot_spacer()), piezas, list(plot_spacer())), ncol = 1,
                      heights = c(libre, alturas, libre))

fig1 <- (p | derecha) + plot_layout(widths = c(3, 1.3)) +
  plot_annotation(title = tit("DEC de Thelephoraceae en América"),
                  theme = theme(plot.title = element_text(size = 14, face = "bold"),
                                plot.margin = margin(6, 6, 6, 6)))

guardar(fig1, "Fig1_DEC_circular", ancho_fig, alto_fig, dpi = 400)
