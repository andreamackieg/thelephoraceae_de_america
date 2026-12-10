# =====================================================================
#  03_historia.R — Historia biogeográfica
#
#  (a) Fig3_periodo_XX: una figura por periodo. Árbol completo con el
#      periodo resaltado (lo posterior en gris) + mapa en el que se van
#      iluminando las áreas conforme son colonizadas, con las dispersiones
#      de ese periodo. Periodos seguidos con las mismas rutas
#      de dispersión se juntan en una sola figura.
#      - En el árbol se marca la rama donde aparece por primera vez cada
#        ruta (p. ej. A→E).
#      - Grosor de la flecha proporcional al número de dispersiones (misma
#        escala en todas las figuras); el número va junto a la flecha.
#        Punteada = áreas no vecinas (larga distancia).
#      - Solo se muestran los eventos geológicos/climáticos del periodo.
#  (b) Fig4_clado_XX: clados que ponen a prueba la hipótesis
#      (subárbol(es) + mapa con las dispersiones dentro del clado). Si una
#      entrada encuentra varios clados (k = 1:2), van juntos en una figura.
#
#  Dispersiones = resumen aproximado por rama (ver dispersiones() en
#  00_comun.R). Para conteos formales usa mapeo estocástico (BSM).
# =====================================================================

if (!exists("dir_scripts")) dir_scripts <- "C:/Users/andre/Documents/DEC/scripts_figuras"
source(file.path(dir_scripts, "00_comun.R"), encoding = "UTF-8")
`%||%` <- function(a, b) if (is.null(a)) b else a

# ---- (a) PERIODOS (Ma) ------------------------------------------------------
#  inicio = NA significa "desde la raíz"
cortes <- data.frame(
  nombre = c("Cretácico tardío", "Paleoceno", "Eoceno", "Oligoceno",
             "Mioceno", "Plioceno", "Pleistoceno–Holoceno"),
  inicio = c(NA, 66, 56, 33.9, 23.03, 5.333, 2.58),
  fin    = c(66, 56, 33.9, 23.03, 5.333, 2.58, 0))

# ---- (b) CLADOS DE LA HIPÓTESIS ---------------------------------------------
#  Cada clado se ubica con UNA de estas opciones:
#    nodo   = 1234                     -> número de nodo del árbol
#    puntas = c("puntaA", "puntaB")    -> ancestro común de esas dos puntas
#    paises = c("Colombia", ...)       -> el clado más grande 
#             esos países, edad <= edad_max y >= min_frac de sus puntas en
#             ellos (los candidatos se guardan en candidatos_paises_XX.csv)
#    antillas = TRUE                   -> clados con ancestro antillano (C) que
#             dispersan desde C hacia Sudamérica (D/E/F) Y hacia Norteamérica
#             (A/B) antes de 'antes_de' Ma (cierre del Istmo)
#    area = "F", desde = "A"           -> clados con ancestro en F cuyo ancestro
#             inmediato incluye A
#  k = 1, 2... elige el 1.º, 2.º... candidato (del más viejo al más joven).
#  k = 1:2 -> los dos clados (mismo evento) en UNA figura.
clados <- list(
  list(paises = c("Colombia", "Panama", "Mexico"), edad_max = 6, min_frac = 0.6),
  list(antillas = TRUE, antes_de = 3, k = 1:2),
  list(area = "F", desde = "A", k = 1:2)
)

# ---- parámetros gráficos ----------------------------------------------------
max_pies_panel     <- 35    # sectores máximos por árbol
radio_pie_rel      <- 0.012 # radio de los sectores (fracción del no. de puntas)
max_puntas_detalle <- 90    # subárboles con <= puntas llevan hombros (start_state)
min_peso_flecha    <- 1     # rutas con menos de 1 dispersión no se dibujan (tampoco las nuevas)
max_flechas        <- 8     # periodos: máximo de rutas por mapa
max_flechas_ultimo <- 20    # Pleistoceno–Holoceno: todas las rutas (>= min_peso_flecha)
dividir_ultimo     <- TRUE  # Pleistoceno–Holoceno en dos figuras:
corte_frecuentes   <- 10    #   (a) rutas con >= este no. de dispersiones, (b) rutas con menos
max_flechas_clado  <- 4     # clados: máximo de rutas por mapa
eventos_solo_siguiente <- c("EOT", "iNHG")  # si caen en el límite final, solo se muestran en el periodo siguiente
juntar_periodos    <- TRUE  # une periodos seguidos con las mismas rutas de dispersión
max_pies_disp      <- 45    # máximo de sectores obligatorios en nodos con dispersión
mapas_paleo        <- TRUE  # Fig. 3: mapa paleogeográfico de cada periodo (PALEOMAP);
                            # FALSE = mapa actual. Edad del mapa = punto medio del periodo
                            # (se usa el PaleoDEM más cercano, cada 5 Ma).
primer_mapa_raiz   <- TRUE  # primer periodo: mapa a la edad de la raíz (FALSE = punto medio)
col_nueva          <- "grey10"   # marcas de primera dispersión en el árbol
ancho_fig <- 13; alto_fig <- 7.4
ancho_arbol_in <- 6.0; alto_arbol_in <- 5.0   # tamaño aprox. del panel del árbol

D  <- if (exists("D", envir = globalenv(), inherits = FALSE) && is.list(D)) D else cargar_datos()
mp <- leer_mapa()
phy <- D$phy; raiz <- D$raiz; N <- D$N
col_comb <- asignar_colores_comb(D)
nota_flechas <- "Grosor de la flecha proporcional al número de dispersiones."
cortes <- cortes[cortes$fin < raiz, ]
cortes$inicio[is.na(cortes$inicio) | cortes$inicio > raiz] <- raiz

fmt <- function(x) ifelse(abs(x) < 0.05, "0", sprintf("%.1f", x))

disp_todas <- dispersiones(D)
write.csv(disp_todas, file.path(dir_fig, "dispersiones_por_rama.csv"), row.names = FALSE)

pies_end_all   <- agrupar_otros(D$end)
pies_start_all <- agrupar_otros(D$start)
pres <- presencia_puntas(D)

# ---------------------------------------------------------------------------
# utilidades
# ---------------------------------------------------------------------------
elegir_sin_encimar <- function(df, rx, ry, max_n, forzar = integer(0)) {
  df <- df[order(-df$prioridad), ]
  sel <- integer(0); xs <- numeric(0); ys <- numeric(0)
  for (i in seq_len(nrow(df))) {
    if (length(sel) >= max_n) break
    ok <- df$node[i] %in% forzar || !length(xs) ||
      all(abs(xs - df$x[i]) > 2 * rx | abs(ys - df$y[i]) > 2 * ry)
    if (ok) { sel <- c(sel, df$node[i]); xs <- c(xs, df$x[i]); ys <- c(ys, df$y[i]) }
  }
  sel
}

componer <- function(arbol, xlim, mapa, rangos, titulo, ev, ajustar_mapa = FALSE) {
  clave <- paste(strwrap(texto_lineas(ev), width = 125), collapse = "\n")
  n_l <- length(strsplit(clave, "\n")[[1]])
  txt <- ggplot() + annotate("text", x = 0, y = 1, label = clave, hjust = 0, vjust = 1,
                             size = 2.2, color = "grey30", lineheight = 0.95) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") +
    theme_void() + theme(plot.margin = margin(8, 0, 0, 0))
  izq <- barra_eventos(xlim, ev, tam = 2.4, ancho_in = ancho_arbol_in) / arbol /
    barra_tiempo(xlim, tam = 2.3) / txt +
    plot_layout(heights = c(0.085, 1, 0.1, 0.035 + 0.022 * n_l))
  nc <- 8
  ley <- leyenda_rangos(rangos, ncol = nc, tam = 2.3, titulo = "Rango de áreas",
                        ancho_in = ancho_fig - 0.4)
  n_f <- ceiling(length(orden_rangos(rangos)) / nc)
  if (ajustar_mapa)     # el mapa no rebasa la altura del árbol + escala de tiempo
    mapa <- wrap_plots(plot_spacer(), mapa, plot_spacer(), ncol = 1,
                       heights = c(0.085, 1.1, 0.035 + 0.022 * n_l))
  ((izq | mapa) + plot_layout(widths = c(1, 0.95))) / ley +
    plot_layout(heights = c(1, 0.05 + 0.035 * n_f)) +
    plot_annotation(title = tit(titulo),
                    theme = theme(plot.title = element_text(size = 13, face = "bold"),
                                  plot.margin = margin(6, 8, 4, 8)))
}

# ===========================================================================
#  (a) PERIODOS
# ===========================================================================
p_full <- revts(ggtree(phy, ladderize = TRUE, right = D$right, size = 0.15))
pdf_ <- p_full$data %>% left_join(D$map_end %>% select(node, rango_map = rango), by = "node")
pdf_$edad <- -pdf_$x
pdf_$edad_padre <- D$edad[pdf_$parent]
xlim_full <- c(-raiz * 1.02, raiz * 0.015)
ry_full <- N * radio_pie_rel
rx_full <- ry_full * (diff(xlim_full) / ancho_arbol_in) / (N / alto_arbol_in)
todos_cols <- colores_rangos(orden_rangos(c(areas, pdf_$rango_map[!is.na(pdf_$rango_map)])))

# área(s) de partida: rango más probable de la raíz
area_inicial <- strsplit(D$map_end$rango[D$map_end$node == N + 1], "")[[1]]

# cada dispersión se asigna al periodo en que está su NODO (donde
# aparece el área nueva y se dibuja el sector). Así
# cada figura solo cuenta y muestra nodos de su periodo (los nodos del presente,
# 0 Ma, solo cuentan en el Pleistoceno–Holoceno).
extra <- llegadas_faltantes(D, disp_todas)
write.csv(extra, file.path(dir_fig, "llegadas_agregadas.csv"), row.names = FALSE)
message("Llegadas agregadas (no detectadas por rama): ", nrow(extra))
disp_per <- rbind(disp_todas, extra[, names(disp_todas)]) %>% mutate(edad = edad_nodo)
en_periodo <- function(e, ini, fin) e <= ini & (e > fin | (fin <= 0 & e >= 0))

# primera dispersión registrada para cada ruta (desde -> hacia)
primera <- disp_per %>% group_by(desde, hacia) %>%
  slice_max(edad, n = 1, with_ties = FALSE) %>% ungroup()

# rutas y flechas de un intervalo
flechas_de <- function(ini, fin) {
  nuevas <- primera %>% filter(en_periodo(edad, ini, fin))
  d_k <- disp_per %>% filter(en_periodo(edad, ini, fin))
  fl <- if (!nrow(d_k)) data.frame(desde = character(), hacia = character(),
                                   peso = numeric(), nueva = logical()) else
    d_k %>% group_by(desde, hacia) %>% summarise(peso = sum(peso), .groups = "drop") %>%
      mutate(nueva = paste(desde, hacia) %in% paste(nuevas$desde, nuevas$hacia)) %>%
      filter(peso >= min_peso_flecha) %>%
      arrange(desc(nueva), desc(peso)) %>% head(if (fin <= 0) max_flechas_ultimo else max_flechas)
  list(fl = fl, nuevas = nuevas, d = d_k,
       rutas = paste(sort(unique(paste(d_k$desde, d_k$hacia))), collapse = ";"))
}

# juntar periodos seguidos con las mismas rutas de dispersión
cortes$nom1 <- cortes$nombre; cortes$nom2 <- cortes$nombre
if (juntar_periodos) {
  i <- 1
  while (i < nrow(cortes)) {
    if (flechas_de(cortes$inicio[i], cortes$fin[i])$rutas ==
        flechas_de(cortes$inicio[i + 1], cortes$fin[i + 1])$rutas) {
      cortes$fin[i] <- cortes$fin[i + 1]; cortes$nom2[i] <- cortes$nom2[i + 1]
      cortes <- cortes[-(i + 1), ]
    } else i <- i + 1
  }
}
cortes$nombre <- ifelse(cortes$nom1 == cortes$nom2, cortes$nom1,
                        paste0(cortes$nom1, "–", cortes$nom2))
message("Periodos: ", paste(cortes$nombre, collapse = " | "))
fl_cortes <- lapply(seq_len(nrow(cortes)), function(k) flechas_de(cortes$inicio[k], cortes$fin[k]))
max_peso_global <- max(c(1, unlist(lapply(fl_cortes, function(z) z$fl$peso))))

# resumen de rutas (cuándo aparece cada una por primera vez)
write.csv(primera %>% arrange(desc(edad)) %>%
            mutate(periodo = cortes$nombre[findInterval(-edad, -c(cortes$inicio, 0),
                                                        rightmost.closed = TRUE)]) %>%
            select(desde, hacia, edad, periodo, nodo, pp),
          file.path(dir_fig, "primeras_dispersiones_por_ruta.csv"), row.names = FALSE)

#  borra las figuras de corridas anteriores
invisible(file.remove(list.files(dir_fig, "^Fig3_periodo_[0-9]+[ab]?\\.(png|pdf)$", full.names = TRUE)))
for (k in seq_len(nrow(cortes))) {
  ini <- cortes$inicio[k]; fin <- cortes$fin[k]
  ev  <- eventos_en(ini, fin, margen = 0)   # solo eventos de su propio periodo
  #  eventos puntuales que caen justo en el final del periodo: solo van en el siguiente
  ev  <- ev[!(ev$etq %in% eventos_solo_siguiente & abs(ev$ini - fin) < 0.01), , drop = FALSE]

  pk <- p_full
  pk$data <- pdf_
  pk$data$colr <- ifelse(pk$data$edad_padre >= fin | pk$data$node == pk$data$parent,
                         todos_cols[pk$data$rango_map], "grey87")
  pk$data$colr[is.na(pk$data$colr)] <- "grey60"
  pk <- pk + aes(color = colr) + scale_color_identity()
  #  franjas de eventos detrás del árbol, líneas de eventos enfrente
  capas_ev <- lineas_eventos(ev)
  n_ev <- length(capas_ev)
  pk$layers <- c(list(annotate("rect", xmin = -ini, xmax = -fin, ymin = 0.5, ymax = N + 0.5,
                               fill = "#FFF4CC"), lineas_epocas(raiz)),
                 capas_ev[seq_len(max(0, n_ev - 1))], pk$layers,
                 if (n_ev) capas_ev[n_ev])

  # sectores en los nodos del periodo (los clados más grandes, sin encimarse)
  #  (primero las rutas nuevas, luego las de mayor pp)
  dk <- if (!nrow(fl_cortes[[k]]$d)) data.frame(nodo = integer()) else fl_cortes[[k]]$d %>%
    mutate(nueva = paste(desde, hacia, nodo) %in%
             paste(fl_cortes[[k]]$nuevas$desde, fl_cortes[[k]]$nuevas$hacia,
                   fl_cortes[[k]]$nuevas$nodo)) %>%
    group_by(nodo) %>% summarise(nueva = any(nueva), pp = max(pp), .groups = "drop") %>%
    arrange(desc(nueva), desc(pp)) %>% head(max_pies_disp)
  oblig <- dk$nodo
  cand <- pdf_ %>% filter(!isTip, edad <= ini, edad >= fin, !node %in% oblig) %>%
    mutate(prioridad = D$n_puntas[node]) %>% select(node, x, y, prioridad)
  ob <- pdf_ %>% filter(node %in% oblig) %>% transmute(node, x, y, prioridad = Inf)
  sel <- elegir_sin_encimar(rbind(ob, cand), rx_full, ry_full,
                            max_pies_panel + nrow(ob), forzar = ob$node)
  pies <- pies_end_all %>% filter(node %in% sel) %>%
    left_join(pdf_ %>% select(node, x, y), by = "node") %>% rename(id = node)
  poly <- pie_poligonos(pies, rx_full, ry_full)
  if (!is.null(poly))
    pk <- pk + geom_polygon(data = poly, aes(x, y, group = grupo, fill = rango),
                            color = "grey15", linewidth = 0.1, inherit.aes = FALSE)

  # ramas donde aparece por primera vez una ruta de dispersión
  nv <- fl_cortes[[k]]$nuevas
  if (nrow(nv)) {
    mk <- nv %>% mutate(txt = paste0(desde, "→", hacia)) %>% group_by(nodo) %>%
      summarise(edad = edad[1], ep = edad_padre[1], txt = paste(txt, collapse = " "),
                .groups = "drop") %>%
      left_join(pdf_ %>% select(nodo = node, y), by = "nodo") %>%
      #  marca sobre la rama, justo antes del nodo (dentro del periodo)
      mutate(x = -pmin(ep, edad + 1.6 * rx_full, ini))
    pk <- pk +
      geom_point(data = mk, aes(x, y), shape = 21, fill = col_nueva, color = "white",
                 size = 1.9, stroke = 0.3, inherit.aes = FALSE) +
      geom_label(data = mk, aes(x, y, label = txt), size = 2.1, color = col_nueva,
                 fill = alpha("white", 0.85), label.size = 0, fontface = "bold",
                 label.padding = unit(0.05, "lines"), nudge_y = N * 0.022,
                 inherit.aes = FALSE)
  }

  rangos_k <- orden_rangos(c(areas, poly$rango,
                             pdf_$rango_map[pdf_$edad_padre >= fin & !is.na(pdf_$rango_map)]))
  pk <- pk + scale_fill_manual(values = colores_rangos(rangos_k), guide = "none") +
    coord_cartesian(xlim = xlim_full, ylim = c(0.5, N + 0.5), expand = FALSE, clip = "off") +
    theme_tree()

  # mapa: se iluminan las áreas conforme son colonizadas
  colon_fin <- union(area_inicial, disp_per$hacia[disp_per$edad > fin | fin <= 0])
  alfa <- setNames(as.numeric(areas %in% colon_fin) * 0.9, areas)
  nota <- if (nrow(fl_cortes[[k]]$fl)) nota_flechas else NULL
  if (k == 1) {
    oc <- ocupacion(D, ini, fin)
    a1 <- names(which.max(oc))
    et <- sprintf("%s %d %%", nombres_area[a1], round(100 * oc[a1]))
    t1 <- if (nrow(disp_per)) max(disp_per$edad) else NA
    if (!is.na(t1)) et <- paste0(et, sprintf("\núnica área: %s–%s Ma", fmt(raiz), fmt(t1)))
    et <- setNames(et, a1)
    nota <- paste(c(sprintf("%% probabilidad posterior del área %s", tolower(nombres_area[a1])), nota), collapse = "\n")
  } else et <- NULL
  mp_k <- NULL
  if (mapas_paleo)
    mp_k <- tryCatch(mapa_paleo(mp, if (k == 1 && primer_mapa_raiz) raiz else (ini + fin) / 2),
                     error = function(e) {
      message("  Mapa paleogeográfico no disponible (", conditionMessage(e),
              "); se usa el mapa actual."); NULL })
  if (!is.null(mp_k) && mp_k$edad > 0)
    nota <- paste(c(nota, sprintf("Paleogeografía a %s Ma (PALEOMAP; Scotese y Wright, 2018).",
                                  mp_k$edad)), collapse = "\n")
  if (is.null(mp_k)) mp_k <- mp
  titulo_k <- sprintf("%s (%s–%s Ma)", cortes$nombre[k], fmt(ini), fmt(fin))
  fl_k <- fl_cortes[[k]]$fl
  #  Pleistoceno–Holoceno: una figura con las rutas más frecuentes y
  #  otra con las menos frecuentes (mismo árbol; misma escala de grosor)
  partes <- if (dividir_ultimo && fin <= 0 && nrow(fl_k)) list(
    list(fl = fl_k[fl_k$peso >= corte_frecuentes, ], suf = "a",
         tit = sprintf("%s: rutas más frecuentes (≥ %d dispersiones)", titulo_k, corte_frecuentes)),
    list(fl = fl_k[fl_k$peso < corte_frecuentes, ], suf = "b",
         tit = sprintf("%s: rutas menos frecuentes (< %d dispersiones)", titulo_k, corte_frecuentes))) else
    list(list(fl = fl_k, suf = "", tit = titulo_k))
  for (pt in partes) {
    mapa <- mapa_panel(mp_k, alfa, pt$fl, et, max_peso = max_peso_global,
                       nota = nota, alfa_min = 0)
    fig <- componer(pk, xlim_full, mapa, rangos_k, titulo = pt$tit, ev = ev)
    guardar(fig, sprintf("Fig3_periodo_%02d%s", k, pt$suf), ancho_fig, alto_fig)
  }
}

# ===========================================================================
#  (b) CLADOS DE LA HIPÓTESIS
# ===========================================================================
int <- (N + 1):D$nn
me  <- D$map_end
padre_de <- setNames(phy$edge[, 1], phy$edge[, 2])
ed_post <- reorder(phy, "postorder")$edge

# fracción de puntas descendientes que incluyen cada área
frac_area <- local({
  cnt <- matrix(0, D$nn, length(areas), dimnames = list(NULL, areas))
  cnt[seq_len(N), ] <- pres * 1
  for (i in seq_len(nrow(ed_post))) cnt[ed_post[i, 1], ] <- cnt[ed_post[i, 1], ] + cnt[ed_post[i, 2], ]
  cnt / D$n_puntas
})

# quita candidatos anidados en otro candidato más viejo
no_anidados <- function(nodos) {
  nodos <- nodos[order(-D$edad[nodos])]
  usados <- integer(0); out <- integer(0)
  for (n in nodos) if (!n %in% usados) { out <- c(out, n); usados <- c(usados, nodos_clado(phy, n)) }
  out
}

resolver_clado <- function(ev, k_evento) {
  kk <- ev$k %||% 1
  tomar <- function(v, que) {
    kk2 <- kk[kk <= length(v)]
    if (!length(kk2)) stop("no hay ", max(kk), " ", que)
    if (length(kk2) < length(kk)) message("  solo hay ", length(v), " ", que)
    v[kk2]
  }
  if (!is.null(ev$nodo)) return(as.integer(ev$nodo))
  if (!is.null(ev$puntas)) {
    falt <- setdiff(ev$puntas, phy$tip.label)
    if (length(falt)) stop("puntas no encontradas: ", paste(falt, collapse = ", "))
    return(getMRCA(phy, ev$puntas))
  }
  if (!is.null(ev$paises)) {
    m <- vapply(ev$paises, function(p) grepl(paste0("(^|_)", p, "(_|$)"), phy$tip.label,
                                               ignore.case = TRUE), logical(N))
    m <- matrix(m, nrow = N)
    cnt <- matrix(0, D$nn, ncol(m) + 1)
    cnt[seq_len(N), ] <- cbind(m, rowSums(m) > 0) * 1
    for (i in seq_len(nrow(ed_post))) cnt[ed_post[i, 1], ] <- cnt[ed_post[i, 1], ] + cnt[ed_post[i, 2], ]
    todos <- rowSums(cnt[int, seq_len(ncol(m)), drop = FALSE] > 0) == ncol(m)
    frac  <- cnt[int, ncol(m) + 1] / D$n_puntas[int]
    ok <- todos & frac >= (ev$min_frac %||% 0.6) & D$edad[int] <= (ev$edad_max %||% 10) &
      D$n_puntas[int] >= 4
    cand <- data.frame(node = int[ok], edad = round(D$edad[int[ok]], 2),
                       n_puntas = D$n_puntas[int[ok]], frac_paises = round(frac[ok], 2))
    cand <- cand[order(-cand$n_puntas, -cand$edad), ]
    if (nrow(cand)) {
      cand$punta_1 <- vapply(cand$node, function(n) extract.clade(phy, n)$tip.label[1], "")
      write.csv(cand, file.path(dir_fig, sprintf("candidatos_paises_%02d.csv", k_evento)),
                row.names = FALSE)
    }
    return(tomar(cand$node, paste("clado(s) con puntas de", paste(ev$paises, collapse = ", "))))
  }
  if (isTRUE(ev$antillas)) {
    r <- me$rango[match(int, me$node)]; pp <- me$pp[match(int, me$node)]
    ok <- int[!is.na(r) & r == "C" & pp >= 0.5 & D$n_puntas[int] >= (ev$min_puntas %||% 10)]
    ok <- ok[vapply(ok, function(n) {
      d <- disp_todas[disp_todas$nodo %in% nodos_clado(phy, n) & disp_todas$desde == "C" &
                        disp_todas$edad > (ev$antes_de %||% 3), ]
      sum(d$peso[d$hacia %in% c("D", "E", "F")]) >= 1 && sum(d$peso[d$hacia %in% c("A", "B")]) >= 1
    }, TRUE)]
    ok <- no_anidados(ok)
    return(tomar(ok, "clado(s) antillanos con dispersión a ambos continentes"))
  }
  if (!is.null(ev$area)) {
    ok <- int[D$pa_end[int, ev$area] > 0.5 & D$n_puntas[int] >= (ev$min_puntas %||% 5) &
                frac_area[int, ev$area] >= (ev$min_frac %||% 0.5)]
    if (!is.null(ev$desde)) {
      rp <- me$rango[match(padre_de[as.character(ok)], me$node)]
      ok <- ok[!is.na(rp) & grepl(ev$desde, rp, fixed = TRUE)]
    }
    ok <- no_anidados(ok)
    return(tomar(ok, paste("clado(s) con ancestro en", ev$area)))
  }
  stop("cada clado necesita 'nodo', 'puntas', 'paises', 'antillas' o 'area'.")
}

# --- panel de un subárbol (sin nombres de secuencias) -------------------------
panel_clado <- function(nodo, xlim, e_padre_max, ev_cl, alto_in) {
  sub <- extract.clade(phy, nodo)
  ns <- Ntip(sub)
  orig <- c(match(sub$tip.label, phy$tip.label),
            vapply(prop.part(sub), function(ix) getMRCA(phy, sub$tip.label[ix]), 1L))
  e_nodo <- D$edad[nodo]
  padre_nodo <- phy$edge[phy$edge[, 2] == nodo, 1]
  e_padre <- if (length(padre_nodo)) D$edad[padre_nodo] else e_nodo + raiz * 0.03

  ps <- revts(ggtree(sub, ladderize = TRUE, right = D$right, size = 0.3, color = "grey15"))
  sd <- ps$data
  sd$orig <- orig[sd$node]
  sd$x <- -D$edad[sd$orig]
  sd$x_padre <- sd$x[match(sd$parent, sd$node)]
  sd$x_padre[sd$node == sd$parent] <- -e_padre
  ps$data <- sd

  detalle <- ns <= max_puntas_detalle
  w_col <- diff(xlim) * 0.016
  x_col <- e_padre_max * 0.008 + (seq_along(areas) - 1) * w_col
  hh <- max(0.8, 0.17 * (ns + 2) / alto_in)            # alto del encabezado A–F (~0.17 in)
  ylim <- c(0.4, ns + 0.75 + hh)
  ry <- max(0.28, ns * 0.011)
  rx <- ry * (diff(xlim) / ancho_arbol_in) / (diff(ylim) / alto_in)

  internos <- sd %>% filter(!isTip)
  sel <- if (detalle) internos$node else
    elegir_sin_encimar(internos %>% transmute(node, x, y, prioridad = D$n_puntas[orig]),
                       rx, ry, max_pies_panel)
  pies <- pies_end_all %>% inner_join(sd %>% filter(node %in% sel) %>% select(orig, id = node, x, y),
                                      by = c("node" = "orig"))
  poly <- pie_poligonos(pies, rx, ry)
  rangos <- c(areas, poly$rango)
  poly_h <- NULL
  if (detalle) {
    hs <- pies_start_all %>% inner_join(sd %>% select(orig, id = node, x = x_padre, y),
                                        by = c("node" = "orig"))
    poly_h <- pie_poligonos(hs, rx * 0.62, ry * 0.62)
    rangos <- c(rangos, poly_h$rango)
  }
  pt <- sd %>% filter(isTip)
  mt <- do.call(rbind, lapply(seq_along(areas), function(i)
    data.frame(x = x_col[i], y = pt$y, valor = ifelse(pres[pt$orig, i], areas[i], "vacío"))))
  cab <- data.frame(x = x_col, y = ns + 0.6 + hh / 2, a = areas)

  y_n <- sd$y[sd$node == sd$parent]
  ps$layers <- c(list(lineas_epocas(raiz)), lineas_eventos(ev_cl), ps$layers)
  ps <- ps + annotate("segment", x = -e_padre, xend = -e_nodo, y = y_n, yend = y_n,
                      linewidth = 0.3, color = "grey15")
  if (!is.null(poly_h))
    ps <- ps + geom_polygon(data = poly_h, aes(x, y, group = grupo, fill = rango),
                            color = "grey25", linewidth = 0.08, inherit.aes = FALSE)
  rangos <- orden_rangos(rangos)
  ps <- ps +
    geom_polygon(data = poly, aes(x, y, group = grupo, fill = rango),
                 color = "grey15", linewidth = 0.12, inherit.aes = FALSE) +
    geom_tile(data = mt, aes(x = x, y = y, fill = valor), width = w_col * 0.88,
              height = 0.8, color = "grey60", linewidth = 0.05, inherit.aes = FALSE) +
    geom_tile(data = cab, aes(x = x, y = y, fill = a), width = w_col * 0.88,
              height = hh, inherit.aes = FALSE) +
    geom_text(data = cab, aes(x = x, y = y, label = a), color = "white", fontface = "bold",
              size = 1.9, inherit.aes = FALSE) +
    scale_fill_manual(values = c(colores_rangos(rangos), "vacío" = "white"), guide = "none") +
    coord_cartesian(xlim = xlim, ylim = ylim, expand = FALSE, clip = "off") + theme_tree()
  list(p = ps, rangos = rangos, ns = ns, tips = pt$orig, e_nodo = e_nodo, e_padre = e_padre,
       sub = sub)
}

usados <- data.frame()
n_fig <- 0
for (k in seq_along(clados)) {
  ev_c <- clados[[k]]
  nodos <- tryCatch(resolver_clado(ev_c, k), error = function(e) {
    message("Clado ", k, " omitido: ", conditionMessage(e)); integer(0) })
  if (!length(nodos)) next
  n_fig <- n_fig + 1

  e_padres <- vapply(nodos, function(n) {
    pa <- phy$edge[phy$edge[, 2] == n, 1]
    if (length(pa)) D$edad[pa] else D$edad[n] + raiz * 0.03 }, 0)
  e_max <- max(e_padres)
  xlim <- c(-e_max * 1.02, e_max * 0.115)          # a la derecha solo la matriz A–F
  ev_cl <- eventos_en(e_max, 0, margen = 0)
  ns_v <- vapply(nodos, function(n) Ntip(extract.clade(phy, n)), 0L)
  alto_tot <- alto_arbol_in
  paneles <- lapply(seq_along(nodos), function(i)
    panel_clado(nodos[i], xlim, e_max, ev_cl, alto_tot * (ns_v[i] + 1.6) / sum(ns_v + 1.6)))
  arbol <- if (length(paneles) == 1) paneles[[1]]$p else
    wrap_plots(lapply(paneles, `[[`, "p"), ncol = 1, heights = ns_v + 1.6)
  rangos_k <- orden_rangos(unlist(lapply(paneles, `[[`, "rangos")))

  # mapa: áreas de los terminales iluminadas + dispersiones dentro del/los clado(s)
  d_cl <- disp_todas[disp_todas$nodo %in% unlist(lapply(nodos, function(n) nodos_clado(phy, n))), ]
  tips_o <- unlist(lapply(paneles, `[[`, "tips"))
  presentes <- colSums(pres[tips_o, , drop = FALSE]) > 0
  fl <- resumir_flechas(d_cl, min_peso_flecha, max_flechas_clado)
  mapa <- mapa_panel(mp, setNames(as.numeric(presentes) * 0.9, areas), fl, alfa_min = 0,
                     nota = if (nrow(fl)) nota_flechas else NULL)

  # título: época(s) y edades de las dispersiones
  if (nrow(d_cl)) { t1 <- max(d_cl$edad); t2 <- min(d_cl$edad) } else {
    t1 <- max(D$edad[nodos]); t2 <- 0 }
  titulo <- if (abs(t1 - t2) < 0.05) sprintf("%s (%s Ma)", epoca_de(t1), fmt(t1)) else
    sprintf("%s (%s–%s Ma)", nombre_intervalo(t1, t2), fmt(t1), fmt(t2))

  fig <- componer(arbol, xlim, mapa, rangos_k, titulo = titulo, ev = ev_cl)
  guardar(fig, sprintf("Fig4_clado_%02d", n_fig), ancho_fig, alto_fig)

  criterio <- if (!is.null(ev_c$paises)) paste("países:", paste(ev_c$paises, collapse = ", ")) else
    if (isTRUE(ev_c$antillas)) "antillas" else if (!is.null(ev_c$area))
      paste0("área ", ev_c$area, if (!is.null(ev_c$desde)) paste0(" desde ", ev_c$desde)) else "manual"
  for (i in seq_along(nodos)) {
    me_n <- me[me$node == nodos[i], ]; sb <- paneles[[i]]$sub
    usados <- rbind(usados, data.frame(figura = n_fig, criterio = criterio, nodo = nodos[i],
                                       edad = round(D$edad[nodos[i]], 2), n_puntas = Ntip(sb),
                                       rango = me_n$rango, pp = round(me_n$pp, 2),
                                       dispersiones = paste(sprintf("%s→%s (%.0f)", fl$desde, fl$hacia,
                                                                    fl$peso), collapse = "; "),
                                       punta_1 = sb$tip.label[1], punta_2 = sb$tip.label[Ntip(sb)]))
  }
}
write.csv(usados, file.path(dir_fig, "clados_usados.csv"), row.names = FALSE)
message("Listo. Revisa clados_usados.csv para comprobar/editar los clados.")
