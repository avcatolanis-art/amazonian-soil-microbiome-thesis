# Solo presentacion del SEM. Reutiliza los resultados guardados.
source("Analisis/00_comun/setup.R")
requerir_paquetes("ggplot2")
salida <- crear_salida("Objetivo_2")
VARIANTE_O2 <- Sys.getenv("O2_VARIANTE", "")
SUFIJO_O2 <- if (nzchar(VARIANTE_O2)) paste0("_", VARIANTE_O2) else ""
nombre_o2 <- function(x) paste0(x, SUFIJO_O2)
sem <- readRDS(file.path(salida$objetos,
                         paste0(nombre_o2("O2_SEM_conjunto_resultados"), ".rds")))
fmt <- function(x, digits = 3) formatC(x, digits = digits, format = "f", decimal.mark = ",")
cf_s <- coef(summary(sem$modelo_edafico))
cf_c <- coef(summary(sem$modelo_comunidad))
vs <- 100 * sem$gradiente_edafico$sdev[1]^2 / sum(sem$gradiente_edafico$sdev^2)
vc <- 100 * sem$consenso$sdev[1]^2 / sum(sem$consenso$sdev^2)
r_hongos <- cor(sem$datos$Proyeccion_ITS2, sem$datos$Composicion_conjunta)
r_bacterias <- cor(sem$datos$Proyeccion_16S, sem$datos$Composicion_conjunta)
procrustes <- readRDS(file.path(salida$objetos,
                                paste0(nombre_o2("O2_procrustes_resultados"), ".rds")))
protest <- procrustes$protest
comp <- sem$comparacion_modelos
delta_parcial <- comp$AICc[comp$Modelo == "Mediacion parcial"] -
  comp$AICc[comp$Modelo == "Ruta edafica"]
delta_directo <- comp$AICc[comp$Modelo == "Efecto directo"] -
  comp$AICc[comp$Modelo == "Ruta edafica"]
# Una sola afirmacion de independencia: C=-2*log(p), con 2 grados de libertad.
p_separacion <- sem$prueba_ruta_directa$p
fisher_c <- -2 * log(p_separacion)
p_fisher <- pchisq(fisher_c, df = 2, lower.tail = FALSE)
aj_suelo <- summary(sem$modelo_edafico)$adj.r.squared
aj_comunidad <- summary(sem$modelo_comunidad)$adj.r.squared
estadisticos <- data.frame(
  Indicador = c("Procrustes_r", "Procrustes_r_cuadrado", "Procrustes_m2", "PROTEST_p",
    "Fisher_C", "Fisher_gl", "Fisher_p", "R2_ajustado_suelo",
    "R2_ajustado_comunidad", "Delta_AICc_parcial_menos_edafico",
    "Delta_AICc_directo_menos_edafico"),
  Valor = c(protest$t0, protest$t0^2, procrustes$procrustes$ss, protest$signif,
    fisher_c, 2, p_fisher, aj_suelo, aj_comunidad, delta_parcial, delta_directo))
guardar_tabla(estadisticos, nombre_o2("O2_SEM_estadisticos_figura"), "Objetivo_2")
tinta <- "#263746"
# Triangulo conceptual: cobertura a la izquierda, suelo arriba, consenso a la derecha.
cajas <- data.frame(
  xmin = c(0.2, 3.55, 6.9, 5.75, 8.6),
  xmax = c(2.85, 6.35, 9.8, 8.05, 10.9),
  ymin = c(3.85, 6.0, 3.85, 1.4, 1.4),
  ymax = c(5.15, 7.4, 5.15, 2.5, 2.5),
  fill = c("#F3F4F5", "#E7F1E9", "#E8EFF7", "#F6EAF2", "#E8F2F8"),
  border = c("#99A4AC", "#7EA78E", "#7F9CB4", "#B083A4", "#759CB5"))
flecha <- grid::arrow(type = "closed", length = grid::unit(2.4, "mm"))
p <- ggplot2::ggplot() +
  ggplot2::geom_rect(data = cajas,
    ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
                 fill = fill, colour = border), linewidth = 0.55) +
  ggplot2::scale_fill_identity() + ggplot2::scale_colour_identity() +
  ggplot2::annotate("segment", x = 2.75, y = 5.27, xend = 3.85, yend = 5.88,
    arrow = flecha, linewidth = 0.85, colour = tinta) +
  ggplot2::annotate("segment", x = 6.05, y = 5.88, xend = 7.12, yend = 5.27,
    arrow = flecha, linewidth = 0.85, colour = tinta) +
  ggplot2::annotate("text", x = 1.525, y = 4.77, label = "Cobertura",
    fontface = "bold", size = 4.4, colour = tinta) +
  ggplot2::annotate("text", x = 1.525, y = 4.23, label = "Bosque \\u00b7 Cacao \\u00b7 Caucho",
    size = 3.5, colour = tinta) +
  ggplot2::annotate("text", x = 4.95, y = 7.03, label = "Gradiente ed\\u00e1fico",
    fontface = "bold", size = 4.4, colour = tinta) +
  ggplot2::annotate("text", x = 4.95, y = 6.43,
    label = paste0("PC1 del suelo\nR\\u00b2 ajustado = ", fmt(aj_suelo)),
    size = 3.7, lineheight = 1.1, colour = tinta) +
  ggplot2::annotate("text", x = 8.35, y = 4.77, label = "Composici\\u00f3n conjunta",
    fontface = "bold", size = 4.3, colour = tinta) +
  ggplot2::annotate("text", x = 8.35, y = 4.23,
    label = paste0("PC1 del consenso\nR\\u00b2 ajustado = ", fmt(aj_comunidad)),
    size = 3.6, lineheight = 1.1, colour = tinta) +
  ggplot2::annotate("text", x = 2.05, y = 6.5,
    label = paste0("Frente al bosque\nCacao: b = ", fmt(cf_s["CoberturaCacao", 1], 2),
      "; p = ", fmt(cf_s["CoberturaCacao", 4], 5),
      "\nCaucho: b = ", fmt(cf_s["CoberturaCaucho", 1], 2),
      "; p = ", fmt(cf_s["CoberturaCaucho", 4], 4)),
    size = 3.65, lineheight = 1.25, colour = tinta) +
  ggplot2::annotate("text", x = 7.98, y = 6.4,
    label = paste0("b = ", fmt(cf_c["Gradiente_edafico", 1]),
      "\np = ", fmt(cf_c["Gradiente_edafico", 4], 5)),
    size = 4, lineheight = 1.25, colour = tinta) +
  # Conexiones sin punta: muestran la descomposicion del mismo eje en proyecciones.
  ggplot2::annotate("segment", x = 7.95, y = 3.7, xend = 6.9, yend = 2.65,
    linetype = "dotted", linewidth = 0.65, colour = "#8998A4") +
  ggplot2::annotate("segment", x = 8.75, y = 3.7, xend = 9.75, yend = 2.65,
    linetype = "dotted", linewidth = 0.65, colour = "#8998A4") +
  ggplot2::annotate("label", x = 7.42, y = 3.15,
    label = paste0("r = ", fmt(r_hongos)), fill = "white", colour = "#8E3D76",
    linewidth = 0, size = 4, label.padding = grid::unit(0.15, "lines")) +
  ggplot2::annotate("label", x = 9.25, y = 3.15,
    label = paste0("r = ", fmt(r_bacterias)), fill = "white", colour = "#216B98",
    linewidth = 0, size = 4, label.padding = grid::unit(0.15, "lines")) +
  ggplot2::annotate("text", x = 6.9, y = 2.14,
    label = "Hongos \\u00b7 ITS2", fontface = "bold", colour = "#8E3D76", size = 4) +
  ggplot2::annotate("text", x = 6.9, y = 1.68,
    label = "Proyecci\\u00f3n sobre el consenso", colour = tinta, size = 3.25) +
  ggplot2::annotate("text", x = 9.75, y = 2.14,
    label = "Bacterias \\u00b7 16S", fontface = "bold", colour = "#216B98", size = 4) +
  ggplot2::annotate("text", x = 9.75, y = 1.68,
    label = "Proyecci\\u00f3n sobre el consenso", colour = tinta, size = 3.25) +
  ggplot2::annotate("text", x = 2.6, y = 2.8,
    label = paste0("Modelo exploratorio \\u00b7 9 parcelas\nRuta directa omitida tras comparaci\\u00f3n\n",
      "\\u0394AICc = ", fmt(delta_parcial, 2), " (parcial \\u2212 ed\\u00e1fico)\n",
      "Fisher\\u2019s C = ", fmt(fisher_c), "; gl = 2; p = ", fmt(p_fisher)),
    colour = "#596976", size = 3.55, lineheight = 1.3) +
  ggplot2::annotate("text", x = 2.6, y = 1.3,
    label = paste0("Procrustes ITS2\\u201316S (4 dimensiones)\nr = ", fmt(protest$t0),
      "; r\\u00b2 = ", fmt(protest$t0^2), "\nPROTEST: p = ",
      fmt(protest$signif, 4), " \\u00b7 9.999 permutaciones"),
    colour = tinta, size = 3.55, lineheight = 1.2) +
  ggplot2::annotate("text", x = 8.32, y = 0.85,
    label = "Mismo eje y orientaci\\u00f3n; conexiones de construcci\\u00f3n, no rutas causales.",
    colour = "#647581", size = 3.1) +
  ggplot2::coord_cartesian(xlim = c(0, 11.1), ylim = c(0.4, 7.9),
    clip = "off", expand = FALSE) +
  ggplot2::labs(title = "Cobertura, suelo y composici\\u00f3n microbiana",
    caption = paste0(
      "b: coeficiente no estandarizado. R\\u00b2 ajustados por ecuaci\\u00f3n; r\\u00b2 de Procrustes = 1 \\u2212 m\\u00b2 (no es un R\\u00b2 de regresi\\u00f3n).\n",
      "PC1 ed\\u00e1fico: ", fmt(vs, 1), "% de la variaci\\u00f3n del suelo. PC1 del consenso: ",
      fmt(vc, 1), "% de la variaci\\u00f3n del consenso Procrustes.\n",
      "PC1 ed\\u00e1fico alto: mayor pH, bases totales y P disponible; menor acidez intercambiable.\n",
      "Fisher\\u2019s C combina una sola prueba de separaci\\u00f3n; por eso ambos valores p coinciden.\n",
      "\\u0394AICc corresponde a la ecuaci\\u00f3n de composici\\u00f3n; la ecuaci\\u00f3n ed\\u00e1fica es com\\u00fan a los modelos comparados.\n",
      "r: correlaci\\u00f3n de Pearson entre la proyecci\\u00f3n de cada reino y el eje del consenso; comprobaci\\u00f3n interna.")) +
  ggplot2::theme_void(base_family = FUENTE_TESIS) +
  ggplot2::theme(plot.title = ggplot2::element_text(size = 16, face = "bold", colour = tinta),
    plot.caption = ggplot2::element_text(size = 9, hjust = 0, lineheight = 1.2, colour = "#53636F"),
    plot.margin = ggplot2::margin(16, 18, 12, 18))
guardar_figura(p, nombre_o2("Figura_O2_04_SEM_clasico_conjunto"), ancho = 25, alto = 18.5,
  objetivo = "Objetivo_2")
message("Figura principal: solo SEM, sin panel de regresiones.")
