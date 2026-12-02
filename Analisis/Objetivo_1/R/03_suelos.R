source(file.path("Analisis", "00_comun", "setup.R"))
source(file.path("Analisis", "00_comun", "cargar.R"))

requerir_paquetes(c("data.table", "ggplot2", "patchwork"))
mensaje_inicio("Objetivo 1 - propiedades fisicoquimicas")

variables_suelo <- c(
  "Arena (%)", "Limo (%)", "Arcilla (%)", "pH (1:1)", "Al (cmol(+)/kg)",
  "CO (%)", "CIC (cmol(+)/kg)", "CICE (cmol(+)/kg)", "SAI (%)",
  "P disponible (mg/kg)", "Ca (cmol(+)/kg)", "Mg (cmol(+)/kg)",
  "K (cmol(+)/kg)", "Na (cmol(+)/kg)", "BT (cmol(+)/kg)", "SB (%)"
)

suelos_largo <- data.table::melt(
  suelos,
  id.vars = c("ParcelaUID", "Cobertura"),
  measure.vars = variables_suelo,
  variable.name = "Variable", value.name = "Valor"
)

resumen_suelos <- suelos_largo[, .(
  n_parcelas = .N,
  Media = mean(Valor),
  DE = stats::sd(Valor),
  Minimo = min(Valor),
  Maximo = max(Valor)
), by = .(Variable, Cobertura)]

pruebas_suelo <- suelos_largo[, {
  z <- prueba_f_exacta(Valor, Cobertura)
  .(F = z$F, R2 = z$R2, p = z$p, n_asignaciones = z$n_asignaciones)
}, by = Variable]
pruebas_suelo[, Familia := ifelse(
  Variable %in% c("pH (1:1)", "BT (cmol(+)/kg)"),
  "Principal_pH_BT", "Exploratoria_otras"
)]
pruebas_suelo[Familia == "Principal_pH_BT",
              p_ajustada := stats::p.adjust(p, method = "holm")]
pruebas_suelo[Familia == "Exploratoria_otras",
              p_ajustada := stats::p.adjust(p, method = "BH")]

# PCA ambiental descriptiva. Una variable representa cada dimensión edáfica
# relevante y se excluyen sumas/porcentajes derivados que duplican información.
pca_datos <- data.frame(
  pH = suelos[["pH (1:1)"]],
  Acidez = suelos[["Al (cmol(+)/kg)"]],
  CO = suelos[["CO (%)"]],
  CIC = suelos[["CIC (cmol(+)/kg)"]],
  log10_P = log10(suelos[["P disponible (mg/kg)"]]),
  BT = suelos[["BT (cmol(+)/kg)"]],
  row.names = suelos$ParcelaUID
)
pca <- stats::prcomp(pca_datos, center = TRUE, scale. = TRUE)
var_exp <- 100 * pca$sdev^2 / sum(pca$sdev^2)

# Contraste multivariado global de las seis variables del PCA. Al emplear
# distancia euclidiana sobre la matriz estandarizada, el pseudo-F equivale a
# particionar la inercia multivariada entre y dentro de coberturas. Se evalúan
# exhaustivamente las 1.680 asignaciones posibles de tres parcelas por grupo.
pca_estandar <- scale(pca_datos)
estadistico_multivariado <- function(y, grupo) {
  grupo <- factor(grupo, levels = c("Bosque", "Cacao", "Caucho"))
  centro_total <- colMeans(y)
  ss_total <- sum(sweep(y, 2, centro_total, "-")^2)
  ss_dentro <- sum(vapply(levels(grupo), function(g) {
    yg <- y[grupo == g, , drop = FALSE]
    sum(sweep(yg, 2, colMeans(yg), "-")^2)
  }, numeric(1)))
  ss_entre <- ss_total - ss_dentro
  gl_entre <- nlevels(grupo) - 1L
  gl_dentro <- nrow(y) - nlevels(grupo)
  c(F = (ss_entre / gl_entre) / (ss_dentro / gl_dentro),
    R2 = ss_entre / ss_total)
}

perms_suelo <- asignaciones_3x3()
multi_obs <- estadistico_multivariado(pca_estandar, suelos$Cobertura)
multi_perm <- apply(perms_suelo, 1, function(g) {
  estadistico_multivariado(pca_estandar, g)["F"]
})
prueba_multivariada <- data.table::data.table(
  Contraste = "Cobertura",
  Distancia = "Euclidiana sobre variables estandarizadas",
  pseudo_F = unname(multi_obs["F"]),
  R2 = unname(multi_obs["R2"]),
  p_exacto = sum(multi_perm >= multi_obs["F"] - sqrt(.Machine$double.eps)) /
    nrow(perms_suelo),
  n_asignaciones = nrow(perms_suelo)
)

# Diagnóstico de dispersión multivariada: distancia de cada parcela al
# centroide de su cobertura, con el mismo esquema exhaustivo de permutaciones.
estadistico_dispersion <- function(y, grupo) {
  grupo <- factor(grupo, levels = c("Bosque", "Cacao", "Caucho"))
  distancias <- numeric(nrow(y))
  for (g in levels(grupo)) {
    idx <- which(grupo == g)
    centro <- colMeans(y[idx, , drop = FALSE])
    distancias[idx] <- sqrt(rowSums(sweep(y[idx, , drop = FALSE], 2, centro, "-")^2))
  }
  estadistico_f(distancias, grupo)
}
disp_obs <- estadistico_dispersion(pca_estandar, suelos$Cobertura)
disp_perm <- apply(perms_suelo, 1, function(g) estadistico_dispersion(pca_estandar, g))
prueba_dispersion <- data.table::data.table(
  Contraste = "Dispersión entre coberturas",
  F = disp_obs,
  p_exacto = sum(disp_perm >= disp_obs - sqrt(.Machine$double.eps)) /
    nrow(perms_suelo),
  n_asignaciones = nrow(perms_suelo)
)

# Diagnóstico del post hoc. Una comparación exacta de 3 vs. 3 parcelas solo
# dispone de 20 asignaciones; al ser bilateral, su p mínimo es 0,10. Se guardan
# también los resultados paramétricos de Tukey como contraste de sensibilidad,
# pero no se usan para asignar letras en la figura principal.
comparacion_exacta_3x3 <- function(y, grupo, a, b) {
  idx <- which(grupo %in% c(a, b))
  yy <- y[idx]
  gg <- droplevels(factor(grupo[idx], levels = c(a, b)))
  obs <- abs(mean(yy[gg == a]) - mean(yy[gg == b]))
  asignaciones <- combn(seq_along(yy), 3, simplify = FALSE)
  estadisticos <- vapply(asignaciones, function(i) {
    abs(mean(yy[i]) - mean(yy[-i]))
  }, numeric(1))
  data.table::data.table(
    Cobertura_1 = a, Cobertura_2 = b,
    Diferencia_medias = mean(yy[gg == a]) - mean(yy[gg == b]),
    p_exacto = sum(estadisticos >= obs - sqrt(.Machine$double.eps)) /
      length(estadisticos),
    n_asignaciones = length(estadisticos)
  )
}

pares_cobertura <- list(c("Bosque", "Cacao"), c("Bosque", "Caucho"),
                        c("Cacao", "Caucho"))
variables_figura <- c("pH (1:1)", "Al (cmol(+)/kg)", "CO (%)",
                      "CIC (cmol(+)/kg)", "P disponible (mg/kg)",
                      "BT (cmol(+)/kg)")
posthoc_exacto <- data.table::rbindlist(lapply(variables_figura, function(v) {
  data.table::rbindlist(lapply(pares_cobertura, function(par) {
    z <- comparacion_exacta_3x3(suelos[[v]], suelos$Cobertura, par[1], par[2])
    z[, Variable := v]
    z
  }))
}))
posthoc_exacto[, p_holm_variable := stats::p.adjust(p_exacto, method = "holm"),
                by = Variable]

posthoc_tukey <- data.table::rbindlist(lapply(variables_figura, function(v) {
  ajuste <- stats::aov(suelos[[v]] ~ suelos$Cobertura)
  tk <- as.data.frame(stats::TukeyHSD(ajuste)$`suelos$Cobertura`)
  data.table::data.table(
    Variable = v,
    Comparacion = rownames(tk),
    Diferencia = tk$diff,
    IC95_inferior = tk$lwr,
    IC95_superior = tk$upr,
    p_Tukey = tk$`p adj`
  )
}))

scores <- data.table::data.table(
  ParcelaUID = rownames(pca$x),
  PC1 = pca$x[, 1], PC2 = pca$x[, 2]
)
scores <- merge(scores, suelos[, .(ParcelaUID, Cobertura)], by = "ParcelaUID")
cargas <- data.table::data.table(
  Variable = rownames(pca$rotation),
  PC1 = pca$rotation[, 1], PC2 = pca$rotation[, 2]
)
factor_flecha <- 0.75 * min(
  diff(range(scores$PC1)) / diff(range(cargas$PC1)),
  diff(range(scores$PC2)) / diff(range(cargas$PC2))
)
cargas[, `:=`(PC1_graf = PC1 * factor_flecha, PC2_graf = PC2 * factor_flecha)]

# Diagnóstico de influencia: se omite una parcela por vez, se reajusta el PCA
# y se alinean sus dos primeras cargas con la solución completa mediante una
# rotación ortogonal. No constituye una validación independiente.
cargas_completas <- pca$rotation[, 1:2, drop = FALSE]
diagnostico_loo <- data.table::rbindlist(lapply(seq_len(nrow(pca_datos)), function(i) {
  ajuste <- stats::prcomp(pca_datos[-i, , drop = FALSE], center = TRUE, scale. = TRUE)
  cargas_i <- ajuste$rotation[, 1:2, drop = FALSE]
  sv <- svd(crossprod(cargas_i, cargas_completas))
  cargas_alineadas <- cargas_i %*% sv$u %*% t(sv$v)
  congruencia <- vapply(1:2, function(j) {
    sum(cargas_alineadas[, j] * cargas_completas[, j]) /
      sqrt(sum(cargas_alineadas[, j]^2) * sum(cargas_completas[, j]^2))
  }, numeric(1))
  var_i <- 100 * ajuste$sdev^2 / sum(ajuste$sdev^2)
  data.table::data.table(
    Parcela_omitida = rownames(pca_datos)[i],
    Congruencia_PC1 = congruencia[1],
    Congruencia_PC2 = congruencia[2],
    RMSD_cargas = sqrt(mean((cargas_alineadas - cargas_completas)^2)),
    Varianza_PC1_PC2 = sum(var_i[1:2])
  )
}))

graf_pca <- ggplot2::ggplot(scores, ggplot2::aes(PC1, PC2, colour = Cobertura)) +
  ggplot2::geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
  ggplot2::geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.3) +
  ggplot2::geom_point(size = 2.8) +
  ggplot2::geom_text(ggplot2::aes(label = ParcelaUID), size = 2.5,
                     nudge_y = 0.08, show.legend = FALSE) +
  ggplot2::geom_segment(
    data = cargas,
    ggplot2::aes(x = 0, y = 0, xend = PC1_graf, yend = PC2_graf),
    inherit.aes = FALSE, arrow = grid::arrow(length = grid::unit(0.13, "cm")),
    colour = "grey35", linewidth = 0.4
  ) +
  ggplot2::geom_text(
    data = cargas, ggplot2::aes(PC1_graf, PC2_graf, label = Variable),
    inherit.aes = FALSE, size = 2.5, colour = "grey20", vjust = -0.5
  ) +
  ggplot2::scale_colour_manual(values = PALETA_COBERTURA) +
  ggplot2::labs(
    x = sprintf("PC1 (%.1f %%)", var_exp[1]),
    y = sprintf("PC2 (%.1f %%)", var_exp[2])
  ) +
  tema_tesis(9)

principales <- suelos_largo[Variable %in% c("pH (1:1)", "BT (cmol(+)/kg)")]
principales[, Etiqueta := factor(
  Variable,
  levels = c("pH (1:1)", "BT (cmol(+)/kg)"),
  labels = c("pH", "Bases totales (cmol(+)/kg)")
)]
graf_principales <- ggplot2::ggplot(
  principales, ggplot2::aes(Cobertura, Valor, colour = Cobertura)
) +
  ggplot2::geom_point(size = 2.4,
                      position = ggplot2::position_jitter(width = 0.06, height = 0)) +
  ggplot2::stat_summary(fun = mean, geom = "crossbar", colour = "black",
                        width = 0.45, linewidth = 0.45) +
  ggplot2::stat_summary(fun.data = ggplot2::mean_sdl, fun.args = list(mult = 1),
                        geom = "errorbar", colour = "black", width = 0.15,
                        linewidth = 0.35) +
  ggplot2::facet_wrap(~ Etiqueta, scales = "free_y", ncol = 1) +
  ggplot2::scale_colour_manual(values = PALETA_COBERTURA) +
  ggplot2::labs(x = NULL, y = NULL) +
  tema_tesis(9) +
  ggplot2::theme(legend.position = "none", axis.text.x = ggplot2::element_text(angle = 25, hjust = 1))

graf_suelos <- graf_pca + graf_principales +
  patchwork::plot_layout(widths = c(1.55, 1), guides = "collect") +
  patchwork::plot_annotation(tag_levels = "A") &
  ggplot2::theme(legend.position = "bottom")
guardar_figura(graf_suelos, "O1_F04_propiedades_fisicoquimicas", ancho = 22, alto = 13)

# Figura principal de seis propiedades, con el valor p global exacto de cada
# contraste. No se agregan letras post hoc porque el diseño 3 vs. 3 no permite
# alcanzar p < 0,05 mediante una prueba bilateral exacta por parejas.
figura_suelos <- data.table::copy(suelos_largo[Variable %in% variables_figura])
etiquetas_figura <- c(
  "pH (1:1)" = "pH",
  "Al (cmol(+)/kg)" = "Acidez intercambiable (cmol(+)/kg)",
  "CO (%)" = "Carbono org\\u00e1nico (%)",
  "CIC (cmol(+)/kg)" = "CIC (cmol(+)/kg)",
  "P disponible (mg/kg)" = "P disponible (mg/kg)",
  "BT (cmol(+)/kg)" = "Bases totales (cmol(+)/kg)"
)
figura_suelos[, Etiqueta := factor(etiquetas_figura[as.character(Variable)],
                                   levels = unname(etiquetas_figura))]
anotaciones_p <- merge(
  figura_suelos[, .(y = max(Valor), rango = diff(range(Valor))), by = .(Variable, Etiqueta)],
  pruebas_suelo[, .(Variable, p)], by = "Variable", all.x = TRUE
)
anotaciones_p[, `:=`(
  Cobertura = factor("Bosque", levels = levels(suelos$Cobertura)),
  y = y + ifelse(rango > 0, 0.10 * rango, 0.10),
  etiqueta_p = ifelse(p < 0.001, "p global < 0,001",
                      sub("\\.", ",", sprintf("p global = %.4f", p)))
)]

graf_seis_suelos <- ggplot2::ggplot(
  figura_suelos, ggplot2::aes(Cobertura, Valor, colour = Cobertura)
) +
  ggplot2::geom_point(size = 2.4,
                      position = ggplot2::position_jitter(width = 0.06, height = 0)) +
  ggplot2::stat_summary(fun = mean, geom = "crossbar", colour = "black",
                        width = 0.45, linewidth = 0.45) +
  ggplot2::stat_summary(fun.data = ggplot2::mean_sdl, fun.args = list(mult = 1),
                        geom = "errorbar", colour = "black", width = 0.15,
                        linewidth = 0.35) +
  ggplot2::geom_text(
    data = anotaciones_p,
    ggplot2::aes(Cobertura, y, label = etiqueta_p),
    inherit.aes = FALSE, hjust = 0, vjust = 0, size = 2.8, colour = "black"
  ) +
  ggplot2::facet_wrap(~ Etiqueta, scales = "free_y", ncol = 3) +
  ggplot2::scale_colour_manual(values = PALETA_COBERTURA) +
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.22))) +
  ggplot2::labs(x = NULL, y = NULL) +
  tema_tesis(10) +
  ggplot2::theme(legend.position = "none",
                 axis.text.x = ggplot2::element_text(angle = 25, hjust = 1))
guardar_figura(graf_seis_suelos, "O1_Tesis_F07_suelos_variables", ancho = 22, alto = 14)

# En los datos maestros se conserva el encabezado recibido para mantener su
# trazabilidad. Todas las salidas interpretativas usan la magnitud realmente
# determinada: acidez intercambiable conjunta (H+ + Al3+).
rotular_acidez <- function(x) {
  y <- data.table::copy(x)
  if ("Variable" %in% names(y)) {
    y[Variable == "Al (cmol(+)/kg)",
      Variable := "Acidez intercambiable (cmol(+)/kg)"]
  }
  if ("Al (cmol(+)/kg)" %in% names(y)) {
    data.table::setnames(y, "Al (cmol(+)/kg)",
                         "Acidez intercambiable (cmol(+)/kg)")
  }
  y
}

suelos_salida <- rotular_acidez(
  suelos[, c("ParcelaUID", "Cobertura", variables_suelo), with = FALSE]
)
resumen_salida <- rotular_acidez(resumen_suelos)
pruebas_salida <- rotular_acidez(pruebas_suelo)
posthoc_exacto_salida <- rotular_acidez(posthoc_exacto)
posthoc_tukey_salida <- rotular_acidez(posthoc_tukey)

guardar_tabla(suelos_salida, "O1_suelos_valores_parcela")
guardar_tabla(resumen_salida, "O1_suelos_resumen_cobertura")
guardar_tabla(pruebas_salida, "O1_suelos_pruebas_exactas")
guardar_tabla(scores, "O1_suelos_PCA_scores")
guardar_tabla(cargas, "O1_suelos_PCA_cargas")
guardar_tabla(diagnostico_loo, "O1_suelos_PCA_influencia_LOO")
guardar_tabla(prueba_multivariada, "O1_suelos_PERMANOVA_global")
guardar_tabla(prueba_dispersion, "O1_suelos_dispersion_global")
guardar_tabla(posthoc_exacto_salida, "O1_suelos_posthoc_exacto_diagnostico")
guardar_tabla(posthoc_tukey_salida, "O1_suelos_posthoc_Tukey_sensibilidad")
guardar_tabla(data.table::as.data.table(stats::cor(pca_datos), keep.rownames = "Variable"),
              "O1_suelos_PCA_correlaciones")
guardar_tabla(data.table::data.table(
  Eje = paste0("PC", seq_along(var_exp)), Varianza_porcentaje = var_exp
), "O1_suelos_PCA_varianza")

# Copias tabuladas y estables para el material suplementario de la tesis.
dir_anexos <- file.path(SALIDA$base, "anexos")
dir.create(dir_anexos, recursive = TRUE, showWarnings = FALSE)
s12 <- data.table::copy(cargas[, .(Variable, PC1, PC2)])
s12[, `:=`(Varianza_PC1_porcentaje=var_exp[1], Varianza_PC2_porcentaje=var_exp[2])]
data.table::fwrite(s12, file.path(dir_anexos,"Tabla_S12.tsv"),sep="\t",quote=FALSE)
data.table::fwrite(pruebas_salida, file.path(dir_anexos,"Tabla_S11.tsv"),sep="\t",quote=FALSE)
data.table::fwrite(diagnostico_loo,file.path(dir_anexos,"Tabla_S14.tsv"),sep="\t",quote=FALSE)
data.table::fwrite(data.table::as.data.table(stats::cor(pca_datos),keep.rownames="Variable"),
                   file.path(dir_anexos,"Tabla_S15.tsv"),sep="\t",quote=FALSE)

saveRDS(
  list(datos = suelos, resumen = resumen_suelos, pruebas = pruebas_suelo,
       pca = pca, scores = scores, cargas = cargas,
       diagnostico_loo = diagnostico_loo,
       prueba_multivariada = prueba_multivariada,
       prueba_dispersion = prueba_dispersion,
       posthoc_exacto = posthoc_exacto,
       posthoc_tukey = posthoc_tukey,
       parametros = list(variables_pca = names(pca_datos),
                         transformacion = "log10 solo para P disponible",
                         criterio = paste(
                           "pH, acidez intercambiable (H+ + Al3+, KCl 1 M), carbono organico, CIC, P disponible y bases totales",
                           "representan acidez activa, acidez intercambiable, carbono, retencion de cationes,",
                           "fosforo y bases. Se excluyen componentes de BT e indices derivados de estas variables."),
                         semilla = SEMILLA)),
  file.path(SALIDA$objetos, "O1_suelos_resultados.rds")
)

message("Propiedades fisicoquimicas terminadas.")
