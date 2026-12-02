source(file.path("Analisis", "Objetivo_3", "R", "00_funciones.R"))
mensaje_inicio("Objetivo 3 | figuras y tablas de sintesis")
requerir_paquetes(c("patchwork", "scales"))

base <- readRDS(file.path(SALIDA$objetos, "O3_base_matrices.rds"))
iv_obj <- readRDS(file.path(SALIDA$objetos, "O3_indval_estabilidad.rds"))
rf_obj <- readRDS(file.path(SALIDA$objetos, "O3_random_forest_shap.rds"))
perm_obj <- readRDS(file.path(SALIDA$objetos, "O3_RF_permutacion.rds"))
sub_obj <- readRDS(file.path(SALIDA$objetos, "O3_consistencia_subparcelas.rds"))
iv <- data.table::as.data.table(iv_obj$tabla)
archivo_shap_dalex <- file.path(SALIDA$objetos, "O3_SHAP_DALEX_final.rds")
shap_dalex <- if (file.exists(archivo_shap_dalex)) readRDS(archivo_shap_dalex) else NULL

archivo_ancom <- file.path(SALIDA$tablas, "O3_ANCOMBC2_res_global.tsv")
ancom_robusto <- data.table::data.table()
if (file.exists(archivo_ancom)) {
  ancom <- data.table::fread(archivo_ancom, sep = "\t", check.names = FALSE)
  ancom_robusto <- ancom[diff_robust_abn == TRUE,
                         .(Marcador, Variable = taxon, q_ANCOMBC2_global = q_val,
                           ANCOMBC2_global_robusto = TRUE)]
  guardar_tabla(ancom_robusto, "O3_Anexo_ANCOMBC2_generos_robustos", "Objetivo_3")
}

medias_cobertura <- function(x, grupo, bloque) {
  z <- data.table::rbindlist(lapply(levels(grupo), function(g) {
    data.table::data.table(
      Variable = colnames(x),
      Cobertura = g,
      Media_relativa = colMeans(x[grupo == g, , drop = FALSE])
    )
  }))
  z[, Bloque := bloque]
  z
}

grupo <- base$meta_parcela$Cobertura
medias <- data.table::rbindlist(list(
  medias_cobertura(base$ITS2$parcela, grupo, "ITS2_genero"),
  medias_cobertura(base$`16S`$parcela, grupo, "16S_genero"),
  medias_cobertura(base$funciones$FAPROTAX, grupo, "FAPROTAX"),
  medias_cobertura(base$funciones$FungalTraits, grupo, "FungalTraits")
))

medias_asociadas <- medias[
  iv[, .(Variable, Bloque, Cobertura_asociada)],
  on = .(Variable, Bloque, Cobertura = Cobertura_asociada)
][, .(Variable, Bloque, Media_cobertura_asociada = Media_relativa)]
iv <- merge(iv, medias_asociadas, by = c("Variable", "Bloque"), all.x = TRUE)

columnas_principal <- c(
  "Tipo", "Bloque", "Variable", "Cobertura_asociada", "A_especificidad",
  "B_fidelidad", "IndVal", "p_exacto", "q_BH", "LOO_concordantes",
  "LOO_total", "Estabilidad_LOO", "Prevalencia_parcelas",
  "Media_cobertura_asociada", "Respaldo"
)
tax_principal <- iv[Tipo == "Taxonomico" & Respaldo == "Candidato local", ..columnas_principal]
tax_principal[, Marcador := ifelse(Bloque == "ITS2_genero", "ITS2", "16S")]
sub_resumen <- data.table::copy(sub_obj$resumen)
columnas_sub <- c(
  "Marcador", "Bloque", "Variable", "Cobertura_asociada",
  "Subparcelas_asociadas", "Subparcelas_detectadas_asociadas",
  "Proporcion_deteccion_asociada", "Proporcion_deteccion_fuera",
  "Diferencia_deteccion", "Parcelas_asociadas_detectadas",
  "Media_proporcion_deteccion_parcela", "Min_proporcion_deteccion_parcela",
  "Mediana_proporcion_deteccion_parcela",
  "Max_aporte_una_subparcela"
)
tax_principal <- merge(
  tax_principal, sub_resumen[, ..columnas_sub],
  by = c("Marcador", "Bloque", "Variable", "Cobertura_asociada"), all.x = TRUE
)
if (nrow(ancom_robusto)) {
  tax_principal <- merge(tax_principal, ancom_robusto,
                         by = c("Marcador", "Variable"), all.x = TRUE)
}
tax_principal[is.na(ANCOMBC2_global_robusto), ANCOMBC2_global_robusto := FALSE]
fun_principal <- iv[Tipo == "Funcional" & Respaldo == "Candidato local", ..columnas_principal]
guardar_tabla(tax_principal, "O3_Tabla_principal_candidatos_taxonomicos", "Objetivo_3")
guardar_tabla(fun_principal, "O3_Tabla_principal_candidatos_funcionales", "Objetivo_3")

metricas <- merge(
  data.table::copy(rf_obj$metricas),
  perm_obj$resumen[, .(Marcador, Permutaciones,
                       p_permutacion_exactitud, p_permutacion_Brier)],
  by = "Marcador", all.x = TRUE
)
guardar_tabla(metricas, "O3_Tabla_principal_desempeno_predictivo", "Objetivo_3")

etiqueta_bloque <- c(ITS2_genero = "Hongos (ITS2)", `16S_genero` = "Bacterias (16S)",
                     FAPROTAX = "FAPROTAX", FungalTraits = "FungalTraits")

# Figura 1: candidatos taxonomicos con soporte local completo.
# Se muestran por separado la fuerza indicadora, la abundancia media en la
# cobertura asociada y la consistencia de deteccion entre subparcelas. De este
# modo, un IndVal alto no se interpreta sin considerar la detectabilidad.
fig1_dt <- data.table::copy(tax_principal)
fig1_dt[, Marcador := unname(etiqueta_bloque[Bloque])]
fig1_dt[, Abundancia_pct := 100 * Media_cobertura_asociada]
fig1_dt[, Deteccion_pct := 100 * Media_proporcion_deteccion_parcela]
orden_fig1 <- fig1_dt[order(Bloque, Cobertura_asociada, IndVal), Variable]
fig1_dt[, Variable_orden := factor(Variable, levels = unique(orden_fig1))]

p1_indval <- ggplot2::ggplot(fig1_dt,
                      ggplot2::aes(x = IndVal, y = Variable_orden,
                                   colour = Cobertura_asociada)) +
  ggplot2::geom_segment(ggplot2::aes(x = 0.60, xend = IndVal,
                                    yend = Variable_orden),
                        colour = "#D0D0D0", linewidth = 0.45) +
  ggplot2::geom_point(size = 2.7, alpha = 0.95) +
  ggplot2::facet_grid(Marcador ~ ., scales = "free_y", space = "free_y") +
  ggplot2::scale_colour_manual(values = PALETA_COBERTURA) +
  ggplot2::coord_cartesian(xlim = c(0.58, 1.02)) +
  ggplot2::labs(x = "Valor indicador (IndVal)", y = NULL,
                colour = "Cobertura asociada") +
  tema_tesis(9) +
  ggplot2::theme(legend.position = "bottom",
                 axis.text.y = ggplot2::element_text(face = "italic"))

p1_abundancia <- ggplot2::ggplot(
  fig1_dt,
  ggplot2::aes(x = Abundancia_pct, y = Variable_orden,
               colour = Cobertura_asociada)
) +
  ggplot2::geom_segment(
    ggplot2::aes(x = min(fig1_dt$Abundancia_pct) / 1.4,
                 xend = Abundancia_pct, yend = Variable_orden),
    colour = "#D0D0D0", linewidth = 0.45
  ) +
  ggplot2::geom_point(size = 2.7, alpha = 0.95) +
  ggplot2::facet_grid(Marcador ~ ., scales = "free_y", space = "free_y") +
  ggplot2::scale_x_log10(
    breaks = c(0.003, 0.03, 0.3, 3),
    labels = scales::label_number(accuracy = 0.001, decimal.mark = ",")
  ) +
  ggplot2::scale_colour_manual(values = PALETA_COBERTURA) +
  ggplot2::labs(x = "Abundancia media en la\ncobertura asociada (%)", y = NULL) +
  tema_tesis(9) +
  ggplot2::theme(
    axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
    strip.text.y = ggplot2::element_blank(), legend.position = "none"
  )

p1_deteccion <- ggplot2::ggplot(
  fig1_dt,
  ggplot2::aes(x = Deteccion_pct, y = Variable_orden,
               colour = Cobertura_asociada)
) +
  ggplot2::geom_segment(
    ggplot2::aes(x = 0, xend = Deteccion_pct, yend = Variable_orden),
    colour = "#D0D0D0", linewidth = 0.45
  ) +
  ggplot2::geom_point(size = 2.7, alpha = 0.95) +
  ggplot2::facet_grid(Marcador ~ ., scales = "free_y", space = "free_y") +
  ggplot2::scale_x_continuous(limits = c(0, 100), breaks = c(0, 50, 100),
                              labels = function(x) paste0(x, "%")) +
  ggplot2::scale_colour_manual(values = PALETA_COBERTURA) +
  ggplot2::labs(x = "Subparcelas con detecci\\u00f3n\n(media por parcela)", y = NULL) +
  tema_tesis(9) +
  ggplot2::theme(
    axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
    strip.text.y = ggplot2::element_blank(), legend.position = "none"
  )

p1 <- p1_indval + p1_abundancia + p1_deteccion +
  patchwork::plot_layout(widths = c(1.75, 1.15, 1.15), guides = "collect") &
  ggplot2::theme(legend.position = "bottom")

guardar_figura(p1, "O3_Figura_1_indicadores_taxonomicos", 20, 23,
               objetivo = "Objetivo_3")

# Figura 2A: probabilidades realmente obtenidas para cada parcela retenida.
pred <- data.table::copy(rf_obj$predicciones)
pred_long <- data.table::melt(
  pred,
  id.vars = c("Marcador", "ParcelaUID", "Observada", "Predicha"),
  measure.vars = c("Bosque", "Cacao", "Caucho"),
  variable.name = "Clase", value.name = "Probabilidad"
)
orden_plot <- base$meta_parcela$ParcelaUID
et_obs <- setNames(as.character(base$meta_parcela$Cobertura), orden_plot)
pred_long[, Parcela_etiqueta := paste0(ParcelaUID, "\n", et_obs[ParcelaUID])]
pred_long[, Parcela_etiqueta := factor(Parcela_etiqueta,
                                       levels = paste0(orden_plot, "\n", et_obs[orden_plot]))]
pred_marca <- pred_long[Clase == Predicha]
pred_marca[, Resultado := ifelse(Predicha == Observada, "Acierto", "Error")]
p2a <- ggplot2::ggplot(pred_long,
                       ggplot2::aes(x = Parcela_etiqueta, y = Clase, fill = Probabilidad)) +
  ggplot2::geom_tile(colour = "white", linewidth = 0.5) +
  ggplot2::geom_vline(xintercept = c(3.5, 6.5), colour = "#636363", linewidth = 0.35) +
  ggplot2::geom_point(
    data = pred_marca,
    ggplot2::aes(shape = Resultado),
    size = 2.4, stroke = 0.8, fill = NA, colour = "black"
  ) +
  ggplot2::facet_wrap(~Marcador, ncol = 1) +
  ggplot2::scale_fill_gradientn(colours = c("#F7FBFF", "#6BAED6", "#08306B"),
                                limits = c(0, 1)) +
  ggplot2::scale_shape_manual(values = c(Acierto = 21, Error = 4)) +
  ggplot2::labs(x = "Parcela y cobertura observada", y = "Cobertura predicha",
                fill = "Probabilidad", shape = "Clasificaci\\u00f3n") + tema_tesis(8) +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                 legend.position = "bottom")

# Figura 2B: explicaciones fuera de muestra. Se prioriza la corrida DALEX final.
if (!is.null(shap_dalex)) {
  shap_resumen <- data.table::as.data.table(shap_dalex$resumen)
  data.table::setnames(shap_resumen, "Parcelas_seleccionado", "Folds_seleccionado")
  shap_resumen[, `:=`(Metodo_SHAP = "DALEX_predict_parts", B = shap_dalex$B)]
} else {
  shap <- data.table::copy(rf_obj$shap)
  seleccion <- unique(rf_obj$seleccion[, .(Marcador, Parcela_excluida, Variable)])
  shap_completo <- merge(
    seleccion,
    shap[, .(Marcador, Parcela_excluida, Variable, SHAP, Cobertura_objetivo)],
    by = c("Marcador", "Parcela_excluida", "Variable"), all.x = TRUE
  )
  shap_completo[is.na(SHAP), SHAP := 0]
  shap_resumen <- shap_completo[, .(
    SHAP_medio = mean(SHAP),
    SHAP_abs_medio = mean(abs(SHAP)),
    Folds_seleccionado = .N
  ), by = .(Marcador, Cobertura_objetivo, Variable)]
  shap_resumen[, `:=`(Metodo_SHAP = "Permutacional_local", B = 20L)]
}
top_shap <- shap_resumen[order(-SHAP_abs_medio), head(.SD, 4),
                         by = .(Marcador, Cobertura_objetivo)]
top_shap[, Etiqueta_faceta := paste(Variable, Cobertura_objetivo, Marcador, sep = "___")]
top_shap[, Etiqueta_faceta := reorder(Etiqueta_faceta, SHAP_abs_medio)]
p2b <- ggplot2::ggplot(top_shap,
                       ggplot2::aes(x = SHAP_abs_medio, y = Etiqueta_faceta,
                                    colour = Cobertura_objetivo)) +
  ggplot2::geom_segment(ggplot2::aes(x = 0, xend = SHAP_abs_medio,
                                    yend = Etiqueta_faceta),
                        colour = "#D0D0D0", linewidth = 0.45) +
  ggplot2::geom_point(ggplot2::aes(size = Folds_seleccionado)) +
  ggplot2::facet_wrap(ggplot2::vars(Cobertura_objetivo, Marcador),
                      ncol = 2, scales = "free_y") +
  ggplot2::scale_colour_manual(values = PALETA_COBERTURA) +
  ggplot2::scale_size_continuous(range = c(2.2, 4.5), breaks = 1:3) +
  ggplot2::scale_y_discrete(labels = function(x) sub("___.*$", "", x)) +
  ggplot2::labs(x = "Contribuci\\u00f3n media absoluta a la probabilidad observada (|SHAP|)", y = NULL,
                size = "Parcelas con selecci\\u00f3n") +
  ggplot2::guides(colour = "none", size = ggplot2::guide_legend(title = "Parcelas con selecci\\u00f3n (de 3)")) +
  tema_tesis(8) +
  ggplot2::theme(legend.position = "bottom",
                 legend.title = ggplot2::element_text(size = 8),
                 axis.text.y = ggplot2::element_text(face = "italic"))

guardar_figura(p2a, "O3_Figura_2_RF_validacion", 20, 15,
               objetivo = "Objetivo_3")
guardar_figura(p2b, "O3_Figura_3_SHAP_DALEX", 20, 22,
               objetivo = "Objetivo_3")
guardar_tabla(shap_resumen, "O3_Anexo_SHAP_resumen", "Objetivo_3")

# Figura 4: datos por parcela de los dos candidatos funcionales principales.
extraer_funcion <- function(x, bloque) {
  cand <- fun_principal[Bloque == bloque]
  if (!nrow(cand)) return(NULL)
  z <- data.table::as.data.table(x[, cand$Variable, drop = FALSE],
                                keep.rownames = "ParcelaUID")
  z <- data.table::melt(z, id.vars = "ParcelaUID",
                        variable.name = "Variable", value.name = "Proporcion")
  z <- merge(z, base$meta_parcela[, .(ParcelaUID, Cobertura)],
             by = "ParcelaUID", all.x = TRUE)
  z <- merge(z, cand[, .(Bloque, Variable, Cobertura_asociada, IndVal, p_exacto)],
             by = "Variable", all.x = TRUE)
  z
}
fun_datos <- data.table::rbindlist(list(
  extraer_funcion(base$funciones$FAPROTAX, "FAPROTAX"),
  extraer_funcion(base$funciones$FungalTraits, "FungalTraits")
), fill = TRUE)
etiquetas_funciones_principales <- c(
  fermentation = "Fermentaci\\u00f3n",
  soil_saprotroph = "Saprotrof\\u00eda del suelo"
)
fun_datos[, Variable_etiqueta := unname(etiquetas_funciones_principales[Variable])]
fun_datos[is.na(Variable_etiqueta), Variable_etiqueta := gsub("_", " ", Variable)]
fun_datos[, Etiqueta := paste0(Variable_etiqueta, " (", Bloque, ")\n",
                                "Cobertura asociada: ", Cobertura_asociada)]
p4 <- ggplot2::ggplot(fun_datos,
                      ggplot2::aes(x = Cobertura, y = Proporcion,
                                   colour = Cobertura)) +
  ggplot2::geom_point(position = ggplot2::position_jitter(width = 0.08, height = 0),
                      size = 3, alpha = 0.9) +
  ggplot2::stat_summary(fun = mean, geom = "crossbar", width = 0.55,
                        colour = "black", linewidth = 0.45) +
  ggplot2::facet_wrap(~Etiqueta, scales = "free_y", ncol = 2) +
  ggplot2::scale_colour_manual(values = PALETA_COBERTURA) +
  ggplot2::scale_y_continuous(labels = scales::percent_format(accuracy = 0.1)) +
  ggplot2::labs(x = NULL, y = "Proporci\\u00f3n funcional inferida") +
  tema_tesis(9) + ggplot2::theme(legend.position = "none")
guardar_figura(p4, "O3_Figura_4_candidatos_funcionales", 20, 12,
               objetivo = "Objetivo_3")

# Anexo: funciones estables, incluyendo la jerarquia inferencial completa.
fun_estables <- iv[Tipo == "Funcional" & IndVal >= 0.60 & B_fidelidad >= 2 / 3 &
                     LOO_concordantes >= 7]
fun_fig <- fun_estables[order(Bloque, Cobertura_asociada, p_exacto, -IndVal),
                        head(.SD, 3), by = .(Bloque, Cobertura_asociada)]
fun_fig[, Bloque_etiqueta := unname(etiqueta_bloque[Bloque])]
etiquetas_funcionales <- c(
  plant_pathogen = "Pat\\u00f3geno vegetal",
  anoxygenic_photoautotrophy_H2_oxidizing = "Fotoautotrof\\u00eda anoxig\\u00e9nica con oxidaci\\u00f3n de H2",
  anoxygenic_photoautotrophy_Fe_oxidizing = "Fotoautotrof\\u00eda anoxig\\u00e9nica con oxidaci\\u00f3n de Fe",
  anoxygenic_photoautotrophy = "Fotoautotrof\\u00eda anoxig\\u00e9nica",
  photosynthetic_cyanobacteria = "Cianobacterias fotosint\\u00e9ticas",
  oxygenic_photoautotrophy = "Fotoautotrof\\u00eda oxig\\u00e9nica",
  ureolysis = "Ure\\u00f3lisis",
  fermentation = "Fermentaci\\u00f3n",
  methanotrophy = "Metanotrof\\u00eda",
  root_endophyte = "End\\u00f3fito de ra\\u00edz",
  foliar_endophyte = "End\\u00f3fito foliar",
  `nectar/tap_saprotroph` = "Saprotrof\\u00eda de n\\u00e9ctar y savia",
  dung_saprotroph = "Saprotrof\\u00eda de esti\\u00e9rcol",
  animal_parasite = "Par\\u00e1sito animal",
  sooty_mold = "Moho de fumagina",
  epiphyte = "Ep\\u00edfito",
  pollen_saprotroph = "Saprotrof\\u00eda de polen",
  soil_saprotroph = "Saprotrof\\u00eda del suelo"
)
fun_fig[, Variable_etiqueta := unname(etiquetas_funcionales[Variable])]
fun_fig[is.na(Variable_etiqueta), Variable_etiqueta := gsub("_", " ", Variable)]
fun_fig[, Variable_orden := reorder(Variable_etiqueta, IndVal)]
p_fun_anexo <- ggplot2::ggplot(fun_fig,
                      ggplot2::aes(x = IndVal, y = Variable_orden,
                                   colour = Cobertura_asociada, shape = Respaldo)) +
  ggplot2::geom_segment(ggplot2::aes(x = 0.60, xend = IndVal, yend = Variable_orden),
                        colour = "#D0D0D0", linewidth = 0.45) +
  ggplot2::geom_point(size = 3) +
  ggplot2::facet_grid(Bloque_etiqueta ~ ., scales = "free_y", space = "free_y") +
  ggplot2::scale_colour_manual(values = PALETA_COBERTURA) +
  ggplot2::scale_shape_manual(values = c("Candidato local" = 16,
                                        "Senal exploratoria" = 1)) +
  ggplot2::coord_cartesian(xlim = c(0.58, 1.02)) +
  ggplot2::labs(x = "Valor indicador (IndVal)", y = NULL,
                colour = "Cobertura", shape = "Nivel de respaldo") +
  tema_tesis(9)
guardar_figura(p_fun_anexo, "O3_Anexo_senales_funcionales_estables", 19, 20,
               objetivo = "Objetivo_3")

# Anexo: distribucion nula de la validacion predictiva.
nulo <- data.table::copy(perm_obj$nulo)
obs <- perm_obj$resumen[, .(Marcador, Exactitud_observada)]
p_nulo <- ggplot2::ggplot(nulo, ggplot2::aes(x = Exactitud)) +
  ggplot2::geom_histogram(binwidth = 1 / 9, boundary = -1 / 18,
                          fill = "#9ECAE1", colour = "white") +
  ggplot2::geom_vline(data = obs, ggplot2::aes(xintercept = Exactitud_observada),
                      colour = "#B2182B", linewidth = 0.9) +
  ggplot2::facet_wrap(~Marcador, ncol = 1) +
  ggplot2::scale_x_continuous(breaks = seq(0, 1, 1 / 9),
                              labels = scales::percent_format(accuracy = 1)) +
  ggplot2::labs(x = "Exactitud bajo permutacion de coberturas", y = "Frecuencia") +
  tema_tesis(9)
guardar_figura(p_nulo, "O3_Anexo_RF_distribucion_nula", 17, 16,
               objetivo = "Objetivo_3")

# Anexo: medias por cobertura para todos los candidatos taxonomicos locales.
heat <- medias[iv[Tipo == "Taxonomico" & Respaldo == "Candidato local",
                  .(Variable, Bloque)], on = .(Variable, Bloque)]
heat[, Media_log := log10(Media_relativa + 1e-7)]
heat[, Variable_orden := factor(Variable, levels = unique(fig1_dt[order(Bloque, IndVal)]$Variable))]
p_abundancia <- ggplot2::ggplot(heat, ggplot2::aes(x = Cobertura, y = Variable_orden, fill = Media_log)) +
  ggplot2::geom_tile(colour = "white", linewidth = 0.35) +
  ggplot2::facet_grid(Bloque ~ ., scales = "free_y", space = "free_y",
                      labeller = ggplot2::as_labeller(etiqueta_bloque)) +
  ggplot2::scale_fill_viridis_c(option = "C", name = "log10 abundancia\nrelativa + 1e-7") +
  ggplot2::labs(x = NULL, y = NULL) + tema_tesis(9)
guardar_figura(p_abundancia, "O3_Anexo_abundancia_candidatos_taxonomicos", 17, 23,
               objetivo = "Objetivo_3")

# Anexo: deteccion dentro de las subparcelas de la cobertura asociada.
sub_fig <- data.table::copy(sub_resumen)
sub_fig[, Marcador_etiqueta := unname(c(ITS2 = "Hongos (ITS2)",
                                        `16S` = "Bacterias (16S)")[Marcador])]
sub_fig[, Variable_orden := reorder(Variable, Media_proporcion_deteccion_parcela)]
p_sub <- ggplot2::ggplot(
  sub_fig,
  ggplot2::aes(x = Media_proporcion_deteccion_parcela, y = Variable_orden,
               colour = Cobertura_asociada)
) +
  ggplot2::geom_segment(
    ggplot2::aes(x = 0, xend = Media_proporcion_deteccion_parcela,
                 yend = Variable_orden),
    colour = "#D0D0D0", linewidth = 0.45
  ) +
  ggplot2::geom_point(size = 3) +
  ggplot2::facet_grid(Marcador_etiqueta ~ ., scales = "free_y", space = "free_y") +
  ggplot2::scale_colour_manual(values = PALETA_COBERTURA) +
  ggplot2::scale_x_continuous(limits = c(0, 1),
                              labels = scales::percent_format(accuracy = 1)) +
  ggplot2::labs(x = "Subparcelas con deteccion en la cobertura asociada", y = NULL,
                colour = "Cobertura asociada") +
  tema_tesis(9)
guardar_figura(p_sub, "O3_Anexo_consistencia_subparcelas", 19, 23,
               objetivo = "Objetivo_3")

message("Figuras y tablas del objetivo 3 generadas.")
