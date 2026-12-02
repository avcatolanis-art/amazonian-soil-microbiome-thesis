source(file.path("Analisis", "Objetivo_3", "R", "00_funciones.R"))
mensaje_inicio("Objetivo 3 | validacion e integracion de SHAP DALEX")

archivo_dalex <- file.path(
  RAIZ, "Analisis", "Objetivo_3", "SHAP_server", "resultados",
  "O3_DALEX_SHAP.rds"
)
if (!file.exists(archivo_dalex)) {
  message("No se encontro la corrida DALEX del servidor; se conserva SHAP local.")
} else {
  dalex <- readRDS(archivo_dalex)
  rf <- readRDS(file.path(SALIDA$objetos, "O3_random_forest_shap.rds"))
  requeridos <- c("crudo", "parcela", "resumen", "predicciones", "B", "cores")
  if (!all(requeridos %in% names(dalex))) {
    stop("El objeto DALEX no contiene todos los componentes esperados.")
  }
  if (dalex$B < 100L) stop("La corrida final requiere B >= 100.")
  if (anyNA(dalex$crudo$Variable) || anyNA(dalex$crudo$SHAP)) {
    stop("La salida DALEX contiene variables o contribuciones ausentes.")
  }

  p_local <- data.table::copy(rf$predicciones)
  p_dalex <- data.table::as.data.table(dalex$predicciones)
  comparacion <- merge(
    p_local, p_dalex,
    by = c("Marcador", "ParcelaUID"), suffixes = c("_local", "_dalex"),
    all = TRUE
  )
  if (nrow(comparacion) != 18L || anyNA(comparacion$Observada_local)) {
    stop("Las predicciones DALEX no contienen los 18 modelos LOPO esperados.")
  }
  diferencias <- unlist(lapply(c("Bosque", "Cacao", "Caucho"), function(g) {
    abs(comparacion[[paste0(g, "_local")]] - comparacion[[paste0(g, "_dalex")]])
  }))
  diferencia_maxima <- max(diferencias)
  if (diferencia_maxima > 1e-12) {
    stop("Las probabilidades DALEX no reproducen el modelo principal; diferencia maxima = ",
         signif(diferencia_maxima, 4))
  }

  parcela <- data.table::as.data.table(dalex$parcela)
  resumen <- data.table::as.data.table(dalex$resumen)
  resumen[, `:=`(Metodo_SHAP = "DALEX_predict_parts", B = dalex$B)]
  validacion <- data.table::data.table(
    Metodo = "DALEX::predict_parts(type = 'shap')",
    B = dalex$B,
    Nucleos_servidor = dalex$cores,
    Contribuciones_crudas = nrow(dalex$crudo),
    Combinaciones_parcela_variable = nrow(parcela),
    Combinaciones_resumen = nrow(resumen),
    Valores_SHAP_ausentes = sum(is.na(dalex$crudo$SHAP)),
    Diferencia_maxima_probabilidades = diferencia_maxima,
    Predicciones_LOPO_coincidentes = diferencia_maxima <= 1e-12
  )

  guardar_tabla(parcela, "O3_RF_SHAP_fuera_muestra", "Objetivo_3")
  guardar_tabla(resumen, "O3_Anexo_SHAP_resumen", "Objetivo_3")
  guardar_tabla(validacion, "O3_SHAP_DALEX_validacion", "Objetivo_3")
  saveRDS(dalex, file.path(SALIDA$objetos, "O3_SHAP_DALEX_final.rds"))
  print(validacion)
}

