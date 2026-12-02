scripts <- c(
  "00_preparar.R",
  "01_indval_estabilidad.R",
  "01b_consistencia_subparcelas.R",
  "02_random_forest_shap.R",
  "02b_permutacion_RF.R",
  "02c_ancombc2_sensibilidad.R",
  "02d_integrar_SHAP_DALEX.R",
  "03_figuras_tablas.R",
  "04_exportar_SHAP_server.R"
)
for (script in scripts) {
  ruta <- file.path("Analisis", "Objetivo_3", "R", script)
  if (!file.exists(ruta)) stop("Falta el script: ", ruta)
  message("\nEjecutando ", ruta)
  source(ruta, local = new.env(parent = globalenv()))
}
