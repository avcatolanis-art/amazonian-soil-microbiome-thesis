# Ejecutar desde la raiz de Tesis_maestria. No repite los modelos globales.
for (script in c("06e_perfiles_y_contribuciones.R","06g_mapa_calor_modelo_edafico.R","06f_organizar_entrega_funcional.R","05_estado_funcional.R")) {
  sys.source(file.path("Analisis/Objetivo_2/R",script),envir=new.env(parent=globalenv()))
}
