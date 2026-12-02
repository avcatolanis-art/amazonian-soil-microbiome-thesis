# Ejecucion completa y ordenada del objetivo 2.
# Abrir Tesis_maestria.Rproj y ejecutar desde la raiz:
#   source("Analisis/Objetivo_2/ejecutar_objetivo_2.R")
#
# Solo se listan los bloques que forman la cadena analitica definitiva.
# Los analisis exploratorios no incorporados al documento estan en
# Material_exploratorio/ y no se ejecutan desde aqui.

scripts <- c(
  # Preparacion e insumos
  "Analisis/Objetivo_2/R/00_preparar.R",
  # Comunidad y suelo
  "Analisis/Objetivo_2/R/01_dbrda.R",
  "Analisis/Objetivo_2/R/07_mantel_suelo_comunidades.R",
  "Analisis/Objetivo_2/R/07b_presentar_mantel.R",
  "Analisis/Objetivo_2/R/07c_figura_mantel_linkET.R",
  # Concordancia entre reinos y modelo de rutas
  "Analisis/Objetivo_2/R/02_procrustes.R",
  "Analisis/Objetivo_2/R/04_sem_conjunto_clasico.R",
  "Analisis/Objetivo_2/R/04c_sem_congruencia_reinos.R",
  "Analisis/Objetivo_2/R/04d_figura_SEM_conjunto.R",
  # Potencial funcional inferido
  "Analisis/Objetivo_2/R/05b_auditar_funcionales.R",
  "Analisis/Objetivo_2/R/06e_perfiles_y_contribuciones.R",
  "Analisis/Objetivo_2/R/06f_organizar_entrega_funcional.R",
  "Analisis/Objetivo_2/R/06g_mapa_calor_modelo_edafico.R",
  "Analisis/Objetivo_2/R/06h_integrar_faprotax.R",
  # Redes de coabundancia por reino (TestNet)
  "Analisis/Objetivo_2/R/03f_redes_separadas.R",
  "Analisis/Objetivo_2/R/03g_redes_separadas_estabilidad.R",
  "Analisis/Objetivo_2/R/03h_figuras_redes_separadas.R"
)

raiz <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
if (!file.exists(file.path(raiz, "Datos", "README.md"))) {
  stop("Ejecute este archivo desde la raiz del proyecto (Tesis_final).")
}
faltantes <- scripts[!file.exists(file.path(raiz, scripts))]
if (length(faltantes)) {
  stop("No se encontraron los siguientes scripts:\n  ",
       paste(faltantes, collapse = "\n  "))
}

registro <- vector("list", length(scripts))
for (i in seq_along(scripts)) {
  inicio <- Sys.time()
  cat("\nEjecutando ", scripts[i], "\n", sep = "")
  err <- tryCatch({
    sys.source(scripts[i], envir = new.env(parent = globalenv()))
    NA_character_
  }, error = function(e) conditionMessage(e))
  registro[[i]] <- data.frame(
    Script = scripts[i],
    Estado = if (is.na(err)) "Completado" else "Error",
    Mensaje = err,
    Segundos = as.numeric(difftime(Sys.time(), inicio, units = "secs"))
  )
  if (!is.na(err)) warning(scripts[i], ": ", err)
}
registro <- data.table::rbindlist(registro, fill = TRUE)
source("Analisis/00_comun/setup.R")
guardar_tabla(registro, "O2_registro_ejecucion", "Objetivo_2")
if (any(registro$Estado == "Error")) {
  stop("Uno o mas bloques terminaron con error; revise O2_registro_ejecucion.tsv.")
}
cat("\nObjetivo 2 completado.\n")
