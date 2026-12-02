# Ejecucion completa y ordenada del objetivo 1.
# Abrir Tesis_maestria.Rproj y ejecutar:
# source("Analisis/Objetivo_1/ejecutar_objetivo_1.R")

# Si se llama con Rscript desde cualquier carpeta, fija automaticamente la raiz.
argumentos_completos <- commandArgs(trailingOnly = FALSE)
archivo_arg <- grep("^--file=", argumentos_completos, value = TRUE)
if (length(archivo_arg)) {
  archivo_runner <- normalizePath(sub("^--file=", "", archivo_arg[1]),
                                  winslash = "/", mustWork = TRUE)
  setwd(normalizePath(file.path(dirname(archivo_runner), "..", ".."),
                      winslash = "/", mustWork = TRUE))
}

inicio_objetivo_1 <- Sys.time()

source(file.path("Analisis", "Objetivo_1", "R", "01_alfa.R"), encoding = "UTF-8")
gc()
source(file.path("Analisis", "Objetivo_1", "R", "02_beta.R"), encoding = "UTF-8")
gc()
# Cadena principal: Hellinger con 1.000 rarefacciones. Genera la matriz de
# distancias que sustentan la Tabla 2 y la Figura 4 del documento.
source(file.path("Analisis", "Objetivo_1", "R", "02b_beta_metrica.R"), encoding = "UTF-8")
gc()
source(file.path("Analisis", "Objetivo_1", "R", "03_suelos.R"), encoding = "UTF-8")
gc()
source(file.path("Analisis", "Objetivo_1", "R", "06_taxonomia_detallada.R"), encoding = "UTF-8")
gc()
# Figuras 3 a 7 del documento, reconstruidas desde las tablas guardadas.
source(file.path("Analisis", "Objetivo_1", "R", "06_figuras_para_tesis.R"), encoding = "UTF-8")
gc()

source(file.path("Analisis", "00_comun", "setup.R"), encoding = "UTF-8")
registro <- c(
  paste("Objetivo 1 ejecutado:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  paste("Duracion (min):", round(as.numeric(difftime(Sys.time(), inicio_objetivo_1,
                                                       units = "mins")), 2)),
  paste("Semilla:", SEMILLA),
  paste("R:", R.version.string),
  "",
  capture.output(utils::sessionInfo())
)
writeLines(registro, file.path(SALIDA$objetos, "O1_registro_ejecucion.txt"), useBytes = TRUE)
message("\nObjetivo 1 completado. Resultados en: ", SALIDA$base)
