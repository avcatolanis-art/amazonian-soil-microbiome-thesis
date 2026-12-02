# Recalcula dbRDA, Procrustes y SEM con las distancias Hellinger verificadas.
# Conserva intactas las salidas anteriores y escribe una variante _Hellinger.
source("Analisis/00_comun/setup.R")
source("Analisis/00_comun/cargar.R")

salida <- crear_salida("Objetivo_2")
archivo_h <- file.path(
  RUTAS$objetivo_1, "resultados", "objetos", "O1_beta_resultados_Hellinger.rds"
)
if (!file.exists(archivo_h)) stop("No se encontro el objeto Hellinger verificado del servidor.")
h <- readRDS(archivo_h)
base_previa <- readRDS(file.path(salida$objetos, "O2_base_analitica.rds"))

dist_h <- lapply(h$principal[c("ITS2", "16S")], `[[`, "dist")
stopifnot(
  all(vapply(dist_h, function(x) identical(attr(x, "method"), "hellinger"), logical(1))),
  all(vapply(dist_h, function(x) attr(x, "Size") == 9L, logical(1))),
  identical(attr(dist_h$ITS2, "Labels"), attr(dist_h$`16S`, "Labels"))
)

base_h <- base_previa
base_h$distancias <- dist_h
base_h$pcoa <- data.table::as.data.table(h$pcoa)
base_h$parametros$metrica <- "Hellinger"
base_h$parametros$fuente_distancias <- normalizePath(archivo_h, winslash = "/")
base_h$parametros$profundidades <- h$parametros$profundidades
base_h$parametros$rarefacciones_o1 <- h$parametros$n_rarefacciones
saveRDS(base_h, file.path(salida$objetos, "O2_base_analitica_Hellinger.rds"))

Sys.setenv(O2_VARIANTE = "Hellinger", O2_BASE_ARCHIVO = "O2_base_analitica_Hellinger.rds")
on.exit(Sys.unsetenv(c("O2_VARIANTE", "O2_BASE_ARCHIVO")), add = TRUE)

source("Analisis/Objetivo_2/R/01_dbrda.R")
source("Analisis/Objetivo_2/R/02_procrustes.R")
source("Analisis/Objetivo_2/R/04_sem_conjunto_clasico.R")
source("Analisis/Objetivo_2/R/04c_sem_congruencia_reinos.R")
source("Analisis/Objetivo_2/R/04d_figura_SEM_conjunto.R")

message("Cadena Hellinger terminada sin sobrescribir los resultados anteriores.")
