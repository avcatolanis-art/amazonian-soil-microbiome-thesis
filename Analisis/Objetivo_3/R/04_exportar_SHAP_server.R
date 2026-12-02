source(file.path("Analisis", "Objetivo_3", "R", "00_funciones.R"))
mensaje_inicio("Objetivo 3 | exportacion portable para DALEX SHAP")

base <- readRDS(file.path(SALIDA$objetos, "O3_base_matrices.rds"))
rf <- readRDS(file.path(SALIDA$objetos, "O3_random_forest_shap.rds"))
destino <- file.path(RAIZ, "Analisis", "Objetivo_3", "SHAP_server", "datos")
dir.create(destino, recursive = TRUE, showWarnings = FALSE)

exportar <- function(obj, marcador) {
  meta <- data.table::copy(obj$meta_submuestra)
  x <- data.table::as.data.table(obj$submuestra, keep.rownames = FALSE)
  out <- cbind(meta[, .(SampleID, ParcelaUID, Cobertura)], x)
  data.table::fwrite(
    out,
    file.path(destino, paste0("O3_SHAP_", marcador, "_abundancia_relativa.tsv")),
    sep = "\t", quote = FALSE, na = "NA"
  )
}

exportar(base$ITS2, "ITS2")
exportar(base$`16S`, "16S")
data.table::fwrite(rf$seleccion,
                   file.path(destino, "O3_SHAP_seleccion_por_fold.tsv"),
                   sep = "\t", quote = FALSE, na = "NA")
message("Paquete SHAP exportado en: ", dirname(destino))

