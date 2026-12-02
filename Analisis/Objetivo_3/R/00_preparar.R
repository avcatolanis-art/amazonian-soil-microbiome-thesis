source(file.path("Analisis", "Objetivo_3", "R", "00_funciones.R"))
mensaje_inicio("Objetivo 3 | preparacion de matrices")

tax_ITS2 <- cargar_taxonomia("ITS2")
tax_16S <- cargar_taxonomia("16S")

generos_ITS2 <- agregar_genero(conteos_ITS2, tax_ITS2, meta_ITS2, "ITS2")
generos_16S <- agregar_genero(conteos_16S, tax_16S, meta_16S, "16S")

archivo_funcional <- file.path(
  SALIDA$base, "..", "..", "Objetivo_2", "resultados", "objetos",
  "O2_funcional_integrado_FAPROTAX.rds"
)
archivo_funcional <- normalizePath(archivo_funcional, winslash = "/", mustWork = TRUE)
funcional <- readRDS(archivo_funcional)

preparar_funcional <- function(x, meta_ref) {
  x <- as.matrix(x)
  storage.mode(x) <- "numeric"
  if (is.null(rownames(x))) stop("La matriz funcional no tiene parcelas como rownames.")
  faltan <- setdiff(meta_ref$ParcelaUID, rownames(x))
  if (length(faltan)) stop("Faltan parcelas funcionales: ", paste(faltan, collapse = ", "))
  x[meta_ref$ParcelaUID, , drop = FALSE]
}

meta_parcela <- generos_ITS2$meta_parcela
if (!setequal(meta_parcela$ParcelaUID, generos_16S$meta_parcela$ParcelaUID)) {
  stop("ITS2 y 16S no contienen las mismas nueve parcelas.")
}

FAPROTAX <- preparar_funcional(funcional$perfiles$FAPROTAX, meta_parcela)
FungalTraits <- preparar_funcional(funcional$perfiles$FungalTraits, meta_parcela)
PICRUSt2 <- preparar_funcional(funcional$perfiles$PICRUSt2, meta_parcela)

auditoria <- data.table::rbindlist(list(
  generos_ITS2$cobertura_lecturas,
  generos_16S$cobertura_lecturas
))
auditoria_resumen <- auditoria[, .(
  Submuestras = .N,
  Lecturas_totales = sum(Lecturas_totales),
  Lecturas_genero_informativo = sum(Lecturas_genero_informativo),
  Fraccion_ponderada = sum(Lecturas_genero_informativo) / sum(Lecturas_totales),
  Fraccion_mediana_submuestra = median(Fraccion_genero_informativo)
), by = .(Marcador, Cobertura)]

base <- list(
  meta_parcela = meta_parcela,
  ITS2 = generos_ITS2,
  `16S` = generos_16S,
  funciones = list(FAPROTAX = FAPROTAX, FungalTraits = FungalTraits, PICRUSt2 = PICRUSt2),
  auditoria = auditoria,
  auditoria_resumen = auditoria_resumen,
  creado = Sys.time()
)
saveRDS(base, file.path(SALIDA$objetos, "O3_base_matrices.rds"))

guardar_tabla(auditoria, "O3_auditoria_asignacion_genero_submuestra", "Objetivo_3")
guardar_tabla(auditoria_resumen, "O3_auditoria_asignacion_genero_resumen", "Objetivo_3")

resumen <- data.table::data.table(
  Bloque = c("ITS2_genero", "16S_genero", "FAPROTAX", "FungalTraits", "PICRUSt2"),
  Parcelas = c(nrow(generos_ITS2$parcela), nrow(generos_16S$parcela), nrow(FAPROTAX), nrow(FungalTraits), nrow(PICRUSt2)),
  Variables_sin_filtro = c(ncol(generos_ITS2$parcela), ncol(generos_16S$parcela), ncol(FAPROTAX), ncol(FungalTraits), ncol(PICRUSt2)),
  Variables_prevalencia_2 = c(
    ncol(filtrar_prevalencia(generos_ITS2$parcela)),
    ncol(filtrar_prevalencia(generos_16S$parcela)),
    ncol(filtrar_prevalencia(FAPROTAX)),
    ncol(filtrar_prevalencia(FungalTraits)),
    ncol(filtrar_prevalencia(PICRUSt2))
  )
)
guardar_tabla(resumen, "O3_resumen_matrices", "Objetivo_3")
message("Base preparada: ", file.path(SALIDA$objetos, "O3_base_matrices.rds"))

