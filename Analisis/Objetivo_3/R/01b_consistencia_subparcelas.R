source(file.path("Analisis", "Objetivo_3", "R", "00_funciones.R"))
mensaje_inicio("Objetivo 3 | consistencia descriptiva entre subparcelas")

base <- readRDS(file.path(SALIDA$objetos, "O3_base_matrices.rds"))
iv <- readRDS(file.path(SALIDA$objetos, "O3_indval_estabilidad.rds"))$tabla
candidatos <- data.table::as.data.table(iv)[
  Tipo == "Taxonomico" & Respaldo == "Candidato local",
  .(Bloque, Variable, Cobertura_asociada, IndVal)
]

extraer_detalle <- function(obj, bloque, marcador) {
  cand <- candidatos[Bloque == bloque]
  faltan <- setdiff(cand$Variable, colnames(obj$submuestra))
  if (length(faltan)) stop("Candidatos ausentes en ", marcador, ": ", paste(faltan, collapse = ", "))
  x <- data.table::as.data.table(
    obj$submuestra[, cand$Variable, drop = FALSE], keep.rownames = "SampleID"
  )
  largo <- data.table::melt(
    x, id.vars = "SampleID", variable.name = "Variable",
    value.name = "Abundancia_relativa"
  )
  meta <- data.table::copy(obj$meta_submuestra)
  meta[, Cobertura := as.character(Cobertura)]
  largo <- merge(largo, meta, by = "SampleID", all.x = TRUE)
  largo <- merge(largo, cand, by = "Variable", all.x = TRUE)
  largo[, `:=`(
    Marcador = marcador,
    Presencia = Abundancia_relativa > 0,
    En_cobertura_asociada = Cobertura == Cobertura_asociada
  )]
  largo[]
}

detalle <- data.table::rbindlist(list(
  extraer_detalle(base$ITS2, "ITS2_genero", "ITS2"),
  extraer_detalle(base$`16S`, "16S_genero", "16S")
), fill = TRUE)

por_parcela <- detalle[, .(
  Subparcelas = .N,
  Subparcelas_detectadas = sum(Presencia),
  Proporcion_deteccion = mean(Presencia),
  Abundancia_media = mean(Abundancia_relativa),
  Abundancia_total = sum(Abundancia_relativa),
  Abundancia_maxima = max(Abundancia_relativa)
), by = .(Marcador, Bloque, Variable, Cobertura_asociada, IndVal,
          Cobertura, ParcelaUID, En_cobertura_asociada)]

resumen <- detalle[, {
  marcador_actual <- .BY$Marcador
  variable_actual <- .BY$Variable
  dentro <- .SD[En_cobertura_asociada == TRUE]
  fuera <- .SD[En_cobertura_asociada == FALSE]
  parcelas_dentro <- por_parcela[
    Marcador == marcador_actual & Variable == variable_actual &
      En_cobertura_asociada == TRUE
  ]
  total_dentro <- sum(dentro$Abundancia_relativa)
  list(
    Subparcelas_asociadas = nrow(dentro),
    Subparcelas_detectadas_asociadas = sum(dentro$Presencia),
    Proporcion_deteccion_asociada = mean(dentro$Presencia),
    Proporcion_deteccion_fuera = mean(fuera$Presencia),
    Diferencia_deteccion = mean(dentro$Presencia) - mean(fuera$Presencia),
    Parcelas_asociadas_detectadas = sum(parcelas_dentro$Abundancia_total > 0),
    Media_proporcion_deteccion_parcela = mean(parcelas_dentro$Proporcion_deteccion),
    Min_proporcion_deteccion_parcela = min(parcelas_dentro$Proporcion_deteccion),
    Mediana_proporcion_deteccion_parcela = median(parcelas_dentro$Proporcion_deteccion),
    Max_aporte_una_subparcela = if (total_dentro > 0) {
      max(dentro$Abundancia_relativa) / total_dentro
    } else NA_real_,
    Abundancia_media_asociada = mean(dentro$Abundancia_relativa),
    Abundancia_media_fuera = mean(fuera$Abundancia_relativa)
  )
}, by = .(Marcador, Bloque, Variable, Cobertura_asociada, IndVal)]

data.table::setorder(resumen, Marcador, Cobertura_asociada, -IndVal)
guardar_tabla(detalle, "O3_subparcelas_candidatos_detalle", "Objetivo_3")
guardar_tabla(por_parcela, "O3_subparcelas_candidatos_por_parcela", "Objetivo_3")
guardar_tabla(resumen, "O3_subparcelas_candidatos_resumen", "Objetivo_3")
saveRDS(
  list(detalle = detalle, por_parcela = por_parcela, resumen = resumen),
  file.path(SALIDA$objetos, "O3_consistencia_subparcelas.rds")
)

message("Candidatos evaluados: ", nrow(resumen),
        "; la inferencia permanece en n = 9 parcelas.")
