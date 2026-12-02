# Funciones del objetivo 3: bioindicadores candidatos.

source(file.path("Analisis", "00_comun", "setup.R"))
source(file.path("Analisis", "00_comun", "cargar.R"))

requerir_paquetes(c("data.table", "ggplot2"))
SALIDA <- crear_salida("Objetivo_3")

limpiar_prefijo <- function(x) {
  x <- trimws(as.character(x))
  sub("^[a-zA-Z]__", "", x)
}

es_genero_informativo <- function(x) {
  z <- tolower(limpiar_prefijo(x))
  !is.na(z) & nzchar(z) &
    !grepl("uncultured|unclassified|unidentified|unknown|metagenome|ambiguous|incertae|^na$|^none$|^unassigned$|_sp\\.?$| sp\\.?$", z)
}

agregar_genero <- function(conteos, taxonomia, metadata_marcador, marcador) {
  if (!identical(colnames(conteos), taxonomia$ASV_ID)) {
    stop("Taxonomia y conteos no estan alineados para ", marcador)
  }
  genero <- limpiar_prefijo(taxonomia$Genus)
  valido <- es_genero_informativo(genero)
  if (!any(valido)) stop("No quedaron generos informativos en ", marcador)

  agregado <- t(rowsum(t(conteos[, valido, drop = FALSE]), group = genero[valido], reorder = TRUE))
  total_biblioteca <- rowSums(conteos)
  relativa <- sweep(agregado, 1, total_biblioteca, "/")
  relativa[!is.finite(relativa)] <- 0

  meta <- data.table::as.data.table(metadata_marcador)
  parcelas <- unique(as.character(meta$ParcelaUID))
  parcela <- vapply(parcelas, function(id) {
    colMeans(relativa[as.character(meta$ParcelaUID) == id, , drop = FALSE])
  }, numeric(ncol(relativa)))
  parcela <- t(parcela)
  rownames(parcela) <- parcelas
  colnames(parcela) <- colnames(relativa)

  meta_parcela <- unique(meta[, .(ParcelaUID, Cobertura)])
  meta_parcela[, Cobertura := factor(as.character(Cobertura),
                                     levels = c("Bosque", "Cacao", "Caucho"))]
  data.table::setorder(meta_parcela, Cobertura, ParcelaUID)
  parcela <- parcela[meta_parcela$ParcelaUID, , drop = FALSE]

  cobertura_lecturas <- data.table::data.table(
    SampleID = rownames(conteos),
    ParcelaUID = as.character(meta$ParcelaUID),
    Cobertura = as.character(meta$Cobertura),
    Marcador = marcador,
    Lecturas_totales = total_biblioteca,
    Lecturas_genero_informativo = rowSums(agregado),
    Fraccion_genero_informativo = rowSums(agregado) / total_biblioteca
  )

  list(
    submuestra = relativa,
    parcela = parcela,
    meta_submuestra = meta[, .(SampleID, ParcelaUID, Cobertura)],
    meta_parcela = meta_parcela,
    cobertura_lecturas = cobertura_lecturas,
    n_asv_total = ncol(conteos),
    n_asv_genero = sum(valido),
    n_generos = ncol(parcela)
  )
}

filtrar_prevalencia <- function(x, minimo = 2L, umbral = 0) {
  conservar <- colSums(x > umbral, na.rm = TRUE) >= minimo
  x[, conservar, drop = FALSE]
}

asignaciones_con_conteos <- function(grupo) {
  grupo <- factor(grupo)
  niveles <- levels(grupo)
  tamanos <- as.integer(table(grupo))
  n <- length(grupo)
  salida <- list()
  k <- 1L

  construir <- function(pos, disponibles, actual) {
    if (pos == length(niveles)) {
      z <- actual
      z[disponibles] <- niveles[pos]
      salida[[k]] <<- z
      k <<- k + 1L
      return(invisible(NULL))
    }
    elecciones <- combn(disponibles, tamanos[pos], simplify = FALSE)
    for (idx in elecciones) {
      z <- actual
      z[idx] <- niveles[pos]
      construir(pos + 1L, setdiff(disponibles, idx), z)
    }
  }
  construir(1L, seq_len(n), rep(NA_character_, n))
  do.call(rbind, salida)
}

indval_estadistico <- function(x, grupo, umbral = 0) {
  grupo <- droplevels(factor(grupo))
  medias <- vapply(levels(grupo), function(g) {
    colMeans(x[grupo == g, , drop = FALSE])
  }, numeric(ncol(x)))
  fidelidad <- vapply(levels(grupo), function(g) {
    colMeans(x[grupo == g, , drop = FALSE] > umbral)
  }, numeric(ncol(x)))
  if (is.null(dim(medias))) medias <- matrix(medias, ncol = 1)
  if (is.null(dim(fidelidad))) fidelidad <- matrix(fidelidad, ncol = 1)
  rownames(medias) <- colnames(x)
  rownames(fidelidad) <- colnames(x)
  colnames(medias) <- levels(grupo)
  colnames(fidelidad) <- levels(grupo)
  den <- rowSums(medias)
  especificidad <- medias / den
  especificidad[!is.finite(especificidad)] <- 0
  iv <- sqrt(especificidad * fidelidad)
  mejor <- max.col(iv, ties.method = "first")
  i <- seq_len(nrow(iv))
  data.table::data.table(
    Variable = rownames(iv),
    Cobertura_asociada = colnames(iv)[mejor],
    A_especificidad = especificidad[cbind(i, mejor)],
    B_fidelidad = fidelidad[cbind(i, mejor)],
    IndVal = iv[cbind(i, mejor)]
  )
}

indval_exacto <- function(x, grupo, umbral = 0) {
  grupo <- droplevels(factor(grupo))
  observado <- indval_estadistico(x, grupo, umbral)
  asignaciones <- asignaciones_con_conteos(grupo)
  excede <- integer(ncol(x))
  max_obs <- observado$IndVal
  for (i in seq_len(nrow(asignaciones))) {
    perm <- indval_estadistico(x, factor(asignaciones[i, ], levels = levels(grupo)), umbral)
    excede <- excede + as.integer(perm$IndVal >= max_obs - sqrt(.Machine$double.eps))
  }
  observado[, `:=`(
    p_exacto = excede / nrow(asignaciones),
    n_asignaciones = nrow(asignaciones)
  )]
  observado[, q_BH := p.adjust(p_exacto, method = "BH")]
  observado[]
}

estabilidad_loo <- function(x, grupo, umbral = 0) {
  grupo <- droplevels(factor(grupo))
  completo <- indval_estadistico(x, grupo, umbral)
  registros <- vector("list", nrow(x))
  for (i in seq_len(nrow(x))) {
    z <- indval_estadistico(x[-i, , drop = FALSE], droplevels(grupo[-i]), umbral)
    z[, `:=`(Exclusion = rownames(x)[i], Cobertura_excluida = as.character(grupo[i]))]
    registros[[i]] <- z
  }
  detalle <- data.table::rbindlist(registros)
  referencia <- completo[, .(Variable, Cobertura_referencia = Cobertura_asociada)]
  detalle <- merge(detalle, referencia, by = "Variable", all.x = TRUE)
  resumen <- detalle[, .(
    LOO_concordantes = sum(Cobertura_asociada == Cobertura_referencia),
    LOO_total = .N,
    Estabilidad_LOO = mean(Cobertura_asociada == Cobertura_referencia),
    IndVal_LOO_mediana = median(IndVal),
    IndVal_LOO_min = min(IndVal),
    IndVal_LOO_max = max(IndVal)
  ), by = .(Variable, Cobertura_referencia)]
  list(resumen = resumen, detalle = detalle)
}

clasificar_respaldo <- function(x) {
  x[, Respaldo := data.table::fcase(
    q_BH <= 0.10 & IndVal >= 0.60 & B_fidelidad >= 2 / 3 & LOO_concordantes >= 7,
    "Alto respaldo",
    p_exacto <= 0.05 & IndVal >= 0.60 & B_fidelidad >= 2 / 3 & LOO_concordantes >= 7,
    "Candidato local",
    IndVal >= 0.60 & B_fidelidad >= 2 / 3 & LOO_concordantes >= 7,
    "Senal exploratoria",
    default = "Sin respaldo suficiente"
  )]
  x[]
}

analizar_bloque_indval <- function(x, grupo, bloque, tipo) {
  x <- filtrar_prevalencia(x, minimo = 2L)
  if (!ncol(x)) stop("No quedaron variables en ", bloque)
  iv <- indval_exacto(x, grupo)
  est <- estabilidad_loo(x, grupo)
  out <- merge(iv, est$resumen, by = "Variable", all.x = TRUE)
  out[, `:=`(Bloque = bloque, Tipo = tipo, Prevalencia_parcelas = colSums(x > 0)[Variable])]
  out <- clasificar_respaldo(out)
  data.table::setorder(out, Respaldo, p_exacto, -IndVal)
  list(resumen = out, loo = est$detalle, matriz = x)
}
