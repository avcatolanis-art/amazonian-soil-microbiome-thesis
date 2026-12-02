options(stringsAsFactors = FALSE, scipen = 999)
suppressPackageStartupMessages({
  library(data.table)
  library(ranger)
  library(DALEX)
})

encontrar_base <- function(inicio = getwd()) {
  actual <- normalizePath(inicio, winslash = "/", mustWork = TRUE)
  for (i in seq_len(6)) {
    if (file.exists(file.path(actual, "datos", "O3_SHAP_seleccion_por_fold.tsv"))) return(actual)
    padre <- dirname(actual)
    if (identical(padre, actual)) break
    actual <- padre
  }
  stop("Ejecute el script desde SHAP_server o uno de sus subdirectorios.")
}

BASE <- encontrar_base()
DIR_DATOS <- file.path(BASE, "datos")
DIR_SALIDA <- file.path(BASE, "resultados")
dir.create(DIR_SALIDA, recursive = TRUE, showWarnings = FALSE)

B <- as.integer(Sys.getenv("SHAP_B", "100"))
CORES <- as.integer(Sys.getenv("SHAP_CORES", "1"))
CORES <- max(1L, min(CORES, parallel::detectCores(logical = FALSE)))
SEMILLA <- 42L
NIVELES <- c("Bosque", "Cacao", "Caucho")

seleccion <- fread(file.path(DIR_DATOS, "O3_SHAP_seleccion_por_fold.tsv"),
                   sep = "\t", check.names = FALSE)

leer_matriz <- function(marcador) {
  archivo <- file.path(DIR_DATOS, paste0("O3_SHAP_", marcador, "_abundancia_relativa.tsv"))
  fread(archivo, sep = "\t", check.names = FALSE)
}

ajustar_fold <- function(dt, marcador, parcela_prueba, indice_fold) {
  vars <- seleccion[Marcador == marcador & Parcela_excluida == parcela_prueba, unique(Variable)]
  faltan <- setdiff(vars, names(dt))
  if (length(faltan)) stop("Variables ausentes en ", marcador, "/", parcela_prueba, ": ",
                           paste(faltan, collapse = ", "))
  test <- dt$ParcelaUID == parcela_prueba
  x <- sqrt(as.matrix(dt[, ..vars]))
  nombres_originales <- colnames(x)
  colnames(x) <- make.unique(make.names(nombres_originales))
  mapa <- data.table(Variable = nombres_originales, Variable_modelo = colnames(x))
  train_x <- as.data.frame(x[!test, , drop = FALSE], check.names = FALSE)
  test_x <- as.data.frame(x[test, , drop = FALSE], check.names = FALSE)
  y_train <- factor(dt$Cobertura[!test], levels = NIVELES)
  n_sub <- table(dt$ParcelaUID[!test])
  pesos <- 1 / as.numeric(n_sub[dt$ParcelaUID[!test]])
  pesos <- pesos / mean(pesos)
  semilla_fold <- SEMILLA + (if (marcador == "16S") 100L else 0L) + indice_fold
  set.seed(semilla_fold)
  modelo <- ranger(
    x = train_x, y = y_train, probability = TRUE,
    num.trees = 1000L,
    mtry = max(1L, floor(sqrt(ncol(train_x)))),
    min.node.size = 1L, importance = "permutation",
    case.weights = pesos, seed = semilla_fold, num.threads = 1L
  )
  clase <- unique(dt$Cobertura[test])
  if (length(clase) != 1L) stop("La parcela retenida tiene mas de una cobertura.")
  pred_fun <- function(m, newdata) predict(m, data = newdata)$predictions[, clase]
  explicador <- DALEX::explain(
    modelo, data = train_x, y = as.numeric(y_train == clase),
    predict_function = pred_fun, label = paste0(marcador, "_", clase),
    verbose = FALSE
  )
  indices <- seq_len(nrow(test_x))
  explicar_una <- function(i) {
    set.seed(semilla_fold + 10000L + i)
    z <- as.data.table(DALEX::predict_parts(
      explicador,
      new_observation = test_x[i, , drop = FALSE],
      type = "shap", B = B
    ))
    z <- z[!variable %in% c("_baseline_", "_full_model_")]
    if (!"contribution" %in% names(z) ||
        !any(c("variable_name", "variable") %in% names(z))) {
      stop("DALEX devolvio columnas inesperadas: ", paste(names(z), collapse = ", "))
    }
    columna_variable <- if ("variable_name" %in% names(z)) "variable_name" else "variable"
    z <- z[, .(Variable_modelo = get(columna_variable), SHAP = contribution)]
    z <- merge(z, mapa, by = "Variable_modelo", all.x = TRUE)
    z[, `:=`(
      Marcador = marcador,
      SampleID = dt$SampleID[test][i],
      Parcela_excluida = parcela_prueba,
      Cobertura_objetivo = clase,
      B = B
    )]
    z
  }
  shap <- if (.Platform$OS.type == "unix" && CORES > 1L) {
    rbindlist(parallel::mclapply(indices, explicar_una, mc.cores = CORES), fill = TRUE)
  } else {
    rbindlist(lapply(indices, explicar_una), fill = TRUE)
  }
  prob <- colMeans(predict(modelo, data = test_x)$predictions[, NIVELES, drop = FALSE])
  pred <- data.table(
    Marcador = marcador, ParcelaUID = parcela_prueba, Observada = clase,
    Bosque = prob[["Bosque"]], Cacao = prob[["Cacao"]], Caucho = prob[["Caucho"]]
  )
  list(shap = shap, pred = pred)
}

analizar_marcador <- function(marcador) {
  message("Procesando ", marcador, " con B = ", B, " y ", CORES, " nucleos...")
  dt <- leer_matriz(marcador)
  parcelas <- unique(dt$ParcelaUID)
  objetos <- lapply(seq_along(parcelas), function(i) {
    message("  ", marcador, " | ", parcelas[i], " (", i, "/", length(parcelas), ")")
    ajustar_fold(dt, marcador, parcelas[i], i)
  })
  list(
    shap = rbindlist(lapply(objetos, `[[`, "shap"), fill = TRUE),
    pred = rbindlist(lapply(objetos, `[[`, "pred"), fill = TRUE)
  )
}

its <- analizar_marcador("ITS2")
bac <- analizar_marcador("16S")
shap_crudo <- rbindlist(list(its$shap, bac$shap), fill = TRUE)
predicciones <- rbindlist(list(its$pred, bac$pred), fill = TRUE)
shap_parcela <- shap_crudo[, .(SHAP = mean(SHAP)),
                           by = .(Marcador, Parcela_excluida, Cobertura_objetivo, Variable)]
shap_resumen <- shap_parcela[, .(
  SHAP_medio = mean(SHAP),
  SHAP_abs_medio = mean(abs(SHAP)),
  Parcelas_seleccionado = .N
), by = .(Marcador, Cobertura_objetivo, Variable)]

fwrite(shap_crudo, file.path(DIR_SALIDA, "O3_DALEX_SHAP_crudo.tsv"), sep = "\t")
fwrite(shap_parcela, file.path(DIR_SALIDA, "O3_DALEX_SHAP_parcela.tsv"), sep = "\t")
fwrite(shap_resumen, file.path(DIR_SALIDA, "O3_DALEX_SHAP_resumen.tsv"), sep = "\t")
fwrite(predicciones, file.path(DIR_SALIDA, "O3_DALEX_predicciones_LOPO.tsv"), sep = "\t")
saveRDS(list(crudo = shap_crudo, parcela = shap_parcela, resumen = shap_resumen,
             predicciones = predicciones, B = B, cores = CORES),
        file.path(DIR_SALIDA, "O3_DALEX_SHAP.rds"))
writeLines(capture.output(sessionInfo()), file.path(DIR_SALIDA, "sessionInfo.txt"))
message("Terminado. Resultados en: ", DIR_SALIDA)
