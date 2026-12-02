source(file.path("Analisis", "Objetivo_3", "R", "00_funciones.R"))
mensaje_inicio("Objetivo 3 | Random Forest anidado y SHAP fuera de muestra")
requerir_paquetes(c("ranger"))

base <- readRDS(file.path(SALIDA$objetos, "O3_base_matrices.rds"))
n_por_cobertura <- 4L
n_arboles <- 1000L
niveles_cobertura <- c("Bosque", "Cacao", "Caucho")

metricas_prediccion <- function(pred) {
  pred <- data.table::as.data.table(pred)
  pred[, Predicha := niveles_cobertura[max.col(as.matrix(.SD), ties.method = "first")],
       .SDcols = niveles_cobertura]
  exactitud <- mean(pred$Predicha == pred$Observada)
  sensibilidad <- vapply(niveles_cobertura, function(g) {
    mean(pred$Predicha[pred$Observada == g] == g)
  }, numeric(1))
  y <- sapply(niveles_cobertura, function(g) as.numeric(pred$Observada == g))
  prob <- as.matrix(pred[, ..niveles_cobertura])
  list(
    exactitud = exactitud,
    aciertos = sum(pred$Predicha == pred$Observada),
    sensibilidad_macro = mean(sensibilidad),
    brier_multiclase = mean(rowSums((prob - y)^2)),
    predicciones = pred,
    sensibilidad = sensibilidad
  )
}

seleccionar_variables <- function(matriz_parcela, grupo_entrenamiento, n_grupo = 4L) {
  x <- filtrar_prevalencia(matriz_parcela, minimo = 2L)
  iv <- indval_estadistico(x, factor(grupo_entrenamiento, levels = niveles_cobertura))
  elegidas <- iv[order(Cobertura_asociada, -IndVal, -B_fidelidad),
                 head(.SD, n_grupo), by = Cobertura_asociada]$Variable
  unique(elegidas)
}

preparar_nombres <- function(x) {
  originales <- colnames(x)
  seguros <- make.unique(make.names(originales))
  colnames(x) <- seguros
  list(x = x, mapa = data.table::data.table(Variable = originales, Variable_modelo = seguros))
}

shap_permutacional <- function(modelo, train_x, test_x, clase,
                               B = 20L, semilla = SEMILLA) {
  p <- ncol(train_x)
  n <- nrow(test_x)
  contrib <- matrix(0, nrow = n, ncol = p,
                    dimnames = list(rownames(test_x), colnames(test_x)))
  pred_clase <- function(z) predict(modelo, data = z)$predictions[, clase]
  set.seed(semilla)
  for (j in seq_len(p)) {
    acumulado <- numeric(n)
    otros <- setdiff(seq_len(p), j)
    for (b in seq_len(B)) {
      fondo <- train_x[sample.int(nrow(train_x), n, replace = TRUE), , drop = FALSE]
      x_sin <- fondo
      x_con <- fondo
      for (i in seq_len(n)) {
        k <- sample.int(length(otros) + 1L, 1L) - 1L
        preceden <- if (k > 0L) sample(otros, k) else integer()
        if (length(preceden)) {
          x_sin[i, preceden] <- test_x[i, preceden]
          x_con[i, preceden] <- test_x[i, preceden]
        }
        x_con[i, j] <- test_x[i, j]
      }
      acumulado <- acumulado + pred_clase(x_con) - pred_clase(x_sin)
    }
    contrib[, j] <- acumulado / B
  }
  contrib
}

ajustar_fold <- function(datos, etiqueta_parcela, parcela_prueba,
                         arboles = n_arboles, calcular_shap = FALSE,
                         semilla = SEMILLA) {
  meta_sub <- data.table::copy(datos$meta_submuestra)
  meta_sub[, Etiqueta := etiqueta_parcela[match(ParcelaUID, names(etiqueta_parcela))]]
  idx_test <- meta_sub$ParcelaUID == parcela_prueba
  parcelas_train <- setdiff(names(etiqueta_parcela), parcela_prueba)
  meta_plot <- datos$meta_parcela[match(parcelas_train, datos$meta_parcela$ParcelaUID)]
  y_plot <- etiqueta_parcela[parcelas_train]
  elegidas <- seleccionar_variables(datos$parcela[parcelas_train, , drop = FALSE], y_plot)
  if (length(elegidas) < 2L) stop("Muy pocas variables seleccionadas en el fold ", parcela_prueba)

  x_hel <- sqrt(datos$submuestra[, elegidas, drop = FALSE])
  renombrado <- preparar_nombres(x_hel)
  x_hel <- renombrado$x
  mapa <- renombrado$mapa

  train_x <- as.data.frame(x_hel[!idx_test, , drop = FALSE], check.names = FALSE)
  test_x <- as.data.frame(x_hel[idx_test, , drop = FALSE], check.names = FALSE)
  y_train <- factor(meta_sub$Etiqueta[!idx_test], levels = niveles_cobertura)
  conteo_plot <- table(meta_sub$ParcelaUID[!idx_test])
  pesos <- 1 / as.numeric(conteo_plot[meta_sub$ParcelaUID[!idx_test]])
  pesos <- pesos / mean(pesos)

  set.seed(semilla)
  modelo <- ranger::ranger(
    x = train_x,
    y = y_train,
    probability = TRUE,
    num.trees = arboles,
    mtry = max(1L, floor(sqrt(ncol(train_x)))),
    min.node.size = 1L,
    importance = "permutation",
    case.weights = pesos,
    seed = semilla,
    num.threads = 1L
  )
  prob_sub <- predict(modelo, data = test_x)$predictions
  faltan <- setdiff(niveles_cobertura, colnames(prob_sub))
  if (length(faltan)) {
    prob_sub <- cbind(prob_sub, matrix(0, nrow(prob_sub), length(faltan),
                                      dimnames = list(NULL, faltan)))
  }
  prob_plot <- colMeans(prob_sub[, niveles_cobertura, drop = FALSE])

  importancia <- data.table::data.table(
    Variable_modelo = names(modelo$variable.importance),
    Importancia = as.numeric(modelo$variable.importance),
    Parcela_excluida = parcela_prueba
  )
  importancia <- merge(importancia, mapa, by = "Variable_modelo", all.x = TRUE)

  shap <- NULL
  if (calcular_shap) {
    clase_objetivo <- etiqueta_parcela[[parcela_prueba]]
    valores <- shap_permutacional(
      modelo, train_x, test_x, clase_objetivo,
      B = 20L, semilla = semilla + 1000L
    )
    shap <- data.table::data.table(
      Variable_modelo = colnames(valores),
      SHAP = colMeans(valores)
    )
    shap <- merge(mapa, shap, by = "Variable_modelo", all.x = TRUE)
    shap[is.na(SHAP), SHAP := 0]
    shap[, `:=`(
      Parcela_excluida = parcela_prueba,
      Cobertura_objetivo = clase_objetivo
    )]
  }

  list(prob = prob_plot, elegidas = elegidas, importancia = importancia, shap = shap)
}

validacion_lopo <- function(datos, etiquetas, marcador, arboles = n_arboles,
                            calcular_shap = FALSE, semilla_base = SEMILLA) {
  parcelas <- datos$meta_parcela$ParcelaUID
  etiquetas <- setNames(as.character(etiquetas), parcelas)
  folds <- lapply(seq_along(parcelas), function(i) {
    ajustar_fold(datos, etiquetas, parcelas[i], arboles, calcular_shap,
                 semilla = semilla_base + i)
  })
  pred <- data.table::rbindlist(lapply(seq_along(parcelas), function(i) {
    data.table::data.table(
      Marcador = marcador,
      ParcelaUID = parcelas[i],
      Observada = etiquetas[[parcelas[i]]],
      Bosque = folds[[i]]$prob[["Bosque"]],
      Cacao = folds[[i]]$prob[["Cacao"]],
      Caucho = folds[[i]]$prob[["Caucho"]]
    )
  }))
  metricas <- metricas_prediccion(pred)
  importancia <- data.table::rbindlist(lapply(folds, `[[`, "importancia"), fill = TRUE)
  shap <- data.table::rbindlist(lapply(folds, `[[`, "shap"), fill = TRUE)
  seleccion <- data.table::rbindlist(lapply(seq_along(folds), function(i) {
    data.table::data.table(
      Marcador = marcador,
      Parcela_excluida = parcelas[i],
      Variable = folds[[i]]$elegidas
    )
  }))
  list(metricas = metricas, importancia = importancia, shap = shap,
       seleccion = seleccion, folds = folds)
}

if (Sys.getenv("O3_DEFINIR_SOLO", "0") != "1") {
grupo_obs <- as.character(base$meta_parcela$Cobertura)
names(grupo_obs) <- base$meta_parcela$ParcelaUID

message("Validacion observada ITS2...")
rf_ITS2 <- validacion_lopo(base$ITS2, grupo_obs, "ITS2", calcular_shap = TRUE)
message("Validacion observada 16S...")
rf_16S <- validacion_lopo(base$`16S`, grupo_obs, "16S", calcular_shap = TRUE,
                         semilla_base = SEMILLA + 100L)

compilar_metricas <- function(obj, marcador) {
  m <- obj$metricas
  data.table::data.table(
    Marcador = marcador,
    Parcelas = nrow(m$predicciones),
    Aciertos = m$aciertos,
    Exactitud = m$exactitud,
    Sensibilidad_macro = m$sensibilidad_macro,
    Brier_multiclase = m$brier_multiclase,
    Sensibilidad_Bosque = m$sensibilidad[["Bosque"]],
    Sensibilidad_Cacao = m$sensibilidad[["Cacao"]],
    Sensibilidad_Caucho = m$sensibilidad[["Caucho"]]
  )
}

metricas <- data.table::rbindlist(list(
  compilar_metricas(rf_ITS2, "ITS2"),
  compilar_metricas(rf_16S, "16S")
))
predicciones <- data.table::rbindlist(list(
  rf_ITS2$metricas$predicciones,
  rf_16S$metricas$predicciones
), fill = TRUE)
importancias <- data.table::rbindlist(list(
  data.table::copy(rf_ITS2$importancia)[, Marcador := "ITS2"],
  data.table::copy(rf_16S$importancia)[, Marcador := "16S"]
), fill = TRUE)
shap <- data.table::rbindlist(list(
  data.table::copy(rf_ITS2$shap)[, Marcador := "ITS2"],
  data.table::copy(rf_16S$shap)[, Marcador := "16S"]
), fill = TRUE)
seleccion <- data.table::rbindlist(list(rf_ITS2$seleccion, rf_16S$seleccion))

guardar_tabla(metricas, "O3_RF_metricas_LOPO", "Objetivo_3")
guardar_tabla(predicciones, "O3_RF_predicciones_LOPO", "Objetivo_3")
guardar_tabla(importancias, "O3_RF_importancia_folds", "Objetivo_3")
guardar_tabla(shap, "O3_RF_SHAP_fuera_muestra", "Objetivo_3")
guardar_tabla(seleccion, "O3_RF_seleccion_por_fold", "Objetivo_3")
saveRDS(list(ITS2 = rf_ITS2, `16S` = rf_16S, metricas = metricas,
             predicciones = predicciones, importancias = importancias,
             shap = shap, seleccion = seleccion),
        file.path(SALIDA$objetos, "O3_random_forest_shap.rds"))

message("Desempeno observado por parcela:")
print(metricas)
}
