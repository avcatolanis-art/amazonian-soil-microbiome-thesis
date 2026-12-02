# =============================================================================
# Objetivo 3 | Sensibilidad del clasificador al algoritmo
# Random forest (RF), regresión logística multinomial L2 (RL) y SVM lineal (SVM),
# más un consenso por promedio simple de probabilidades. Validación dejando fuera
# una parcela completa (LOPO), selección de géneros por IndVal dentro de cada
# partición, prueba de permutación que repite todo el procedimiento y SHAP (DALEX)
# para los cuatro clasificadores. Ver METODOLOGIA.md.
#
# Ejecución (desde la carpeta modelos_servidor):
#   MODELOS_CORES=32 Rscript R/modelos_consenso.R
# Variables de entorno opcionales:
#   MODELOS_NPERM (499)  MODELOS_CORES (1)  SHAP_B (100)
#   MODELOS_ETAPA = todo | observado | permutaciones | shap   (por defecto: todo)
#   MODELOS_PRUEBA = 1   -> corrida rápida (5 permutaciones, SHAP_B = 5)
# =============================================================================
options(stringsAsFactors = FALSE, scipen = 999, warn = 1)
suppressPackageStartupMessages({
  library(data.table); library(ranger); library(glmnet); library(WeightSVM); library(DALEX)
})

# ---------------------------------------------------------------- configuración
BASE <- normalizePath(getwd(), winslash = "/")
if (!file.exists(file.path(BASE, "datos", "abundancia_relativa_16S.tsv")))
  stop("Ejecute el script desde la carpeta modelos_servidor.")
DIR_SAL <- file.path(BASE, "resultados"); dir.create(DIR_SAL, showWarnings = FALSE)
PRUEBA <- Sys.getenv("MODELOS_PRUEBA", "0") == "1"
NPERM  <- if (PRUEBA) 5L else as.integer(Sys.getenv("MODELOS_NPERM", "499"))
B_SHAP <- if (PRUEBA) 5L else as.integer(Sys.getenv("SHAP_B", "100"))
CORES  <- max(1L, as.integer(Sys.getenv("MODELOS_CORES", "1")))
if (.Platform$OS.type != "unix") CORES <- 1L
ETAPA  <- Sys.getenv("MODELOS_ETAPA", "todo")
SEMILLA <- 42L
NIVELES <- c("Bosque", "Cacao", "Caucho")
MODELOS <- c("RF", "RL", "SVM", "Consenso")
N_POR_COBERTURA <- 4L
N_ARBOLES <- 1000L
SEMILLA_MARCADOR <- c(ITS2 = SEMILLA, `16S` = SEMILLA + 100L)
aplicar <- function(x, f) if (CORES > 1L) parallel::mclapply(x, f, mc.cores = CORES,
                                                           mc.preschedule = FALSE) else lapply(x, f)
msg <- function(...) message(format(Sys.time(), "%H:%M:%S"), " | ", ...)

# ---------------------------------------------------------------------- datos
leer <- function(marcador) {
  dt <- fread(file.path(BASE, "datos", paste0("abundancia_relativa_", marcador, ".tsv")),
              sep = "\t", check.names = FALSE)
  x <- as.matrix(dt[, -(1:3)]); rownames(x) <- dt$SampleID
  meta <- dt[, .(SampleID, ParcelaUID, Cobertura)]
  mp <- unique(meta[, .(ParcelaUID, Cobertura)])
  mp[, Cobertura := factor(Cobertura, levels = NIVELES)]
  setorder(mp, Cobertura, ParcelaUID)
  parcela <- t(vapply(mp$ParcelaUID, function(id)
    colMeans(x[meta$ParcelaUID == id, , drop = FALSE]), numeric(ncol(x))))
  rownames(parcela) <- mp$ParcelaUID; colnames(parcela) <- colnames(x)
  list(sub = x, meta = meta, parcela = parcela, meta_parcela = mp)
}
DATOS <- list(ITS2 = leer("ITS2"), `16S` = leer("16S"))

# ------------------------------------------------- IndVal y selección (idénticas al análisis)
filtrar_prevalencia <- function(x, minimo = 2L) x[, colSums(x > 0) >= minimo, drop = FALSE]
indval <- function(x, grupo) {
  grupo <- droplevels(factor(grupo))
  medias <- vapply(levels(grupo), function(g) colMeans(x[grupo == g, , drop = FALSE]), numeric(ncol(x)))
  fid <- vapply(levels(grupo), function(g) colMeans(x[grupo == g, , drop = FALSE] > 0), numeric(ncol(x)))
  rownames(medias) <- rownames(fid) <- colnames(x); colnames(medias) <- colnames(fid) <- levels(grupo)
  esp <- medias / rowSums(medias); esp[!is.finite(esp)] <- 0
  iv <- sqrt(esp * fid); mejor <- max.col(iv, ties.method = "first"); i <- seq_len(nrow(iv))
  data.table(Variable = rownames(iv), Cobertura_asociada = colnames(iv)[mejor],
             B_fidelidad = fid[cbind(i, mejor)], IndVal = iv[cbind(i, mejor)])
}
seleccionar <- function(mat_parcela, grupo) {
  iv <- indval(filtrar_prevalencia(mat_parcela), factor(grupo, levels = NIVELES))
  unique(iv[order(Cobertura_asociada, -IndVal, -B_fidelidad),
            head(.SD, N_POR_COBERTURA), by = Cobertura_asociada]$Variable)
}

# ------------------------------------------------------------------ modelos
completar <- function(p) {
  p <- as.matrix(p)
  for (g in setdiff(NIVELES, colnames(p))) {
    p <- cbind(p, 0); colnames(p)[ncol(p)] <- g
  }
  p[, NIVELES, drop = FALSE]
}
ajustar_modelos <- function(train_x, y, pesos, parcelas_train, semilla) {
  set.seed(semilla)
  rf <- ranger(x = train_x, y = y, probability = TRUE, num.trees = N_ARBOLES,
               mtry = max(1L, floor(sqrt(ncol(train_x)))), min.node.size = 1L,
               case.weights = pesos, seed = semilla, num.threads = 1L)
  foldid <- as.integer(factor(parcelas_train))
  rl <- tryCatch({
    cv <- cv.glmnet(as.matrix(train_x), y, family = "multinomial", alpha = 0,
                    weights = pesos, foldid = foldid, type.measure = "deviance",
                    grouped = FALSE, standardize = TRUE)
    list(fit = cv$glmnet.fit, lambda = cv$lambda.min)
  }, error = function(e) {
    fit <- glmnet(as.matrix(train_x), y, family = "multinomial", alpha = 0,
                  weights = pesos, standardize = TRUE)
    list(fit = fit, lambda = min(fit$lambda))
  })
  set.seed(semilla + 1L)
  svm <- wsvm(x = as.matrix(train_x), y = y, weight = pesos, kernel = "linear",
              cost = 1, scale = TRUE, probability = TRUE)
  list(RF = rf, RL = rl, SVM = svm)
}
predecir <- function(mods, x) {
  x <- as.data.frame(x, check.names = FALSE)
  p_rf <- completar(predict(mods$RF, data = x)$predictions)
  p_rl <- predict(mods$RL$fit, newx = as.matrix(x), s = mods$RL$lambda, type = "response")
  p_rl <- completar(matrix(p_rl[, , 1], nrow = nrow(x), dimnames = list(NULL, dimnames(p_rl)[[2]])))
  p_svm <- completar(attr(predict(mods$SVM, as.matrix(x), probability = TRUE), "probabilities"))
  list(RF = p_rf, RL = p_rl, SVM = p_svm, Consenso = (p_rf + p_rl + p_svm) / 3)
}

# --------------------------------------------------------- una partición LOPO
preparar_fold <- function(d, etiquetas, parcela_prueba) {
  meta <- copy(d$meta); meta[, Etiqueta := etiquetas[ParcelaUID]]
  test <- meta$ParcelaUID == parcela_prueba
  ptrain <- setdiff(names(etiquetas), parcela_prueba)
  vars <- seleccionar(d$parcela[ptrain, , drop = FALSE], etiquetas[ptrain])
  if (length(vars) < 2L) stop("Muy pocas variables en ", parcela_prueba)
  x <- sqrt(d$sub[, vars, drop = FALSE]); orig <- colnames(x)
  colnames(x) <- make.unique(make.names(orig))
  n_sub <- table(meta$ParcelaUID[!test])
  pesos <- 1 / as.numeric(n_sub[meta$ParcelaUID[!test]]); pesos <- pesos / mean(pesos)
  list(train_x = as.data.frame(x[!test, , drop = FALSE], check.names = FALSE),
       test_x = as.data.frame(x[test, , drop = FALSE], check.names = FALSE),
       y = factor(meta$Etiqueta[!test], levels = NIVELES), pesos = pesos,
       parcelas_train = meta$ParcelaUID[!test], ids_test = meta$SampleID[test],
       vars = orig, mapa = data.table(Variable = orig, Variable_modelo = colnames(x)))
}
lopo <- function(marcador, etiquetas, guardar_modelos = FALSE) {
  d <- DATOS[[marcador]]; parcelas <- d$meta_parcela$ParcelaUID
  etiquetas <- setNames(as.character(etiquetas), parcelas)
  res <- lapply(seq_along(parcelas), function(i) {
    f <- preparar_fold(d, etiquetas, parcelas[i])
    mods <- ajustar_modelos(f$train_x, f$y, f$pesos, f$parcelas_train, SEMILLA_MARCADOR[[marcador]] + i)
    pr <- predecir(mods, f$test_x)
    list(prob = lapply(pr, colMeans), fold = f, mods = if (guardar_modelos) mods else NULL)
  })
  pred <- rbindlist(lapply(MODELOS, function(m) rbindlist(lapply(seq_along(parcelas), function(i)
    data.table(Marcador = marcador, Modelo = m, ParcelaUID = parcelas[i],
               Observada = etiquetas[[parcelas[i]]],
               Bosque = res[[i]]$prob[[m]][["Bosque"]], Cacao = res[[i]]$prob[[m]][["Cacao"]],
               Caucho = res[[i]]$prob[[m]][["Caucho"]])))))
  list(pred = pred, res = res, parcelas = parcelas)
}
metricas <- function(pred) {
  pred <- copy(pred)
  pred[, Predicha := NIVELES[max.col(as.matrix(.SD), ties.method = "first")], .SDcols = NIVELES]
  pred[, .(Aciertos = sum(Predicha == Observada), Parcelas = .N,
           Exactitud = mean(Predicha == Observada),
           Sensibilidad_macro = mean(sapply(NIVELES, function(g) mean(Predicha[Observada == g] == g))),
           Brier_multiclase = mean(rowSums((as.matrix(.SD) -
             sapply(NIVELES, function(g) as.numeric(Observada == g)))^2))),
       by = .(Marcador, Modelo), .SDcols = NIVELES]
}

# ------------------------------------------------ asignaciones nulas (igual al análisis)
asignaciones_3x3 <- function() {
  out <- list()
  for (g1 in combn(9, 3, simplify = FALSE)) {
    rest <- setdiff(1:9, g1)
    for (g2 in combn(rest, 3, simplify = FALSE)) {
      z <- rep(NIVELES[3], 9); z[g1] <- NIVELES[1]; z[g2] <- NIVELES[2]; out[[length(out) + 1L] ] <- z
    }
  }
  do.call(rbind, out)
}
obs_etiquetas <- as.character(DATOS$ITS2$meta_parcela$Cobertura)
stopifnot(identical(DATOS$ITS2$meta_parcela$ParcelaUID, DATOS$`16S`$meta_parcela$ParcelaUID))
asig <- asignaciones_3x3()
nulas <- asig[!apply(asig, 1, function(z) all(z == obs_etiquetas)), , drop = FALSE]
set.seed(SEMILLA + 3000L)
nulas <- nulas[sample.int(nrow(nulas), min(NPERM, nrow(nulas))), , drop = FALSE]

# ===================================================================== etapa 1
archivo_obs <- file.path(DIR_SAL, "etapa1_observado.rds")
if (ETAPA %in% c("todo", "observado") || !file.exists(archivo_obs)) {
  msg("Etapa 1: validación observada (4 clasificadores, 2 marcadores)")
  obs <- lapply(names(DATOS), function(m) lopo(m, obs_etiquetas, guardar_modelos = TRUE))
  names(obs) <- names(DATOS)
  pred_obs <- rbindlist(lapply(obs, `[[`, "pred"))
  met_obs <- metricas(pred_obs)
  seleccion <- rbindlist(lapply(names(obs), function(m) rbindlist(lapply(seq_along(obs[[m]]$parcelas), function(i)
    data.table(Marcador = m, Parcela_excluida = obs[[m]]$parcelas[i], Variable = obs[[m]]$res[[i]]$fold$vars)))))
  # verificación frente al análisis original de la tesis
  ref_pred <- fread(file.path(BASE, "referencia", "O3_RF_predicciones_LOPO.tsv"))
  ref_sel <- fread(file.path(BASE, "referencia", "O3_RF_seleccion_por_fold.tsv"))
  cmp <- merge(pred_obs[Modelo == "RF"], ref_pred, by = c("Marcador", "ParcelaUID"), suffixes = c("", "_ref"))
  dif_prob <- cmp[, max(abs(c(Bosque - Bosque_ref, Cacao - Cacao_ref, Caucho - Caucho_ref)))]
  sel_igual <- all(sapply(split(seleccion, by = c("Marcador", "Parcela_excluida")), function(s) {
    r <- ref_sel[Marcador == s$Marcador[1] & Parcela_excluida == s$Parcela_excluida[1], Variable]
    setequal(r, s$Variable)
  }))
  verif <- data.table(Comprobacion = c("Seleccion de generos igual a la tesis",
                                       "Maxima diferencia de probabilidad RF frente a la tesis"),
                      Resultado = c(as.character(sel_igual), format(dif_prob, digits = 4)))
  print(verif); print(met_obs)
  fwrite(pred_obs, file.path(DIR_SAL, "predicciones_LOPO.tsv"), sep = "\t")
  fwrite(met_obs, file.path(DIR_SAL, "metricas_observadas.tsv"), sep = "\t")
  fwrite(seleccion, file.path(DIR_SAL, "seleccion_por_fold.tsv"), sep = "\t")
  fwrite(verif, file.path(DIR_SAL, "verificacion_frente_a_tesis.tsv"), sep = "\t")
  saveRDS(list(obs = obs, pred = pred_obs, metricas = met_obs), archivo_obs)
}
obs_all <- readRDS(archivo_obs)

# ===================================================================== etapa 2
archivo_perm <- file.path(DIR_SAL, "etapa2_permutaciones.rds")
if (ETAPA %in% c("todo", "permutaciones")) {
  msg("Etapa 2: ", nrow(nulas), " permutaciones x 2 marcadores con ", CORES, " núcleos")
  nulo <- rbindlist(lapply(names(DATOS), function(m) {
    rbindlist(aplicar(seq_len(nrow(nulas)), function(k) {
      met <- metricas(lopo(m, nulas[k, ])$pred)
      met[, Permutacion := k]; met
    }))
  }))
  met_obs <- obs_all$metricas
  prueba <- nulo[met_obs, on = .(Marcador, Modelo), .(
    Permutaciones = .N,
    Exactitud_observada = i.Exactitud[1], Exactitud_nula_media = mean(Exactitud),
    p_exactitud = (1 + sum(Exactitud >= i.Exactitud[1] - 1e-12)) / (.N + 1),
    Brier_observado = i.Brier_multiclase[1], Brier_nulo_medio = mean(Brier_multiclase),
    p_Brier = (1 + sum(Brier_multiclase <= i.Brier_multiclase[1] + 1e-12)) / (.N + 1)),
    by = .EACHI]
  print(prueba)
  fwrite(nulo, file.path(DIR_SAL, "distribucion_nula.tsv"), sep = "\t")
  fwrite(prueba, file.path(DIR_SAL, "prueba_permutacion.tsv"), sep = "\t")
  saveRDS(list(nulo = nulo, prueba = prueba), archivo_perm)
}

# ===================================================================== etapa 3
if (ETAPA %in% c("todo", "shap")) {
  msg("Etapa 3: SHAP con DALEX (B = ", B_SHAP, ") para ", paste(MODELOS, collapse = ", "))
  shap <- rbindlist(lapply(names(obs_all$obs), function(m) {
    o <- obs_all$obs[[m]]
    rbindlist(lapply(seq_along(o$parcelas), function(i) {
      f <- o$res[[i]]$fold; mods <- o$res[[i]]$mods
      clase <- obs_etiquetas[i]
      fun <- list(
        RF = function(mod, nd) predecir(mods, nd)$RF[, clase],
        RL = function(mod, nd) predecir(mods, nd)$RL[, clase],
        SVM = function(mod, nd) predecir(mods, nd)$SVM[, clase],
        Consenso = function(mod, nd) predecir(mods, nd)$Consenso[, clase])
      rbindlist(lapply(MODELOS, function(mo) {
        expl <- DALEX::explain(mods, data = f$train_x, y = as.numeric(f$y == clase),
                               predict_function = fun[[mo]], label = mo, verbose = FALSE)
        rbindlist(aplicar(seq_len(nrow(f$test_x)), function(j) {
          set.seed(SEMILLA_MARCADOR[[m]] + 10000L + 100L * i + j)
          z <- as.data.table(DALEX::predict_parts(expl, new_observation = f$test_x[j, , drop = FALSE],
                                                  type = "shap", B = B_SHAP))
          z <- z[!variable %in% c("_baseline_", "_full_model_")]
          col <- if ("variable_name" %in% names(z)) "variable_name" else "variable"
          z <- z[, .(SHAP = mean(contribution)), by = .(Variable_modelo = get(col))]
          z <- merge(z, f$mapa, by = "Variable_modelo")
          z[, `:=`(Marcador = m, Modelo = mo, Parcela_excluida = o$parcelas[i],
                   SampleID = f$ids_test[j], Cobertura_objetivo = clase)]
          z
        }))
      }))
    }))
  }))
  parc <- shap[, .(SHAP = mean(SHAP)), by = .(Marcador, Modelo, Parcela_excluida, Cobertura_objetivo, Variable)]
  resumen <- parc[, .(SHAP_medio = mean(SHAP), SHAP_abs_medio = mean(abs(SHAP)),
                      Parcelas_seleccionado = .N), by = .(Marcador, Modelo, Cobertura_objetivo, Variable)]
  top <- resumen[order(-SHAP_abs_medio), head(.SD, 4L), by = .(Marcador, Modelo, Cobertura_objetivo)]
  concord <- top[Modelo != "Consenso", .(Modelos_en_top4 = uniqueN(Modelo),
                                         Modelos = paste(sort(unique(Modelo)), collapse = ", ")),
                 by = .(Marcador, Cobertura_objetivo, Variable)][order(Marcador, Cobertura_objetivo, -Modelos_en_top4)]
  fwrite(shap, file.path(DIR_SAL, "shap_crudo.tsv"), sep = "\t")
  fwrite(parc, file.path(DIR_SAL, "shap_parcela.tsv"), sep = "\t")
  fwrite(resumen, file.path(DIR_SAL, "shap_resumen.tsv"), sep = "\t")
  fwrite(top, file.path(DIR_SAL, "shap_top4_por_modelo.tsv"), sep = "\t")
  fwrite(concord, file.path(DIR_SAL, "shap_concordancia_entre_modelos.tsv"), sep = "\t")
  saveRDS(list(crudo = shap, parcela = parc, resumen = resumen, top = top, concordancia = concord,
               B = B_SHAP), file.path(DIR_SAL, "etapa3_shap.rds"))
}
writeLines(capture.output(sessionInfo()), file.path(DIR_SAL, "sessionInfo.txt"))
msg("Terminado. Resultados en ", DIR_SAL)
