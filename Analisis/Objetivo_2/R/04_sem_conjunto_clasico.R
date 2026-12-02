source("Analisis/00_comun/setup.R")
requerir_paquetes(c("data.table", "ggplot2", "piecewiseSEM"))
SALIDA_O2 <- crear_salida("Objetivo_2")
VARIANTE_O2 <- Sys.getenv("O2_VARIANTE", "")
SUFIJO_O2 <- if (nzchar(VARIANTE_O2)) paste0("_", VARIANTE_O2) else ""
nombre_o2 <- function(x) paste0(x, SUFIJO_O2)

suelo_o1 <- readRDS(file.path(RUTAS$analisis, "Objetivo_1", "resultados", "objetos",
                              "O1_suelos_resultados.rds"))
proc_o2 <- readRDS(file.path(SALIDA_O2$objetos,
                             paste0(nombre_o2("O2_procrustes_resultados"), ".rds")))

# El PC1 edafico ya aprobado en O1 integra pH, acidez intercambiable,
# CO, CIC, log10(P) y BT.
edafico <- data.table::copy(suelo_o1$scores)[, .(
  ParcelaUID, Cobertura,
  Gradiente_edafico = PC1
)]

# Compuesto observado de comunidad: centroide de las configuraciones Procrustes
# alineadas (cuatro dimensiones), seguido por el primer eje del consenso.
proc <- proc_o2$procrustes
consenso_4d <- (proc$X + proc$Yrot) / 2
pca_consenso <- stats::prcomp(consenso_4d, center = TRUE, scale. = FALSE)
score_conjunto <- pca_consenso$x[, 1]
proy_hongos <- as.numeric(proc$X %*% pca_consenso$rotation[, 1])
proy_bacterias <- as.numeric(proc$Yrot %*% pca_consenso$rotation[, 1])

# Fijar la orientacion frente a la primera dimension fungica; el signo no cambia
# ajuste, p ni magnitud de las relaciones.
if (stats::cor(score_conjunto, proc$X[, 1]) < 0) {
  score_conjunto <- -score_conjunto
  proy_hongos <- -proy_hongos
  proy_bacterias <- -proy_bacterias
  pca_consenso$rotation[, 1] <- -pca_consenso$rotation[, 1]
}
comunidad <- data.table::data.table(
  ParcelaUID = rownames(consenso_4d),
  Composicion_conjunta = as.numeric(score_conjunto),
  Proyeccion_ITS2 = proy_hongos,
  Proyeccion_16S = proy_bacterias
)
dat <- merge(edafico, comunidad, by = "ParcelaUID")
dat[, Cobertura := stats::relevel(factor(Cobertura), ref = "Bosque")]

m_edafico <- stats::lm(Gradiente_edafico ~ Cobertura, data = dat)
m_directo <- stats::lm(Composicion_conjunta ~ Cobertura, data = dat)
m_comunidad <- stats::lm(Composicion_conjunta ~ Gradiente_edafico, data = dat)
m_parcial <- stats::lm(Composicion_conjunta ~ Gradiente_edafico + Cobertura, data = dat)
modelo_sem <- piecewiseSEM::psem(m_edafico, m_comunidad, data = as.data.frame(dat))

extraer_coef <- function(modelo, respuesta) {
  sm <- summary(modelo)$coefficients
  ci <- stats::confint(modelo)
  data.table::data.table(
    Respuesta = respuesta, Predictor = rownames(sm),
    Estimacion = sm[, "Estimate"], EE = sm[, "Std. Error"],
    t = sm[, "t value"], p = sm[, "Pr(>|t|)"],
    IC95_inf = ci[, 1], IC95_sup = ci[, 2],
    gl_residuales = stats::df.residual(modelo)
  )
}
coeficientes <- data.table::rbindlist(list(
  extraer_coef(m_edafico, "Gradiente edafico PC1"),
  extraer_coef(m_comunidad, "Composicion conjunta PC1")
))

calcular_aicc <- function(m, n = stats::nobs(m)) {
  k <- attr(stats::logLik(m), "df")
  stats::AIC(m) + 2 * k * (k + 1) / (n - k - 1)
}
rmse_loo <- function(formula, datos) {
  pred <- vapply(seq_len(nrow(datos)), function(i) {
    stats::predict(stats::lm(formula, data = datos[-i]), newdata = datos[i])
  }, numeric(1))
  sqrt(mean((datos$Composicion_conjunta - pred)^2))
}
modelos_candidatos <- list(
  "Efecto directo" = m_directo,
  "Ruta edafica" = m_comunidad,
  "Mediacion parcial" = m_parcial
)
comparacion <- data.table::rbindlist(lapply(names(modelos_candidatos), function(nombre) {
  m <- modelos_candidatos[[nombre]]
  data.table::data.table(
    Modelo = nombre, Formula = paste(deparse(stats::formula(m)), collapse = " "),
    AIC = stats::AIC(m), AICc = calcular_aicc(m),
    RMSE_LOO = rmse_loo(stats::formula(m), dat),
    R2 = summary(m)$r.squared, R2_ajustado = summary(m)$adj.r.squared,
    Modelo_principal = nombre == "Ruta edafica"
  )
}))
prueba_ruta_directa <- stats::anova(m_comunidad, m_parcial)
prueba_separacion <- data.table::data.table(
  Ruta_omitida = "Cobertura -> composicion conjunta | gradiente edafico",
  F = prueba_ruta_directa$F[2], p = prueba_ruta_directa$`Pr(>F)`[2],
  gl_numerador = prueba_ruta_directa$Df[2], gl_denominador = stats::df.residual(m_parcial)
)

# Bootstrap estratificado: siempre conserva tres parcelas por cobertura.
set.seed(SEMILLA + 404L)
B <- 20000L
boot <- vector("list", B)
indices_cobertura <- split(seq_len(nrow(dat)), dat$Cobertura)
for (b in seq_len(B)) {
  ii <- unlist(lapply(indices_cobertura, sample, size = 3L, replace = TRUE), use.names = FALSE)
  db <- dat[ii]
  a <- stats::coef(stats::lm(Gradiente_edafico ~ Cobertura, data = db))
  cm <- stats::coef(stats::lm(Composicion_conjunta ~ Gradiente_edafico, data = db))
  boot[[b]] <- c(
    indirecto_Cacao = unname(a["CoberturaCacao"] * cm["Gradiente_edafico"]),
    indirecto_Caucho = unname(a["CoberturaCaucho"] * cm["Gradiente_edafico"])
  )
}
boot <- do.call(rbind, boot)
contrastes <- c("Cacao", "Caucho")
indirectos <- data.table::rbindlist(lapply(contrastes, function(ct) {
  a <- stats::coef(m_edafico)[paste0("Cobertura", ct)]
  b <- stats::coef(m_comunidad)["Gradiente_edafico"]
  z <- boot[, paste0("indirecto_", ct)]
  data.table::data.table(
    Contraste = paste0(ct, " vs Bosque"),
    Efecto_indirecto = unname(a * b),
    IC95_inf = unname(stats::quantile(z, 0.025, na.rm = TRUE)),
    IC95_sup = unname(stats::quantile(z, 0.975, na.rm = TRUE)),
    Proporcion_mismo_signo = max(mean(z > 0, na.rm = TRUE), mean(z < 0, na.rm = TRUE)),
    Metodo = "Bootstrap estratificado por cobertura", Simulaciones = B
  )
}))

# Influencia de parcelas sobre los tres caminos del modelo.
loo <- data.table::rbindlist(lapply(seq_len(nrow(dat)), function(i) {
  d <- dat[-i]
  a <- stats::coef(stats::lm(Gradiente_edafico ~ Cobertura, data = d))
  cm <- stats::coef(stats::lm(Composicion_conjunta ~ Gradiente_edafico, data = d))
  data.table::data.table(
    Parcela_excluida = dat$ParcelaUID[i],
    a_Cacao = a["CoberturaCacao"], a_Caucho = a["CoberturaCaucho"],
    b_Edafico_Comunidad = cm["Gradiente_edafico"],
    indirecto_Cacao = a["CoberturaCacao"] * cm["Gradiente_edafico"],
    indirecto_Caucho = a["CoberturaCaucho"] * cm["Gradiente_edafico"]
  )
}))

var_suelo <- 100 * suelo_o1$pca$sdev[1]^2 / sum(suelo_o1$pca$sdev^2)
var_consenso <- 100 * pca_consenso$sdev[1]^2 / sum(pca_consenso$sdev^2)
r_its <- stats::cor(dat$Composicion_conjunta, dat$Proyeccion_ITS2)
r_16s <- stats::cor(dat$Composicion_conjunta, dat$Proyeccion_16S)
r2_ed <- summary(m_edafico)$r.squared
diagnostico <- data.table::data.table(
  Indicador = c(
    "Varianza del PC1 edafico (%)", "Varianza del PC1 del consenso (%)",
    "Correlacion consenso-ITS2", "Correlacion consenso-16S",
    "R2 de gradiente edafico por cobertura", "VIF equivalente del gradiente frente a cobertura",
    "R2 composicion conjunta", "R2 ajustado composicion conjunta",
    "Grados de libertad residuales de la ecuacion final"
  ),
  Valor = c(var_suelo, var_consenso, r_its, r_16s, r2_ed, 1 / (1 - r2_ed),
            summary(m_comunidad)$r.squared, summary(m_comunidad)$adj.r.squared,
            stats::df.residual(m_comunidad))
)

guardar_tabla(dat, nombre_o2("O2_SEM_conjunto_datos"), "Objetivo_2")
guardar_tabla(coeficientes, nombre_o2("O2_SEM_conjunto_coeficientes"), "Objetivo_2")
guardar_tabla(indirectos, nombre_o2("O2_SEM_conjunto_efectos_indirectos"), "Objetivo_2")
guardar_tabla(loo, nombre_o2("O2_SEM_conjunto_sensibilidad_LOO"), "Objetivo_2")
guardar_tabla(diagnostico, nombre_o2("O2_SEM_conjunto_diagnostico"), "Objetivo_2")
guardar_tabla(comparacion, nombre_o2("O2_SEM_conjunto_comparacion_modelos"), "Objetivo_2")
guardar_tabla(prueba_separacion, nombre_o2("O2_SEM_conjunto_prueba_ruta_directa"), "Objetivo_2")

# La figura principal se exporta con 04d_figura_SEM_conjunto.R, despues de
# generar la comprobacion por reino. El ajuste no sobrescribe su presentacion.
saveRDS(list(
  datos = dat, gradiente_edafico = suelo_o1$pca, consenso = pca_consenso,
  procrustes = proc, modelo_edafico = m_edafico, modelo_comunidad = m_comunidad,
  modelo_directo = m_directo, modelo_parcial = m_parcial,
  psem = modelo_sem, coeficientes = coeficientes, indirectos = indirectos,
  sensibilidad_loo = loo, diagnostico = diagnostico,
  comparacion_modelos = comparacion, prueba_ruta_directa = prueba_separacion,
  parametros = list(ejes_procrustes = 4L, bootstrap = B, unidad = "parcela")
), file.path(SALIDA_O2$objetos, paste0(nombre_o2("O2_SEM_conjunto_resultados"), ".rds")))
message("SEM conjunto clasico terminado.")
