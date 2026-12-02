source("Analisis/00_comun/setup.R")
requerir_paquetes(c("data.table", "ggplot2", "patchwork", "piecewiseSEM", "MASS"))
SALIDA_O2 <- crear_salida("Objetivo_2")
base_o2 <- readRDS(file.path(SALIDA_O2$objetos, "O2_base_analitica.rds"))

ajustar_sem <- function(marcador) {
  pc <- base_o2$pcoa[Marcador == marcador, .(ParcelaUID, PCoA1 = Eje1, VarEje1)]
  dat <- merge(base_o2$suelos[, .(ParcelaUID, Cobertura, CO = `CO (%)`)], pc,
               by = "ParcelaUID")
  dat[, Cobertura := stats::relevel(factor(Cobertura), ref = "Bosque")]
  m_med <- stats::lm(CO ~ Cobertura, data = dat)
  m_com <- stats::lm(PCoA1 ~ Cobertura + CO, data = dat)
  sem <- piecewiseSEM::psem(m_med, m_com, data = as.data.frame(dat))

  extraer <- function(m, respuesta) {
    cf <- summary(m)$coefficients
    ci <- confint(m)
    data.table::data.table(
      Marcador = marcador, Respuesta = respuesta, Predictor = rownames(cf),
      Estimacion = cf[, "Estimate"], EE = cf[, "Std. Error"],
      t = cf[, "t value"], p = cf[, "Pr(>|t|)"],
      IC95_inf = ci[, 1], IC95_sup = ci[, 2], gl_residuales = df.residual(m)
    )
  }
  coef <- data.table::rbindlist(list(extraer(m_med, "CO"), extraer(m_com, "PCoA1")))

  # Efectos indirectos aproximados mediante simulacion paramétrica de los coeficientes.
  set.seed(SEMILLA + ifelse(marcador == "ITS2", 1L, 2L))
  ndraw <- 20000L
  dm <- MASS::mvrnorm(ndraw, coef(m_med), vcov(m_med))
  dc <- MASS::mvrnorm(ndraw, coef(m_com), vcov(m_com))
  contrastes <- c("CoberturaCacao", "CoberturaCaucho")
  indirectos <- data.table::rbindlist(lapply(contrastes, function(ct) {
    prod <- dm[, ct] * dc[, "CO"]
    data.table::data.table(
      Marcador = marcador, Contraste = sub("Cobertura", "", ct),
      Efecto_indirecto = coef(m_med)[ct] * coef(m_com)["CO"],
      IC95_inf = unname(stats::quantile(prod, 0.025)),
      IC95_sup = unname(stats::quantile(prod, 0.975)),
      Probabilidad_mismo_signo = max(mean(prod > 0), mean(prod < 0)),
      Metodo = "Simulacion parametrica aproximada", Simulaciones = ndraw
    )
  }))

  loo <- data.table::rbindlist(lapply(seq_len(nrow(dat)), function(i) {
    d <- dat[-i]
    a <- coef(lm(CO ~ Cobertura, data = d))
    b <- coef(lm(PCoA1 ~ Cobertura + CO, data = d))["CO"]
    data.table::data.table(
      Marcador = marcador, Parcela_excluida = dat$ParcelaUID[i],
      Contraste = c("Cacao", "Caucho"),
      Efecto_indirecto = c(a["CoberturaCacao"], a["CoberturaCaucho"]) * b
    )
  }))

  ajuste <- data.table::data.table(
    Marcador = marcador,
    Ecuacion = c("CO ~ Cobertura", "PCoA1 ~ Cobertura + CO"),
    R2 = c(summary(m_med)$r.squared, summary(m_com)$r.squared),
    R2_ajustado = c(summary(m_med)$adj.r.squared, summary(m_com)$adj.r.squared),
    gl_residuales = c(df.residual(m_med), df.residual(m_com)),
    Varianza_PCoA1_porcentaje = unique(dat$VarEje1)[1],
    Modelo_saturado = TRUE
  )

  list(datos = dat, mediador = m_med, comunidad = m_com, psem = sem,
       coeficientes = coef, indirectos = indirectos, loo = loo, ajuste = ajuste)
}

res <- lapply(c("ITS2", "16S"), ajustar_sem)
names(res) <- c("ITS2", "16S")
coef_tab <- data.table::rbindlist(lapply(res, `[[`, "coeficientes"))
ind_tab <- data.table::rbindlist(lapply(res, `[[`, "indirectos"))
loo_tab <- data.table::rbindlist(lapply(res, `[[`, "loo"))
ajuste_tab <- data.table::rbindlist(lapply(res, `[[`, "ajuste"))
guardar_tabla(coef_tab, "O2_SEM_CO_sensibilidad_coeficientes", "Objetivo_2")
guardar_tabla(ind_tab, "O2_SEM_CO_sensibilidad_efectos_indirectos", "Objetivo_2")
guardar_tabla(loo_tab, "O2_SEM_CO_sensibilidad_LOO", "Objetivo_2")
guardar_tabla(ajuste_tab, "O2_SEM_CO_sensibilidad_ajuste", "Objetivo_2")

plot_df <- coef_tab[Predictor != "(Intercept)"]
plot_df[, Ruta := data.table::fifelse(Respuesta == "CO",
  paste0(gsub("Cobertura", "", Predictor), " vs Bosque -> CO"),
  data.table::fifelse(Predictor == "CO", "CO -> gradiente composicional",
          paste0(gsub("Cobertura", "", Predictor), " vs Bosque -> gradiente composicional")))]
p1 <- ggplot2::ggplot(plot_df, ggplot2::aes(Estimacion, Ruta, colour = Marcador)) +
  ggplot2::geom_vline(xintercept = 0, colour = "grey60", linetype = 2) +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = IC95_inf, xmax = IC95_sup), height = 0.15,
                          position = ggplot2::position_dodge(width = 0.45)) +
  ggplot2::geom_point(position = ggplot2::position_dodge(width = 0.45), size = 2.5) +
  ggplot2::scale_colour_manual(values = c(ITS2 = "#CC79A7", `16S` = "#0072B2")) +
  ggplot2::labs(title = "Coeficientes de las ecuaciones del modelo de rutas",
                x = "Coeficiente no estandarizado (IC 95%)", y = NULL) + tema_tesis()
p2 <- ggplot2::ggplot(ind_tab, ggplot2::aes(Efecto_indirecto, Contraste, colour = Marcador)) +
  ggplot2::geom_vline(xintercept = 0, colour = "grey60", linetype = 2) +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = IC95_inf, xmax = IC95_sup), height = 0.15,
                          position = ggplot2::position_dodge(width = 0.45)) +
  ggplot2::geom_point(position = ggplot2::position_dodge(width = 0.45), size = 2.5) +
  ggplot2::scale_colour_manual(values = c(ITS2 = "#CC79A7", `16S` = "#0072B2")) +
  ggplot2::labs(title = "Efectos indirectos cobertura -> CO -> composicion",
                subtitle = "Intervalos aproximados; n = 9 parcelas",
                x = "Producto de coeficientes (IC 95%)", y = "Contraste frente a bosque") + tema_tesis()
fig <- p1 / p2 + patchwork::plot_annotation(tag_levels = "A")
guardar_figura(fig, "Figura_O2_S04_SEM_CO_sensibilidad", 22, 20, objetivo = "Objetivo_2")
saveRDS(res, file.path(SALIDA_O2$objetos, "O2_SEM_CO_sensibilidad.rds"))
message("Sensibilidad del SEM con CO terminada.")
