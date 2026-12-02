source(file.path("Analisis", "00_comun", "setup.R"))
source(file.path("Analisis", "00_comun", "cargar.R"))

requerir_paquetes(c("data.table", "ggplot2", "iNEXT"))
mensaje_inicio("Objetivo 1 - diversidad alfa")

N_BOOT_ALFA <- as.integer(Sys.getenv("TESIS_NBOOT_ALFA", "1000"))
N_BOOT_CURVAS <- as.integer(Sys.getenv("TESIS_NBOOT_CURVAS", "1000"))
N_NUDOS_CURVA <- 40L
N_CORES_ALFA <- as.integer(Sys.getenv(
  "TESIS_N_CORES",
  as.character(max(1L, min(12L, parallel::detectCores(logical = TRUE) - 1L)))
))
if (!is.finite(N_CORES_ALFA) || N_CORES_ALFA < 1L) stop("TESIS_N_CORES no es valido.")

lista_abundancias <- function(matriz) {
  out <- lapply(seq_len(nrow(matriz)), function(i) {
    x <- as.numeric(matriz[i, ])
    x[x > 0]
  })
  names(out) <- rownames(matriz)
  out
}

procesar_alfa <- function(matriz, meta, marcador) {
  message(marcador, ": calculando cobertura y numeros de Hill (bootstrap = ",
          N_BOOT_ALFA, ").")
  abund <- lista_abundancias(matriz)
  info <- data.table::as.data.table(iNEXT::DataInfo(abund, datatype = "abundance"))
  cobertura_objetivo <- min(info$SC)

  message(marcador, ": procesamiento paralelo con ", N_CORES_ALFA, " nucleos.")
  worker <- function(id) {
    # Semilla propia por submuestra: el resultado no depende del nucleo que la procese.
    set.seed(semilla_marcador + match(id, names(abund)))
    est <- iNEXT::estimateD(
      setNames(list(abund[[id]]), id), q = c(0, 1, 2),
      datatype = "abundance", base = "coverage", level = cobertura_objetivo,
      nboot = N_BOOT_ALFA, conf = 0.95
    )
    z <- iNEXT::iNEXT(
      setNames(list(abund[[id]]), id), q = c(0, 1, 2),
      datatype = "abundance", endpoint = 2 * sum(abund[[id]]),
      knots = N_NUDOS_CURVA, se = TRUE, conf = 0.95, nboot = N_BOOT_CURVAS
    )
    list(est = est, curva = z$iNextEst$size_based)
  }
  semilla_marcador <- SEMILLA + ifelse(marcador == "ITS2", 1000L, 2000L)
  if (N_CORES_ALFA > 1L) {
    cl <- parallel::makeCluster(N_CORES_ALFA)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterExport(
      cl,
      c("abund", "cobertura_objetivo", "N_BOOT_ALFA", "N_BOOT_CURVAS",
        "N_NUDOS_CURVA", "semilla_marcador", "worker"),
      envir = environment()
    )
    parallel::clusterEvalQ(cl, library(iNEXT))
    calculos <- parallel::parLapplyLB(cl, names(abund), worker)
    parallel::stopCluster(cl)
    # Evita intentar cerrar dos veces el cluster al salir normalmente.
    on.exit(NULL, add = FALSE)
  } else {
    calculos <- lapply(names(abund), worker)
  }
  est <- data.table::rbindlist(lapply(calculos, `[[`, "est"),
                                    use.names = TRUE, fill = TRUE)
  curvas <- data.table::rbindlist(lapply(calculos, `[[`, "curva"),
                                       use.names = TRUE, fill = TRUE)

  info[, `:=`(Marcador = marcador, Cobertura_objetivo = cobertura_objetivo)]
  est[, Marcador := marcador]
  curvas[, Marcador := marcador]

  meta_min <- meta[, .(SampleID, Cobertura, ParcelaUID, Replica)]
  est <- merge(est, meta_min, by.x = "Assemblage", by.y = "SampleID", all.x = TRUE)
  curvas <- merge(curvas, meta_min, by.x = "Assemblage", by.y = "SampleID", all.x = TRUE)
  info <- merge(info, meta_min, by.x = "Assemblage", by.y = "SampleID", all.x = TRUE)

  list(info = info, estimaciones = est, curvas = curvas,
       cobertura_objetivo = cobertura_objetivo)
}

alfa_its <- procesar_alfa(conteos_ITS2, meta_ITS2, "ITS2")
alfa_16s <- procesar_alfa(conteos_16S, meta_16S, "16S")

info <- data.table::rbindlist(list(alfa_its$info, alfa_16s$info), fill = TRUE)
estimaciones <- data.table::rbindlist(
  list(alfa_its$estimaciones, alfa_16s$estimaciones), fill = TRUE
)
curvas <- data.table::rbindlist(list(alfa_its$curvas, alfa_16s$curvas), fill = TRUE)

etiqueta_q <- c(`0` = "q = 0: riqueza", `1` = "q = 1: exp(Shannon)",
                `2` = "q = 2: inv. Simpson")
estimaciones[, Indice := factor(etiqueta_q[as.character(Order.q)],
                                levels = unname(etiqueta_q))]
curvas[, Indice := factor(etiqueta_q[as.character(Order.q)],
                          levels = unname(etiqueta_q))]

# Promedio de diversidad local de submuestras dentro de parcela.
alfa_parcela <- estimaciones[, .(
  Diversidad = mean(qD),
  n_submuestras = .N,
  Cobertura_objetivo = mean(SC)
), by = .(Marcador, Order.q, Indice, Cobertura, ParcelaUID)]

alfa_resumen <- alfa_parcela[, .(
  n_parcelas = .N,
  Media = mean(Diversidad),
  DE = stats::sd(Diversidad),
  Minimo = min(Diversidad),
  Maximo = max(Diversidad)
), by = .(Marcador, Order.q, Indice, Cobertura)]

pruebas <- alfa_parcela[, {
  z <- prueba_f_exacta(Diversidad, Cobertura)
  .(F = z$F, R2 = z$R2, p = z$p, n_asignaciones = z$n_asignaciones)
}, by = .(Marcador, Order.q, Indice)]
pruebas[, Familia := ifelse(Order.q == 1, "Principal_q1", "Complementaria_q0_q2")]
pruebas[, p_ajustada := stats::p.adjust(p, method = "holm"), by = Familia]

pares <- combn(levels(metadata$Cobertura), 2, simplify = FALSE)
contrastes <- alfa_parcela[, data.table::rbindlist(lapply(pares, function(par) {
  medias <- tapply(Diversidad, Cobertura, mean)
  data.table::data.table(
    Contraste = paste(par[1], "-", par[2]),
    Diferencia = unname(medias[par[1]] - medias[par[2]]),
    Razon = unname(medias[par[1]] / medias[par[2]])
  )
})), by = .(Marcador, Order.q, Indice)]

guardar_tabla(info, "O1_alfa_completitud_submuestra")
guardar_tabla(estimaciones, "O1_alfa_Hill_submuestra_Ccomun")
guardar_tabla(alfa_parcela, "O1_alfa_Hill_parcela")
guardar_tabla(alfa_resumen, "O1_alfa_resumen_cobertura")
guardar_tabla(pruebas, "O1_alfa_pruebas_exactas")
guardar_tabla(contrastes, "O1_alfa_contrastes_descriptivos")

graf_alfa <- ggplot2::ggplot(
  alfa_parcela,
  ggplot2::aes(x = Cobertura, y = Diversidad, colour = Cobertura)
) +
  ggplot2::geom_point(size = 2.2, position = ggplot2::position_jitter(width = 0.06, height = 0)) +
  ggplot2::stat_summary(fun = mean, geom = "crossbar", width = 0.45,
                        linewidth = 0.45, colour = "black") +
  ggplot2::stat_summary(fun.data = ggplot2::mean_sdl, fun.args = list(mult = 1),
                        geom = "errorbar", width = 0.16, colour = "black",
                        linewidth = 0.35) +
  ggplot2::facet_grid(Marcador ~ Indice, scales = "free_y") +
  ggplot2::scale_colour_manual(values = PALETA_COBERTURA) +
  ggplot2::labs(x = NULL, y = "Diversidad estandarizada por cobertura de muestra") +
  tema_tesis(9) +
  ggplot2::theme(legend.position = "none", axis.text.x = ggplot2::element_text(angle = 25, hjust = 1))
guardar_figura(graf_alfa, "O1_F01_diversidad_alfa", ancho = 22, alto = 14)

# Curvas organizadas por parcela; una figura por marcador e indice evita
# superponer 40 o mas lineas en un solo panel.
for (marcador in c("ITS2", "16S")) {
  for (q in 0:2) {
    dat <- curvas[Marcador == marcador & Order.q == q]
    g <- ggplot2::ggplot(
      dat,
      ggplot2::aes(x = m, y = qD, colour = Cobertura)
    ) +
      ggplot2::geom_ribbon(
        data = dat[Method != "Observed"],
        ggplot2::aes(
          ymin = qD.LCL, ymax = qD.UCL,
          group = interaction(Assemblage, Method), fill = Cobertura
        ),
        colour = NA, alpha = 0.06, show.legend = FALSE
      ) +
      ggplot2::geom_line(
        data = dat[Method != "Observed"],
        ggplot2::aes(group = interaction(Assemblage, Method), linetype = Method),
        linewidth = 0.45, alpha = 0.85
      ) +
      ggplot2::geom_point(
        data = dat[Method == "Observed"], size = 0.9, show.legend = FALSE
      ) +
      ggplot2::facet_wrap(~ ParcelaUID, scales = "free", ncol = 3) +
      ggplot2::scale_colour_manual(values = PALETA_COBERTURA) +
      ggplot2::scale_linetype_manual(values = c(
        Rarefaction = "solid", Observed = "solid", Extrapolation = "dashed"
      )) +
      ggplot2::labs(x = "Numero de lecturas", y = etiqueta_q[as.character(q)]) +
      tema_tesis(9)
    guardar_figura(
      g, sprintf("O1_FS_alfa_curvas_%s_q%s", marcador, q),
      ancho = 20, alto = 18
    )
  }
}

saveRDS(
  list(info = info, estimaciones_submuestra = estimaciones,
       estimaciones_parcela = alfa_parcela, resumen = alfa_resumen,
       pruebas = pruebas, contrastes = contrastes,
       parametros = list(nboot_estimaciones = N_BOOT_ALFA,
                         nboot_curvas = N_BOOT_CURVAS,
                         cobertura_ITS2 = alfa_its$cobertura_objetivo,
                         cobertura_16S = alfa_16s$cobertura_objetivo,
                         semilla = SEMILLA)),
  file.path(SALIDA$objetos, "O1_alfa_resultados.rds")
)

message("Diversidad alfa terminada.")
