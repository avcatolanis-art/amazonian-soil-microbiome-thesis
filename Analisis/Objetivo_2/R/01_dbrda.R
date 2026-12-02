source("Analisis/00_comun/setup.R")
requerir_paquetes(c("data.table", "vegan", "ggplot2", "patchwork", "ggrepel"))
SALIDA_O2 <- crear_salida("Objetivo_2")
VARIANTE_O2 <- Sys.getenv("O2_VARIANTE", "")
SUFIJO_O2 <- if (nzchar(VARIANTE_O2)) paste0("_", VARIANTE_O2) else ""
nombre_o2 <- function(x) paste0(x, SUFIJO_O2)
ARCHIVO_BASE_O2 <- Sys.getenv("O2_BASE_ARCHIVO", "O2_base_analitica.rds")
base_o2 <- readRDS(file.path(SALIDA_O2$objetos, ARCHIVO_BASE_O2))

preparar_ambiente <- function(distancia, suelos) {
  ids <- attr(distancia, "Labels")
  z <- data.table::as.data.table(suelos)[match(ids, ParcelaUID)]
  data.frame(
    ParcelaUID = z$ParcelaUID,
    Cobertura = factor(z$Cobertura, levels = c("Bosque", "Cacao", "Caucho")),
    pH = z[["pH (1:1)"]], BT = z[["BT (cmol(+)/kg)"]],
    P = z[["P disponible (mg/kg)"]], CO = z[["CO (%)"]]
  )
}

extraer_prueba <- function(x, marcador, tipo) {
  d <- as.data.frame(x)
  rn <- rownames(d)
  data.table::data.table(
    Marcador = marcador, Prueba = tipo, Termino = rn,
    Df = d$Df, Varianza = d$Variance, F = d$F,
    p = d$`Pr(>F)`, n_permutaciones = 9999L
  )
}

ajustar_marcador <- function(marcador) {
  distancia <- base_o2$distancias[[marcador]]
  ambiente <- preparar_ambiente(distancia, base_o2$suelos)
  set.seed(SEMILLA)
  mod <- vegan::dbrda(distancia ~ pH + BT, data = ambiente, add = "lingoes")
  global <- anova(mod, permutations = 9999)
  marginal <- anova(mod, by = "margin", permutations = 9999)
  r2 <- vegan::RsquareAdj(mod)
  vif <- vegan::vif.cca(mod)

  mod_p <- vegan::dbrda(distancia ~ log10(P), data = ambiente, add = "lingoes")
  set.seed(SEMILLA + 10L)
  prueba_p <- anova(mod_p, permutations = 9999)
  r2p <- vegan::RsquareAdj(mod_p)

  prueba <- data.table::rbindlist(list(
    extraer_prueba(global, marcador, "Modelo global pH + BT"),
    extraer_prueba(marginal, marcador, "Efectos marginales pH + BT"),
    extraer_prueba(prueba_p, marcador, "Complementario log10(P)")
  ), fill = TRUE)
  resumen <- data.table::data.table(
    Marcador = marcador,
    Modelo = c("pH + BT", "log10(P)"),
    R2 = c(r2$r.squared, r2p$r.squared),
    R2_ajustado = c(r2$adj.r.squared, r2p$adj.r.squared),
    n_parcelas = 9L
  )
  tabla_vif <- data.table::data.table(Marcador = marcador, Variable = names(vif), VIF = as.numeric(vif))

  # Sensibilidad: estabilidad del R2 ajustado al excluir una parcela.
  loo <- lapply(seq_len(nrow(ambiente)), function(i) {
    m <- as.matrix(distancia)[-i, -i, drop = FALSE]
    fit <- vegan::dbrda(as.dist(m) ~ pH + BT, data = ambiente[-i, ], add = "lingoes")
    rr <- vegan::RsquareAdj(fit)
    data.table::data.table(
      Marcador = marcador, Parcela_excluida = ambiente$ParcelaUID[i],
      Cobertura_excluida = as.character(ambiente$Cobertura[i]),
      R2 = rr$r.squared, R2_ajustado = rr$adj.r.squared
    )
  })
  loo <- data.table::rbindlist(loo)

  sitios <- as.data.frame(vegan::scores(mod, display = "sites", choices = 1:2, scaling = 2))
  sitios$ParcelaUID <- ambiente$ParcelaUID
  sitios$Cobertura <- ambiente$Cobertura
  names(sitios)[1:2] <- c("dbRDA1", "dbRDA2")
  bp <- as.data.frame(vegan::scores(mod, display = "bp", choices = 1:2, scaling = 2))
  bp$Variable <- rownames(bp)
  names(bp)[1:2] <- c("dbRDA1", "dbRDA2")
  eig <- mod$CCA$eig
  var1 <- if (length(eig)) 100 * eig[1] / sum(eig) else 0
  var2 <- if (length(eig) > 1) 100 * eig[2] / sum(eig) else 0

  mult <- if (nrow(bp)) min(
    diff(range(sitios$dbRDA1)) / max(diff(range(bp$dbRDA1)), 1e-8),
    diff(range(sitios$dbRDA2)) / max(diff(range(bp$dbRDA2)), 1e-8)
  ) * 0.65 else 1
  bp$dbRDA1 <- bp$dbRDA1 * mult
  bp$dbRDA2 <- bp$dbRDA2 * mult

  p <- ggplot2::ggplot(sitios, ggplot2::aes(dbRDA1, dbRDA2, colour = Cobertura)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.3) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey75", linewidth = 0.3) +
    ggplot2::geom_point(size = 3) +
    ggrepel::geom_text_repel(ggplot2::aes(label = ParcelaUID), size = 3, show.legend = FALSE) +
    ggplot2::geom_segment(data = bp, ggplot2::aes(x = 0, y = 0, xend = dbRDA1, yend = dbRDA2),
      inherit.aes = FALSE, arrow = grid::arrow(length = grid::unit(0.16, "cm")), colour = "#333333") +
    ggplot2::geom_text(data = bp, ggplot2::aes(dbRDA1, dbRDA2, label = Variable),
      inherit.aes = FALSE, fontface = "bold", size = 3, vjust = -0.5) +
    ggplot2::scale_colour_manual(values = PALETA_COBERTURA, drop = FALSE) +
    ggplot2::labs(title = marcador,
      subtitle = sprintf("R2 ajustado = %.3f; p global = %.4f", r2$adj.r.squared, global$`Pr(>F)`[1]),
      x = sprintf("dbRDA1 (%.1f%% restringida)", var1),
      y = sprintf("dbRDA2 (%.1f%% restringida)", var2)) + tema_tesis()

  list(modelo = mod, modelo_p = mod_p, pruebas = prueba, resumen = resumen,
       vif = tabla_vif, loo = loo, sitios = sitios, biplot = bp, figura = p)
}

resultados <- lapply(c("ITS2", "16S"), ajustar_marcador)
names(resultados) <- c("ITS2", "16S")
guardar_tabla(data.table::rbindlist(lapply(resultados, `[[`, "pruebas"), fill = TRUE),
              nombre_o2("O2_dbrda_pruebas"), "Objetivo_2")
guardar_tabla(data.table::rbindlist(lapply(resultados, `[[`, "resumen")),
              nombre_o2("O2_dbrda_resumen"), "Objetivo_2")
guardar_tabla(data.table::rbindlist(lapply(resultados, `[[`, "vif")),
              nombre_o2("O2_dbrda_VIF"), "Objetivo_2")
guardar_tabla(data.table::rbindlist(lapply(resultados, `[[`, "loo")),
              nombre_o2("O2_dbrda_sensibilidad_LOO"), "Objetivo_2")

fig <- resultados$ITS2$figura + resultados$`16S`$figura + patchwork::plot_annotation(tag_levels = "A")
guardar_figura(fig, nombre_o2("Figura_O2_01_dbRDA_suelo"), 25, 12, objetivo = "Objetivo_2")
saveRDS(resultados, file.path(SALIDA_O2$objetos, paste0(nombre_o2("O2_dbrda_resultados"), ".rds")))
message("dbRDA terminada.")
