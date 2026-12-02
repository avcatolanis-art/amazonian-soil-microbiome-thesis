source(file.path("Analisis", "00_comun", "setup.R"))
source(file.path("Analisis", "00_comun", "cargar.R"))

requerir_paquetes(c("data.table", "ggplot2", "vegan", "patchwork", "scales"))
mensaje_inicio("Objetivo 1 - composicion y diversidad beta")

N_RAREFACCIONES <- as.integer(Sys.getenv("TESIS_N_RARE", "1000"))
N_SENSIBILIDAD <- as.integer(Sys.getenv("TESIS_N_SENS", "500"))
N_CORES <- as.integer(Sys.getenv(
  "TESIS_N_CORES",
  as.character(max(1L, min(4L, parallel::detectCores(logical = FALSE) - 1L)))
))
if (!is.finite(N_CORES) || N_CORES < 1L) stop("TESIS_N_CORES no es valido.")

promediar_por_parcela <- function(matriz, meta) {
  rel <- sweep(matriz, 1, rowSums(matriz), "/")
  parcelas <- unique(as.character(meta$ParcelaUID))
  grupo <- factor(meta$ParcelaUID, levels = parcelas)
  suma <- rowsum(rel, group = grupo, reorder = FALSE)
  n <- as.numeric(table(grupo))
  sweep(suma, 1, n, "/")
}

distancia_repetida <- function(matriz, meta, profundidad, iteraciones,
                               balance = NULL, semilla = SEMILLA) {
  if (any(rowSums(matriz) < profundidad)) {
    stop("Hay bibliotecas por debajo de la profundidad solicitada.")
  }
  parcelas <- unique(as.character(meta$ParcelaUID))
  ids_parcela <- split(seq_len(nrow(matriz)), factor(meta$ParcelaUID, levels = parcelas))

  worker <- function(i) {
    if (is.null(balance)) {
      idx <- seq_len(nrow(matriz))
    } else {
      idx <- unlist(lapply(ids_parcela, function(z) sample(z, balance)), use.names = FALSE)
    }
    rare <- vegan::rrarefy(matriz[idx, , drop = FALSE], sample = profundidad)
    rel <- sweep(rare, 1, rowSums(rare), "/")
    grupo <- factor(meta$ParcelaUID[idx], levels = parcelas)
    perfil <- rowsum(rel, group = grupo, reorder = FALSE)
    perfil <- sweep(perfil, 1, as.numeric(table(grupo)), "/")
    as.vector(vegan::vegdist(perfil, method = "bray"))
  }

  if (N_CORES > 1L) {
    cl <- parallel::makeCluster(N_CORES)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterSetRNGStream(cl, iseed = semilla)
    parallel::clusterExport(
      cl, c("matriz", "meta", "profundidad", "balance", "parcelas",
            "ids_parcela", "worker"), envir = environment()
    )
    parallel::clusterEvalQ(cl, library(vegan))
    reps <- parallel::parLapplyLB(cl, seq_len(iteraciones), worker)
  } else {
    set.seed(semilla)
    reps <- lapply(seq_len(iteraciones), worker)
  }
  reps <- do.call(rbind, reps)
  media <- colMeans(reps)
  d <- structure(
    media,
    Size = length(parcelas), Labels = parcelas, Diag = FALSE, Upper = FALSE,
    method = "bray", call = match.call(), class = "dist"
  )
  mitad <- floor(iteraciones / 2)
  convergencia <- data.table::data.table(
    iteraciones = iteraciones,
    profundidad = profundidad,
    balance_submuestras = if (is.null(balance)) NA_integer_ else balance,
    diferencia_media_mitades = mean(abs(colMeans(reps[seq_len(mitad), , drop = FALSE]) -
                                         colMeans(reps[(mitad + 1):iteraciones, , drop = FALSE]))),
    diferencia_maxima_mitades = max(abs(colMeans(reps[seq_len(mitad), , drop = FALSE]) -
                                          colMeans(reps[(mitad + 1):iteraciones, , drop = FALSE])))
  )
  list(dist = d, replicas = reps, convergencia = convergencia)
}

matriz_permutaciones_vegan <- function(grupo) {
  grupo <- factor(grupo, levels = c("Bosque", "Cacao", "Caucho"))
  asignaciones <- asignaciones_3x3()
  identidad <- apply(asignaciones, 1, function(z) all(z == as.character(grupo)))
  asignaciones <- asignaciones[!identidad, , drop = FALSE]
  p <- t(apply(asignaciones, 1, function(destino) {
    idx <- integer(length(grupo))
    for (nivel in levels(grupo)) {
      idx[which(grupo == nivel)] <- which(destino == nivel)
    }
    idx
  }))
  storage.mode(p) <- "integer"
  p
}

analizar_distancia <- function(d, meta_parcela, marcador, escenario) {
  meta_parcela <- meta_parcela[match(attr(d, "Labels"), ParcelaUID)]
  perms <- matriz_permutaciones_vegan(meta_parcela$Cobertura)
  ad <- vegan::adonis2(d ~ Cobertura, data = meta_parcela, permutations = perms)
  bd <- vegan::betadisper(
    d, group = meta_parcela$Cobertura, type = "median", bias.adjust = TRUE
  )
  pd <- vegan::permutest(bd, permutations = perms, pairwise = FALSE)
  tabla_bd <- pd$tab
  pruebas <- data.table::data.table(
    Marcador = marcador,
    Escenario = escenario,
    Prueba = c("PERMANOVA", "PERMDISP"),
    Estadistico = c(unname(ad$F[1]), unname(tabla_bd$F[1])),
    R2 = c(unname(ad$R2[1]), NA_real_),
    p = c(unname(ad$`Pr(>F)`[1]), unname(tabla_bd$`Pr(>F)`[1])),
    n_parcelas = nrow(meta_parcela),
    n_permutaciones = nrow(perms)
  )
  list(pruebas = pruebas, dispersion = bd)
}

preparar_meta_parcela <- function(meta) {
  unique(meta[, .(ParcelaUID, Cobertura)])[order(Cobertura, ParcelaUID)]
}

ejecutar_marcador <- function(matriz, meta, marcador, profundidad) {
  message(marcador, ": ", N_RAREFACCIONES, " rarefacciones a ", profundidad,
          " lecturas usando ", N_CORES, " nucleos.")
  # Orden comun de parcelas para que las matrices sean directamente comparables.
  mp <- preparar_meta_parcela(meta)
  idx <- order(match(meta$ParcelaUID, mp$ParcelaUID))
  matriz <- matriz[idx, , drop = FALSE]
  meta <- meta[idx]
  z <- distancia_repetida(matriz, meta, profundidad, N_RAREFACCIONES,
                          semilla = SEMILLA + ifelse(marcador == "ITS2", 10L, 20L))
  prueba <- analizar_distancia(z$dist, mp, marcador, "Principal")
  list(dist = z$dist, replicas = z$replicas, convergencia = z$convergencia,
       pruebas = prueba$pruebas, dispersion = prueba$dispersion,
       meta_parcela = mp, profundidad = profundidad)
}

beta_its <- ejecutar_marcador(conteos_ITS2, meta_ITS2, "ITS2", 7185L)
beta_16s <- ejecutar_marcador(conteos_16S, meta_16S, "16S", 1726L)

pruebas_principales <- data.table::rbindlist(list(beta_its$pruebas, beta_16s$pruebas))
pruebas_principales[Prueba == "PERMANOVA",
                    p_ajustada := stats::p.adjust(p, method = "holm")]
pruebas_principales[Prueba == "PERMDISP",
                    p_ajustada := stats::p.adjust(p, method = "holm")]

pcoa_tabla <- function(obj, marcador) {
  pc <- vegan::wcmdscale(obj$dist, k = 2, eig = TRUE, add = "lingoes")
  eig_pos <- pc$eig[pc$eig > 0]
  var <- 100 * eig_pos / sum(eig_pos)
  x <- data.table::data.table(
    ParcelaUID = rownames(pc$points),
    Eje1 = pc$points[, 1], Eje2 = pc$points[, 2],
    Marcador = marcador,
    VarEje1 = var[1], VarEje2 = var[2],
    Correccion_Lingoes = pc$ac
  )
  merge(x, obj$meta_parcela, by = "ParcelaUID", all.x = TRUE)
}

pcoa <- data.table::rbindlist(list(pcoa_tabla(beta_its, "ITS2"),
                                   pcoa_tabla(beta_16s, "16S")), fill = TRUE)

grafico_pcoa_marcador <- function(marcador) {
  dat <- pcoa[Marcador == marcador]
  ggplot2::ggplot(
    dat, ggplot2::aes(Eje1, Eje2, colour = Cobertura, label = ParcelaUID)
  ) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.3) +
    ggplot2::geom_point(size = 2.8) +
    ggplot2::geom_text(size = 2.5, nudge_y = 0.015, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = PALETA_COBERTURA) +
    ggplot2::labs(
      title = marcador,
      x = sprintf("PCoA 1 (%.1f %%)", dat$VarEje1[1]),
      y = sprintf("PCoA 2 (%.1f %%)", dat$VarEje2[1])
    ) +
    tema_tesis(10)
}
graf_pcoa <- grafico_pcoa_marcador("ITS2") + grafico_pcoa_marcador("16S") +
  patchwork::plot_layout(guides = "collect") +
  patchwork::plot_annotation(tag_levels = "A") &
  ggplot2::theme(legend.position = "bottom")
guardar_figura(graf_pcoa, "O1_F02_PCoA_Bray_Curtis", ancho = 20, alto = 10)

# Descripcion taxonomica en perfiles promedio de parcela, sin rarefaccion.
composicion_taxonomica <- function(matriz, meta, marcador) {
  tax <- cargar_taxonomia(marcador)
  filo <- trimws(as.character(tax$Phylum))
  filo[is.na(filo) | filo == "" | grepl("unknown|unclassified", filo, ignore.case = TRUE)] <-
    "Sin clasificacion"
  filo <- sub("^[A-Za-z]__", "", filo)
  perfil <- promediar_por_parcela(matriz, meta)
  por_filo <- t(rowsum(t(perfil), group = filo, reorder = FALSE))
  abund_media <- colMeans(por_filo)
  candidatos <- setdiff(names(sort(abund_media, decreasing = TRUE)), "Sin clasificacion")
  top <- head(candidatos, 8)
  grupo <- ifelse(colnames(por_filo) %in% top, colnames(por_filo),
                  ifelse(colnames(por_filo) == "Sin clasificacion",
                         "Sin clasificacion", "Otros"))
  final <- t(rowsum(t(por_filo), group = grupo, reorder = FALSE))
  x <- data.table::as.data.table(as.table(final))
  data.table::setnames(x, c("ParcelaUID", "Taxon", "Abundancia_relativa"))
  x[, Marcador := marcador]
  mp <- preparar_meta_parcela(meta)
  merge(x, mp, by = "ParcelaUID", all.x = TRUE)
}

tax_comp <- data.table::rbindlist(list(
  composicion_taxonomica(conteos_ITS2, meta_ITS2, "ITS2"),
  composicion_taxonomica(conteos_16S, meta_16S, "16S")
))
tax_comp[, ParcelaUID := factor(ParcelaUID,
                                levels = unique(tax_comp[order(Cobertura, ParcelaUID), ParcelaUID]))]
taxones <- setdiff(unique(tax_comp$Taxon), c("Otros", "Sin clasificacion"))
pal_tax <- setNames(scales::hue_pal()(length(taxones)), taxones)
pal_tax <- c(pal_tax, Otros = "#BDBDBD", `Sin clasificacion` = "#4D4D4D")

graf_tax <- ggplot2::ggplot(
  tax_comp,
  ggplot2::aes(x = ParcelaUID, y = Abundancia_relativa, fill = Taxon)
) +
  ggplot2::geom_col(width = 0.82) +
  ggplot2::facet_wrap(~ Marcador, ncol = 1) +
  ggplot2::scale_fill_manual(values = pal_tax) +
  ggplot2::scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                              expand = c(0, 0)) +
  ggplot2::labs(x = "Parcela", y = "Abundancia relativa") +
  tema_tesis(9) +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
guardar_figura(graf_tax, "O1_F03_composicion_taxonomica_filos", ancho = 22, alto = 16)

# Sensibilidad 1: abundancia relativa sin rarefaccion.
sensibilidad <- list()
for (marcador in c("ITS2", "16S")) {
  matriz <- if (marcador == "ITS2") conteos_ITS2 else conteos_16S
  meta <- if (marcador == "ITS2") meta_ITS2 else meta_16S
  mp <- preparar_meta_parcela(meta)
  idx <- order(match(meta$ParcelaUID, mp$ParcelaUID))
  perfil <- promediar_por_parcela(matriz[idx, , drop = FALSE], meta[idx])
  d <- vegan::vegdist(perfil, method = "bray")
  sensibilidad[[paste0(marcador, "_sin_rarefaccion")]] <- list(
    dist = d,
    pruebas = analizar_distancia(d, mp, marcador, "Abundancia relativa sin rarefaccion")$pruebas
  )
}

# Sensibilidad 2: 16S a 5.000 lecturas, conservando las nueve parcelas.
ok_5000 <- rowSums(conteos_16S) >= 5000
z5000 <- distancia_repetida(
  conteos_16S[ok_5000, , drop = FALSE], meta_16S[ok_5000], 5000L,
  N_SENSIBILIDAD, semilla = SEMILLA + 30L
)
mp5000 <- preparar_meta_parcela(meta_16S[ok_5000])
sensibilidad[["16S_5000"]] <- list(
  dist = z5000$dist,
  pruebas = analizar_distancia(z5000$dist, mp5000, "16S", "Rarefaccion a 5000")$pruebas
)

# Sensibilidad 3: igual numero de submuestras por parcela.
for (marcador in c("ITS2", "16S")) {
  matriz <- if (marcador == "ITS2") conteos_ITS2 else conteos_16S
  meta <- if (marcador == "ITS2") meta_ITS2 else meta_16S
  profundidad <- if (marcador == "ITS2") 7185L else 1726L
  balance <- if (marcador == "ITS2") 4L else 2L
  mp <- preparar_meta_parcela(meta)
  idx <- order(match(meta$ParcelaUID, mp$ParcelaUID))
  z <- distancia_repetida(
    matriz[idx, , drop = FALSE], meta[idx], profundidad, N_SENSIBILIDAD,
    balance = balance, semilla = SEMILLA + ifelse(marcador == "ITS2", 40L, 50L)
  )
  sensibilidad[[paste0(marcador, "_balance")]] <- list(
    dist = z$dist,
    pruebas = analizar_distancia(z$dist, mp, marcador,
                                 paste0("Balance a ", balance, " submuestras/parcela"))$pruebas
  )
}

pruebas_sens <- data.table::rbindlist(lapply(sensibilidad, `[[`, "pruebas"), fill = TRUE)

principal_dist <- list(ITS2 = beta_its$dist, `16S` = beta_16s$dist)
comparacion_sens <- data.table::rbindlist(lapply(names(sensibilidad), function(nm) {
  marcador <- sensibilidad[[nm]]$pruebas$Marcador[1]
  d0 <- as.vector(principal_dist[[marcador]])
  d1 <- as.vector(sensibilidad[[nm]]$dist)
  data.table::data.table(
    Marcador = marcador,
    Escenario = sensibilidad[[nm]]$pruebas$Escenario[1],
    Correlacion_distancias = stats::cor(d0, d1),
    Diferencia_media_absoluta = mean(abs(d0 - d1)),
    n_submuestras = if (nm == "16S_5000") sum(ok_5000) else
      if (grepl("balance", nm)) ifelse(marcador == "ITS2", 36L, 18L) else
        ifelse(marcador == "ITS2", nrow(conteos_ITS2), nrow(conteos_16S))
  )
}))

convergencia <- data.table::rbindlist(list(
  cbind(Marcador = "ITS2", beta_its$convergencia),
  cbind(Marcador = "16S", beta_16s$convergencia)
), fill = TRUE)

guardar_tabla(pruebas_principales, "O1_beta_PERMANOVA_PERMDISP")
guardar_tabla(pcoa, "O1_beta_coordenadas_PCoA")
guardar_tabla(convergencia, "O1_beta_convergencia_rarefaccion")
guardar_tabla(tax_comp, "O1_composicion_taxonomica_filos")
guardar_tabla(pruebas_sens, "O1_beta_pruebas_sensibilidad")
guardar_tabla(comparacion_sens, "O1_beta_comparacion_sensibilidad")

saveRDS(
  list(
    principal = list(ITS2 = beta_its, `16S` = beta_16s),
    sensibilidad = sensibilidad,
    pcoa = pcoa,
    pruebas_principales = pruebas_principales,
    taxonomia = tax_comp,
    parametros = list(n_rarefacciones = N_RAREFACCIONES,
                      n_sensibilidad = N_SENSIBILIDAD,
                      profundidades = c(ITS2 = 7185, `16S` = 1726),
                      semilla = SEMILLA)
  ),
  file.path(SALIDA$objetos, "O1_beta_resultados.rds")
)

message("Composicion y diversidad beta terminadas.")
