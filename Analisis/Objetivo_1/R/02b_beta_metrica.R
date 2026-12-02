source(file.path("Analisis", "00_comun", "setup.R"))
source(file.path("Analisis", "00_comun", "cargar.R"))

# Diversidad beta con una metrica alternativa a Bray-Curtis, reutilizando el
# mismo esquema de 02_beta.R: rarefaccion repetida, perfil promedio por parcela,
# PERMANOVA/PERMDISP con permutaciones restringidas y PCoA.
#
# Solo cambia la distancia. No se repite la composicion taxonomica ni los
# analisis de sensibilidad, que no dependen de la metrica.
#
# Metrica por variable de entorno:
#   TESIS_BETA_METRICA=hellinger   (por defecto)
#   TESIS_BETA_METRICA=jaccard     (presencia/ausencia)
#
# Las salidas llevan el sufijo de la metrica para no sobrescribir Bray-Curtis.

requerir_paquetes(c("data.table", "ggplot2", "vegan", "patchwork"))

METRICA <- tolower(Sys.getenv("TESIS_BETA_METRICA", "hellinger"))
if (!METRICA %in% c("hellinger", "jaccard")) {
  stop("TESIS_BETA_METRICA debe ser 'hellinger' o 'jaccard'.")
}
ETIQUETA <- c(hellinger = "Hellinger", jaccard = "Jaccard")[[METRICA]]
mensaje_inicio(paste("Objetivo 1 - diversidad beta", ETIQUETA))

N_RAREFACCIONES <- as.integer(Sys.getenv("TESIS_N_RARE", "1000"))
N_CORES <- as.integer(Sys.getenv(
  "TESIS_N_CORES",
  as.character(max(1L, min(4L, parallel::detectCores(logical = FALSE) - 1L)))
))
if (!is.finite(N_CORES) || N_CORES < 1L) stop("TESIS_N_CORES no es valido.")

# Distancia sobre el perfil promedio de parcela (filas ya en abundancia relativa).
# Hellinger: raiz cuadrada de la abundancia relativa y distancia euclidiana.
# Jaccard: presencia/ausencia.
distancia_perfil <- function(perfil) {
  if (METRICA == "hellinger") {
    vegan::vegdist(vegan::decostand(perfil, "hellinger"), method = "euclidean")
  } else {
    vegan::vegdist(perfil, method = "jaccard", binary = TRUE)
  }
}

distancia_repetida <- function(matriz, meta, profundidad, iteraciones,
                               semilla = SEMILLA) {
  if (any(rowSums(matriz) < profundidad)) {
    stop("Hay bibliotecas por debajo de la profundidad solicitada.")
  }
  parcelas <- unique(as.character(meta$ParcelaUID))

  worker <- function(i) {
    rare <- vegan::rrarefy(matriz, sample = profundidad)
    rel <- sweep(rare, 1, rowSums(rare), "/")
    grupo <- factor(meta$ParcelaUID, levels = parcelas)
    perfil <- rowsum(rel, group = grupo, reorder = FALSE)
    perfil <- sweep(perfil, 1, as.numeric(table(grupo)), "/")
    as.vector(distancia_perfil(perfil))
  }

  if (N_CORES > 1L) {
    cl <- parallel::makeCluster(N_CORES)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterSetRNGStream(cl, iseed = semilla)
    parallel::clusterExport(
      cl, c("matriz", "meta", "profundidad", "parcelas", "worker",
            "distancia_perfil", "METRICA"), envir = environment()
    )
    parallel::clusterEvalQ(cl, library(vegan))
    reps <- parallel::parLapplyLB(cl, seq_len(iteraciones), worker)
  } else {
    set.seed(semilla)
    reps <- lapply(seq_len(iteraciones), worker)
  }
  reps <- do.call(rbind, reps)
  d <- structure(
    colMeans(reps),
    Size = length(parcelas), Labels = parcelas, Diag = FALSE, Upper = FALSE,
    method = METRICA, call = match.call(), class = "dist"
  )
  mitad <- floor(iteraciones / 2)
  a <- colMeans(reps[seq_len(mitad), , drop = FALSE])
  b <- colMeans(reps[(mitad + 1):iteraciones, , drop = FALSE])
  convergencia <- data.table::data.table(
    iteraciones = iteraciones, profundidad = profundidad,
    diferencia_media_mitades = mean(abs(a - b)),
    diferencia_maxima_mitades = max(abs(a - b))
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

analizar_distancia <- function(d, meta_parcela, marcador) {
  meta_parcela <- meta_parcela[match(attr(d, "Labels"), ParcelaUID)]
  perms <- matriz_permutaciones_vegan(meta_parcela$Cobertura)
  ad <- vegan::adonis2(d ~ Cobertura, data = meta_parcela, permutations = perms)
  bd <- vegan::betadisper(
    d, group = meta_parcela$Cobertura, type = "median", bias.adjust = TRUE
  )
  pd <- vegan::permutest(bd, permutations = perms, pairwise = FALSE)
  pruebas <- data.table::data.table(
    Marcador = marcador,
    Metrica = ETIQUETA,
    Prueba = c("PERMANOVA", "PERMDISP"),
    Estadistico = c(unname(ad$F[1]), unname(pd$tab$F[1])),
    R2 = c(unname(ad$R2[1]), NA_real_),
    p = c(unname(ad$`Pr(>F)`[1]), unname(pd$tab$`Pr(>F)`[1])),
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
          " lecturas, distancia ", ETIQUETA, ", ", N_CORES, " nucleos.")
  mp <- preparar_meta_parcela(meta)
  idx <- order(match(meta$ParcelaUID, mp$ParcelaUID))
  z <- distancia_repetida(matriz[idx, , drop = FALSE], meta[idx], profundidad,
                          N_RAREFACCIONES,
                          semilla = SEMILLA + ifelse(marcador == "ITS2", 10L, 20L))
  prueba <- analizar_distancia(z$dist, mp, marcador)
  list(dist = z$dist, replicas = z$replicas, convergencia = z$convergencia,
       pruebas = prueba$pruebas, dispersion = prueba$dispersion,
       meta_parcela = mp, profundidad = profundidad)
}

# Mismas profundidades y semillas que en Bray-Curtis: la unica diferencia es la metrica.
beta_its <- ejecutar_marcador(conteos_ITS2, meta_ITS2, "ITS2", 7185L)
beta_16s <- ejecutar_marcador(conteos_16S, meta_16S, "16S", 1726L)

pruebas <- data.table::rbindlist(list(beta_its$pruebas, beta_16s$pruebas))
pruebas[, p_ajustada := stats::p.adjust(p, method = "holm"), by = Prueba]

pcoa_tabla <- function(obj, marcador) {
  pc <- vegan::wcmdscale(obj$dist, k = 2, eig = TRUE, add = "lingoes")
  eig_pos <- pc$eig[pc$eig > 0]
  var <- 100 * eig_pos / sum(eig_pos)
  x <- data.table::data.table(
    ParcelaUID = rownames(pc$points),
    Eje1 = pc$points[, 1], Eje2 = pc$points[, 2],
    Marcador = marcador, Metrica = ETIQUETA,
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
guardar_figura(graf_pcoa, paste0("O1_F02b_PCoA_", ETIQUETA), ancho = 20, alto = 10)

convergencia <- data.table::rbindlist(list(
  cbind(Marcador = "ITS2", beta_its$convergencia),
  cbind(Marcador = "16S", beta_16s$convergencia)
), fill = TRUE)

guardar_tabla(pruebas, paste0("O1_beta_PERMANOVA_PERMDISP_", ETIQUETA))
guardar_tabla(pcoa, paste0("O1_beta_coordenadas_PCoA_", ETIQUETA))
guardar_tabla(convergencia, paste0("O1_beta_convergencia_", ETIQUETA))

saveRDS(
  list(
    principal = list(ITS2 = beta_its, `16S` = beta_16s),
    pcoa = pcoa,
    pruebas = pruebas,
    parametros = list(metrica = METRICA, n_rarefacciones = N_RAREFACCIONES,
                      profundidades = c(ITS2 = 7185, `16S` = 1726),
                      semilla = SEMILLA)
  ),
  file.path(SALIDA$objetos, paste0("O1_beta_resultados_", ETIQUETA, ".rds"))
)

message("Diversidad beta ", ETIQUETA, " terminada.")
