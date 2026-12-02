# Resolucion taxonomica y perfiles descriptivos del objetivo 1.
# Usa conteos depurados sin rarefaccion. La unidad de presentacion es la parcela.

source("Analisis/00_comun/setup.R", encoding = "UTF-8")
source("Analisis/00_comun/cargar.R", encoding = "UTF-8")
requerir_paquetes(c("data.table", "ggplot2", "patchwork", "scales"))
mensaje_inicio("Objetivo 1: composicion taxonomica descriptiva")

RANGOS <- c("Phylum", "Class", "Order", "Family", "Genus")
RANGO_PRINCIPAL <- c(ITS2 = "Class", `16S` = "Order")
N_TAXONES <- c(ITS2 = 15L, `16S` = 15L)
ORDEN_COBERTURAS <- c("Bosque", "Cacao", "Caucho")

limpiar_taxon <- function(x) {
  y <- trimws(as.character(x))
  y <- sub("^[a-zA-Z]__", "", y)
  y[is.na(y) | !nzchar(y)] <- "Sin clasificacion"
  y
}

es_asignacion_informativa <- function(x) {
  y <- limpiar_taxon(x)
  !grepl(
    "sin clasificacion|unclassified|uncultured|unknown|unidentified|incertae|^na$",
    y, ignore.case = TRUE
  )
}

perfiles_por_parcela <- function(matriz, meta, taxonomia, marcador, rango) {
  totales <- rowSums(matriz)
  if (any(totales <= 0)) stop("Hay submuestras sin lecturas en ", marcador, ".")
  rel <- sweep(matriz, 1, totales, "/")
  taxon <- limpiar_taxon(taxonomia[[rango]])
  parcelas <- unique(as.character(meta$ParcelaUID))
  salida <- vector("list", length(parcelas))
  for (i in seq_along(parcelas)) {
    p <- parcelas[i]
    idx <- which(meta$ParcelaUID == p)
    perfil_asv <- colMeans(rel[idx, , drop = FALSE])
    agregado <- rowsum(perfil_asv, group = taxon, reorder = FALSE)
    salida[[i]] <- data.table::data.table(
      Marcador = marcador,
      Rango = rango,
      ParcelaUID = p,
      Cobertura = as.character(meta$Cobertura[idx[1]]),
      Taxon = rownames(agregado),
      Abundancia_relativa = as.numeric(agregado[, 1])
    )
  }
  data.table::rbindlist(salida)
}

cobertura_clasificacion <- function(matriz, meta, taxonomia, marcador) {
  totales <- rowSums(matriz)
  rel <- sweep(matriz, 1, totales, "/")
  salida <- vector("list", length(RANGOS))
  for (i in seq_along(RANGOS)) {
    rango <- RANGOS[i]
    asignada <- es_asignacion_informativa(taxonomia[[rango]])
    porcentaje_muestra <- 100 * rowSums(rel[, asignada, drop = FALSE])
    x <- data.table::data.table(
      ParcelaUID = as.character(meta$ParcelaUID),
      Cobertura = as.character(meta$Cobertura),
      Porcentaje_asignado = porcentaje_muestra
    )
    salida[[i]] <- x[, .(Porcentaje_asignado = mean(Porcentaje_asignado)),
                       by = .(ParcelaUID, Cobertura)][,
      `:=`(Marcador = marcador, Rango = rango)]
  }
  data.table::rbindlist(salida)[,
    .(Marcador, Rango, ParcelaUID, Cobertura, Porcentaje_asignado)]
}

tax_its <- cargar_taxonomia("ITS2")
tax_16s <- cargar_taxonomia("16S")

cobertura_parcela <- data.table::rbindlist(list(
  cobertura_clasificacion(conteos_ITS2, meta_ITS2, tax_its, "ITS2"),
  cobertura_clasificacion(conteos_16S, meta_16S, tax_16s, "16S")
))
cobertura_parcela[, Cobertura := factor(Cobertura, levels = ORDEN_COBERTURAS)]
cobertura_resumen <- cobertura_parcela[, .(
  Media_porcentaje = mean(Porcentaje_asignado),
  DE_porcentaje = stats::sd(Porcentaje_asignado),
  Minimo_porcentaje = min(Porcentaje_asignado),
  Maximo_porcentaje = max(Porcentaje_asignado),
  n_parcelas = .N
), by = .(Marcador, Rango, Cobertura)]

perfiles <- data.table::rbindlist(list(
  perfiles_por_parcela(conteos_ITS2, meta_ITS2, tax_its, "ITS2", RANGO_PRINCIPAL[["ITS2"]]),
  perfiles_por_parcela(conteos_16S, meta_16S, tax_16s, "16S", RANGO_PRINCIPAL[["16S"]])
))
perfiles[, Cobertura := factor(Cobertura, levels = ORDEN_COBERTURAS)]

# La seleccion se fija por abundancia media global, antes de comparar coberturas.
seleccion <- perfiles[es_asignacion_informativa(Taxon),
  .(Media_global = mean(Abundancia_relativa)), by = .(Marcador, Rango, Taxon)]
seleccion <- seleccion[order(Marcador, -Media_global)]
seleccion <- seleccion[, head(.SD, N_TAXONES[[Marcador[1]]]), by = Marcador]

detalle <- merge(
  perfiles,
  seleccion[, .(Marcador, Taxon, Media_global)],
  by = c("Marcador", "Taxon"), all = FALSE
)
detalle[, Porcentaje := 100 * Abundancia_relativa]
detalle[, ParcelaUID := factor(ParcelaUID,
  levels = unlist(lapply(ORDEN_COBERTURAS, function(z) {
    sort(unique(as.character(detalle[Cobertura == z]$ParcelaUID)))
  })))
]
resumen_taxones <- detalle[, .(
  Media_porcentaje = mean(Porcentaje),
  DE_porcentaje = stats::sd(Porcentaje),
  Minimo_porcentaje = min(Porcentaje),
  Maximo_porcentaje = max(Porcentaje),
  n_parcelas = .N
), by = .(Marcador, Rango, Taxon, Cobertura)]

guardar_tabla(cobertura_parcela, "O1_taxonomia_cobertura_clasificacion_parcela")
guardar_tabla(cobertura_resumen, "O1_taxonomia_cobertura_clasificacion_resumen")
guardar_tabla(detalle[, .(Marcador, Rango, Taxon, ParcelaUID, Cobertura,
                          Porcentaje, Media_global)],
              "O1_taxonomia_taxones_parcela")
guardar_tabla(resumen_taxones, "O1_taxonomia_taxones_resumen")
guardar_tabla(seleccion, "O1_taxonomia_taxones_seleccionados")

dir_anexos <- file.path(SALIDA$base, "anexos")
dir.create(dir_anexos, recursive = TRUE, showWarnings = FALSE)
data.table::fwrite(cobertura_resumen, file.path(dir_anexos, "Tabla_S16.tsv"),
                   sep = "\t", na = "NA", quote = FALSE)
data.table::fwrite(detalle[, .(Marcador, Rango, Taxon, ParcelaUID, Cobertura, Porcentaje)],
                   file.path(dir_anexos, "Tabla_S17.tsv"),
                   sep = "\t", na = "NA", quote = FALSE)
data.table::fwrite(resumen_taxones, file.path(dir_anexos, "Tabla_S18.tsv"),
                   sep = "\t", na = "NA", quote = FALSE)

etiqueta_log <- function(x) {
  ifelse(x < 0.1, format(x, decimal.mark = ",", trim = TRUE),
         format(x, decimal.mark = ",", trim = TRUE, scientific = FALSE))
}

grafico_calor <- function(marcador) {
  z <- data.table::copy(detalle[Marcador == marcador])
  orden_tax <- seleccion[Marcador == marcador][order(Media_global)]$Taxon
  z[, Taxon := factor(Taxon, levels = orden_tax)]
  z[, Porcentaje_grafico := data.table::fifelse(Porcentaje > 0, Porcentaje, NA_real_)]
  ggplot2::ggplot(z, ggplot2::aes(ParcelaUID, Taxon, fill = Porcentaje_grafico)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.35) +
    ggplot2::facet_grid(~Cobertura, scales = "free_x", space = "free_x") +
    ggplot2::scale_fill_gradientn(
      colours = c("#F7FBFF", "#C6DBEF", "#6BAED6", "#2171B5", "#08306B"),
      trans = "log10", limits = c(0.01, 70), oob = scales::squish,
      breaks = c(0.01, 0.1, 1, 10, 50), labels = etiqueta_log,
      na.value = "white", name = "Abundancia relativa (%)"
    ) + ggplot2::guides(fill = ggplot2::guide_colourbar(
      title.position = "top", title.hjust = 0.5,
      barwidth = grid::unit(8, "cm"), barheight = grid::unit(0.35, "cm")
    )) +
    ggplot2::labs(
      title = if (marcador == "ITS2") "Hongos (ITS2) | Clase" else "Bacterias (16S) | Orden",
      x = "Parcela", y = NULL
    ) +
    tema_tesis(10) +
    ggplot2::theme(
      legend.position = "bottom", legend.title = ggplot2::element_text(size = 9),
      axis.text.x = ggplot2::element_text(angle = 35, hjust = 1),
      axis.text.y = ggplot2::element_text(size = 8.5),
      panel.grid = ggplot2::element_blank(), plot.title = ggplot2::element_text(face = "bold")
    )
}

fig_principal <- grafico_calor("ITS2") / grafico_calor("16S") +
  patchwork::plot_annotation(tag_levels = "A") +
  patchwork::plot_layout(guides = "collect") &
  ggplot2::theme(legend.position = "bottom")
guardar_figura(fig_principal, "O1_Tesis_F05_taxonomia", ancho = 22, alto = 23)

grafico_puntos <- function(marcador) {
  z <- data.table::copy(detalle[Marcador == marcador])
  orden_tax <- seleccion[Marcador == marcador][order(Media_global)]$Taxon
  z[, Taxon := factor(Taxon, levels = orden_tax)]
  medias <- z[, .(Media = mean(Porcentaje)), by = .(Taxon, Cobertura)]
  ggplot2::ggplot(z, ggplot2::aes(Porcentaje, Taxon, colour = Cobertura)) +
    ggplot2::geom_point(
      alpha = 0.55, size = 1.7,
      position = ggplot2::position_jitter(height = 0.10, width = 0, seed = SEMILLA)
    ) +
    ggplot2::geom_point(
      data = medias, ggplot2::aes(Media, Taxon, fill = Cobertura),
      shape = 21, colour = "black", size = 3, stroke = 0.35
    ) +
    ggplot2::scale_colour_manual(values = PALETA_COBERTURA) +
    ggplot2::scale_fill_manual(values = PALETA_COBERTURA) +
    ggplot2::scale_x_continuous(trans = "sqrt", labels = function(x) paste0(etiqueta_log(x), "%")) +
    ggplot2::labs(
      title = if (marcador == "ITS2") "Hongos (ITS2) | Clase" else "Bacterias (16S) | Orden",
      x = "Abundancia relativa por parcela (escala raiz cuadrada)", y = NULL
    ) +
    tema_tesis(10) +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = 8.5),
                   plot.title = ggplot2::element_text(face = "bold"))
}

fig_puntos <- grafico_puntos("ITS2") / grafico_puntos("16S") +
  patchwork::plot_annotation(tag_levels = "A") +
  patchwork::plot_layout(guides = "collect") &
  ggplot2::theme(legend.position = "bottom")
guardar_figura(fig_puntos, "O1_FS_taxonomia_puntos", ancho = 22, alto = 23)

# El panorama por filos ya generado se conserva con un nombre suplementario estable.
origen_filo_png <- file.path(SALIDA$figuras, "O1_F03_composicion_taxonomica_filos.png")
origen_filo_pdf <- file.path(SALIDA$figuras, "O1_F03_composicion_taxonomica_filos.pdf")
if (file.exists(origen_filo_png)) {
  file.copy(origen_filo_png, file.path(SALIDA$figuras, "O1_FS_taxonomia_filos.png"), overwrite = TRUE)
}
if (file.exists(origen_filo_pdf)) {
  file.copy(origen_filo_pdf, file.path(SALIDA$figuras, "O1_FS_taxonomia_filos.pdf"), overwrite = TRUE)
}

saveRDS(list(
  cobertura_parcela = cobertura_parcela,
  cobertura_resumen = cobertura_resumen,
  seleccion = seleccion,
  detalle = detalle,
  resumen_taxones = resumen_taxones,
  regla = list(ITS2 = "Class", `16S` = "Order", n_taxones = N_TAXONES)
), file.path(SALIDA$objetos, "O1_taxonomia_resultados.rds"))

message("Taxonomia detallada completada. Figura principal: O1_Tesis_F05_taxonomia.")
