source(file.path("Analisis", "Objetivo_3", "R", "00_funciones.R"))
mensaje_inicio("Objetivo 3 | ANCOM-BC2 como sensibilidad composicional")
requerir_paquetes(c("ANCOMBC", "phyloseq"))

agregar_conteos_genero_parcela <- function(conteos, taxonomia, meta) {
  genero <- limpiar_prefijo(taxonomia$Genus)
  valido <- es_genero_informativo(genero)
  sub <- t(rowsum(t(conteos[, valido, drop = FALSE]),
                   group = genero[valido], reorder = TRUE))
  parcelas <- unique(as.character(meta$ParcelaUID))
  plot <- vapply(parcelas, function(id) {
    colSums(sub[as.character(meta$ParcelaUID) == id, , drop = FALSE])
  }, numeric(ncol(sub)))
  plot <- t(plot)
  rownames(plot) <- parcelas
  colnames(plot) <- colnames(sub)
  plot[, colSums(plot > 0) >= 2L, drop = FALSE]
}

tax_ITS2 <- cargar_taxonomia("ITS2")
tax_16S <- cargar_taxonomia("16S")
x_ITS2 <- agregar_conteos_genero_parcela(conteos_ITS2, tax_ITS2, meta_ITS2)
x_16S <- agregar_conteos_genero_parcela(conteos_16S, tax_16S, meta_16S)

meta_plot <- unique(data.table::rbindlist(list(
  data.table::as.data.table(meta_ITS2)[, .(ParcelaUID, Cobertura)],
  data.table::as.data.table(meta_16S)[, .(ParcelaUID, Cobertura)]
)))
meta_plot[, Cobertura := factor(as.character(Cobertura),
                                 levels = c("Bosque", "Cacao", "Caucho"))]

ajustar_ancom <- function(x, marcador) {
  idx <- match(rownames(x), meta_plot$ParcelaUID)
  meta <- data.frame(
    Cobertura = factor(as.character(meta_plot$Cobertura[idx]),
                       levels = c("Bosque", "Cacao", "Caucho")),
    row.names = rownames(x), check.names = FALSE
  )
  ps <- phyloseq::phyloseq(
    phyloseq::otu_table(t(x), taxa_are_rows = TRUE),
    phyloseq::sample_data(meta)
  )
  message("Ajustando ANCOM-BC2 para ", marcador, " (", ncol(x), " generos)...")
  ajuste <- tryCatch(
    ANCOMBC::ancombc2(
      data = ps, taxa_are_rows = TRUE, meta_data = NULL,
      fix_formula = "Cobertura", group = "Cobertura",
      p_adj_method = "BH", prv_cut = 0, lib_cut = 0,
      pseudo = 0, pseudo_sens = TRUE, s0_perc = 0.05,
      struc_zero = TRUE, neg_lb = TRUE,
      global = TRUE, pairwise = TRUE, dunnet = FALSE, trend = FALSE,
      n_cl = 1, verbose = FALSE
    ),
    error = function(e) e
  )
  if (inherits(ajuste, "error")) {
    estado <- data.table::data.table(
      Marcador = marcador, Estado = "No estimable", Mensaje = conditionMessage(ajuste)
    )
    return(list(ajuste = NULL, estado = estado, tablas = list()))
  }
  tablas <- list()
  for (nm in c("res", "res_global", "res_pair", "res_dunn", "zero_ind")) {
    z <- ajuste[[nm]]
    if (is.data.frame(z) || is.matrix(z)) {
      z <- data.table::as.data.table(z, keep.rownames = "Taxon_rownames")
      z[, `:=`(Marcador = marcador, Componente = nm)]
      tablas[[nm]] <- z
    }
  }
  estado <- data.table::data.table(
    Marcador = marcador, Estado = "Estimado", Mensaje = NA_character_
  )
  list(ajuste = ajuste, estado = estado, tablas = tablas)
}

its <- ajustar_ancom(x_ITS2, "ITS2")
bac <- ajustar_ancom(x_16S, "16S")
estado <- data.table::rbindlist(list(its$estado, bac$estado), fill = TRUE)
guardar_tabla(estado, "O3_ANCOMBC2_estado", "Objetivo_3")

componentes <- unique(c(names(its$tablas), names(bac$tablas)))
for (nm in componentes) {
  z <- data.table::rbindlist(list(its$tablas[[nm]], bac$tablas[[nm]]),
                             fill = TRUE, use.names = TRUE)
  guardar_tabla(z, paste0("O3_ANCOMBC2_", nm), "Objetivo_3")
}
saveRDS(list(ITS2 = its$ajuste, `16S` = bac$ajuste, estado = estado),
        file.path(SALIDA$objetos, "O3_ANCOMBC2_sensibilidad.rds"))
print(estado)
