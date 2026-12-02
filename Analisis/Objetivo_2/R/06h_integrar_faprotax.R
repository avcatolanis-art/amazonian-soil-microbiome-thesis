# Integra FAPROTAX con PICRUSt2 y FungalTraits en el bloque funcional.
# Los datos originales se leen sin modificarlos; las salidas previas se conservan.
source("Analisis/00_comun/setup.R")
source("Analisis/00_comun/cargar.R")
requerir_paquetes(c("data.table", "vegan", "ggplot2", "ggrepel", "patchwork"))
library(data.table)
library(ggplot2)

s <- crear_salida("Objetivo_2")
fuente <- file.path(RUTAS$datos, "04_fuentes_externas", "bacterias_faprotax")
archivo_funciones <- file.path(fuente, "faprotax_funciones_submuestra.tsv")
archivo_exclusiones <- file.path(fuente, "grupos_artefacto_excluir.txt")
archivo_qc_servidor <- file.path(fuente, "qc_faprotax.tsv")
stopifnot(file.exists(archivo_funciones), file.exists(archivo_exclusiones),
          file.exists(archivo_qc_servidor))

insumos <- readRDS(file.path(s$objetos, "O2_funcional_insumos_validados.rds"))
previos <- readRDS(file.path(s$objetos, "O2_funcional_analisis_resultados.rds"))

# Tabla FAPROTAX: grupos en filas y submuestras en columnas.
ft <- fread(archivo_funciones, check.names = FALSE)
grupos <- ft[[1]]
stopifnot(!anyDuplicated(grupos), "no_asignada" %in% grupos)
mat_gs <- as.matrix(ft[, -1, with = FALSE])
storage.mode(mat_gs) <- "numeric"
rownames(mat_gs) <- grupos
x <- t(mat_gs)
stopifnot(!anyDuplicated(rownames(x)), all(rownames(x) %in% meta_16S$SampleID),
          nrow(x) == 40L, all(x >= 0), all(is.finite(x)))

meta_f <- as.data.table(meta_16S)[match(rownames(x), SampleID),
  .(SampleID, ParcelaUID, Cobertura)]
stopifnot(identical(meta_f$SampleID, rownames(x)), !anyNA(meta_f))
totales <- rowSums(conteos_16S[meta_f$SampleID, , drop = FALSE])
no_asignadas <- x[, "no_asignada"]
stopifnot(all(no_asignadas <= totales), sum(totales) == 5235980)

excluir <- trimws(readLines(archivo_exclusiones, warn = FALSE))
excluir <- excluir[nzchar(excluir) & !grepl("^#", excluir)]
stopifnot(length(excluir) == 16L)
excluir_presentes <- intersect(excluir, colnames(x))
stopifnot(length(excluir_presentes) == 13L)
funciones <- setdiff(colnames(x), c("no_asignada", excluir))
stopifnot(length(funciones) == 54L)

# Cobertura unica: cada lectura se cuenta una vez como asignada o no asignada.
qc_sub <- copy(meta_f)
qc_sub[, `:=`(
  Lecturas_totales = as.numeric(totales),
  Lecturas_con_alguna_asignacion = as.numeric(totales - no_asignadas)
)]
qc_sub[, Cobertura_FAPROTAX_pct := 100 * Lecturas_con_alguna_asignacion / Lecturas_totales]

qc_parcela <- qc_sub[, .(
  Submuestras = .N,
  Lecturas_totales = sum(Lecturas_totales),
  Lecturas_con_alguna_asignacion = sum(Lecturas_con_alguna_asignacion),
  Cobertura_FAPROTAX_pct = 100 * sum(Lecturas_con_alguna_asignacion) / sum(Lecturas_totales)
), by = .(ParcelaUID, Cobertura)]
setorder(qc_parcela, ParcelaUID)
qc_cobertura <- qc_parcela[, .(
  Parcelas = .N,
  Media = mean(Cobertura_FAPROTAX_pct),
  Minimo = min(Cobertura_FAPROTAX_pct),
  Maximo = max(Cobertura_FAPROTAX_pct)
), by = Cobertura]

qc_global <- data.table(
  Variante = c("Con mapeo de nomenclatura", "Sin mapeo de nomenclatura"),
  Lecturas_asignadas = c(sum(totales - no_asignadas), NA_real_),
  Lecturas_totales = sum(totales),
  Porcentaje = c(100 * sum(totales - no_asignadas) / sum(totales), NA_real_)
)
qc_servidor <- fread(archivo_qc_servidor)
qc_global[2, `:=`(
  Lecturas_asignadas = qc_servidor[variante == "sin_mapeo", lecturas_asignadas],
  Porcentaje = qc_servidor[variante == "sin_mapeo", pct_lecturas]
)]
stopifnot(abs(qc_global$Porcentaje[1] - qc_servidor[variante == "con_mapeo", pct_lecturas]) < 0.01)

# Las funciones pueden superponerse. La composicion usa la masa de asignaciones
# restante despues de excluir las categorias clinicas e industriales.
asignaciones_muestra <- x[, funciones, drop = FALSE]
denominador_asignaciones <- rowSums(asignaciones_muestra)
stopifnot(all(denominador_asignaciones > 0))
prop_muestra <- sweep(asignaciones_muestra, 1, denominador_asignaciones, "/")
stopifnot(max(abs(rowSums(prop_muestra) - 1)) < 1e-10)

agregar_parcela <- function(prop, meta, omitir = character()) {
  keep <- !rownames(prop) %in% omitir
  prop <- prop[keep, , drop = FALSE]
  m <- meta[match(rownames(prop), SampleID)]
  ids <- sort(unique(m$ParcelaUID))
  out <- t(vapply(ids, function(id) colMeans(prop[m$ParcelaUID == id, , drop = FALSE]),
                  numeric(ncol(prop))))
  rownames(out) <- ids
  colnames(out) <- colnames(prop)
  out <- sweep(out, 1, rowSums(out), "/")
  out
}

perfil_fap <- agregar_parcela(prop_muestra, meta_f)
perfil_fap_sin <- agregar_parcela(prop_muestra, meta_f, "Caucho_P1_R4")
stopifnot(nrow(perfil_fap) == 9L, ncol(perfil_fap) == 54L,
          identical(rownames(perfil_fap), rownames(perfil_fap_sin)))

asig_3x3 <- asignaciones_3x3()
f_cobertura <- function(y, grupo) {
  grupo <- factor(grupo)
  centro <- colMeans(y)
  total <- sum(sweep(y, 2, centro)^2)
  suma <- rowsum(y, grupo, reorder = TRUE)
  n <- as.numeric(table(grupo))
  entre <- sum(n * rowSums(sweep(suma / n, 2, centro)^2))
  c(F = (entre / 2) / ((total - entre) / 6), R2 = entre / total)
}

ambiente_para <- function(ids) {
  z <- as.data.table(suelos)[match(ids, ParcelaUID)]
  data.frame(
    ParcelaUID = z$ParcelaUID,
    Cobertura = factor(z$Cobertura, levels = names(PALETA_COBERTURA)),
    pH = z[["pH (1:1)"]], BT = z[["BT (cmol(+)/kg)"]],
    P = z[["P disponible (mg/kg)"]]
  )
}

analizar_fap <- function(prop, escenario, semilla = 86100L) {
  amb <- ambiente_para(rownames(prop))
  y <- vegan::decostand(prop, "hellinger")
  d <- dist(y)
  obs <- f_cobertura(y, amb$Cobertura)
  fs <- apply(asig_3x3, 1, function(g) f_cobertura(y, g)["F"])
  p_cob <- mean(fs >= obs["F"] - 1e-10)
  vv <- vegan::adonis2(d ~ Cobertura, data = amb, permutations = 0)
  stopifnot(abs(vv$F[1] - obs["F"]) < 1e-8, abs(vv$R2[1] - obs["R2"]) < 1e-8)

  set.seed(semilla)
  disp <- vegan::betadisper(d, amb$Cobertura, type = "median", bias.adjust = TRUE)
  pd <- vegan::permutest(disp, permutations = 9999)
  fit <- vegan::rda(y ~ pH + BT, data = amb)
  set.seed(semilla + 1L); ag <- anova(fit, permutations = 9999)
  set.seed(semilla + 2L); am <- anova(fit, by = "margin", permutations = 9999)
  rr <- vegan::RsquareAdj(fit)
  fit_p <- vegan::rda(y ~ log10(P), data = amb)
  set.seed(semilla + 3L); ap <- anova(fit_p, permutations = 9999)
  rp <- vegan::RsquareAdj(fit_p)
  pc <- prcomp(y, center = TRUE, scale. = FALSE)

  resumen <- data.table(
    Metodo = "Bacterias FAPROTAX", Escenario = escenario,
    Prueba = c("Cobertura exacta 3x3", "Dispersion", "RDA pH + BT", "RDA log10(P) complementaria"),
    F = c(obs["F"], pd$tab$F[1], ag$F[1], ap$F[1]),
    R2 = c(obs["R2"], NA, rr$r.squared, rp$r.squared),
    R2_ajustado = c(NA, NA, rr$adj.r.squared, rp$adj.r.squared),
    p_nominal = c(p_cob, pd$tab$`Pr(>F)`[1], ag$`Pr(>F)`[1], ap$`Pr(>F)`[1]),
    Permutaciones = c(1680L, 9999L, 9999L, 9999L),
    Parcelas = 9L, Categorias = ncol(prop)
  )
  marginal <- data.table(
    Metodo = "Bacterias FAPROTAX", Escenario = escenario,
    Termino = rownames(am), Df = am$Df, F = am$F, p_nominal = am$`Pr(>F)`
  )
  loo <- rbindlist(lapply(seq_len(9), function(i) {
    mi <- vegan::rda(y[-i, , drop = FALSE] ~ pH + BT, data = amb[-i, ])
    ri <- vegan::RsquareAdj(mi)
    data.table(Escenario = escenario, Parcela_excluida = amb$ParcelaUID[i],
               R2 = ri$r.squared, R2_ajustado = ri$adj.r.squared)
  }))
  list(matriz = prop, hellinger = y, ambiente = amb, distancia = d,
       modelo = fit, modelo_P = fit_p, PCA = pc, dispersion = disp,
       resumen = resumen, marginal = marginal, loo = loo,
       VIF = vegan::vif.cca(fit), F_permutados = fs)
}

fap <- analizar_fap(perfil_fap, "Principal: todas las submuestras", 86100L)
fap_sens <- analizar_fap(perfil_fap_sin, "Sensibilidad: sin Caucho_P1_R4", 86200L)

# Tabla de calidad integrada por parcela y por cobertura.
qc_b <- fread(file.path(s$tablas, "O2_funcional_QC_bacterias_parcela.tsv"))
qc_h <- fread(file.path(s$tablas, "O2_funcional_QC_hongos_parcela.tsv"))
calidad_parcela <- Reduce(function(a, b) merge(a, b, by = c("ParcelaUID", "Cobertura")), list(
  qc_parcela[, .(ParcelaUID, Cobertura, FAPROTAX_pct = Cobertura_FAPROTAX_pct)],
  qc_b[, .(ParcelaUID, Cobertura, PICRUSt2_NSTI = NSTI,
           PICRUSt2_retenidas_pct = Retenidas_pct)],
  qc_h[, .(ParcelaUID, Cobertura, FungalTraits_pct = FT_pct)]
))
setorder(calidad_parcela, Cobertura, ParcelaUID)
calidad_larga <- melt(calidad_parcela, id.vars = c("ParcelaUID", "Cobertura"),
                      variable.name = "Indicador", value.name = "Valor")
calidad_cobertura <- calidad_larga[, .(
  Parcelas = .N, Media = mean(Valor), Minimo = min(Valor), Maximo = max(Valor)
), by = .(Cobertura, Indicador)]

# Tabla estadistica principal: tres representaciones funcionales.
prev_tab <- fread(file.path(s$tablas, "O2_funcional_tabla_principal.tsv"))
prev_tab <- prev_tab[Prueba %in% c("Cobertura exacta 3x3", "Dispersion", "RDA pH + BT")]
prev_tab[, Metodo := fifelse(Reino == "Bacterias", "Bacterias PICRUSt2", "Hongos FungalTraits")]
prev_tab <- prev_tab[, .(Metodo, Prueba, Parcelas, Categorias, F, R2, R2_ajustado,
                         p_nominal, Permutaciones)]
fap_tab <- fap$resumen[Prueba %in% c("Cobertura exacta 3x3", "Dispersion", "RDA pH + BT"),
  .(Metodo, Prueba, Parcelas, Categorias, F, R2, R2_ajustado, p_nominal, Permutaciones)]
tabla_integrada <- rbindlist(list(fap_tab, prev_tab), fill = TRUE)
tabla_integrada[, Interpretacion := fcase(
  Metodo == "Bacterias FAPROTAX" & Prueba == "Cobertura exacta 3x3",
    "Sin evidencia al nivel 0,05; no demuestra equivalencia funcional",
  Metodo == "Bacterias FAPROTAX" & Prueba == "Dispersion",
    "Sin evidencia de heterogeneidad detectable",
  Metodo == "Bacterias FAPROTAX" & Prueba == "RDA pH + BT",
    "Asociaci\\u00f3n con suelo evaluada sobre la fracci\\u00f3n anotable",
  Metodo == "Hongos FungalTraits" & Prueba == "Cobertura exacta 3x3",
    "Diferencia global acompa\\u00f1ada de dispersi\\u00f3n heterog\\u00e9nea",
  Metodo == "Hongos FungalTraits" & Prueba == "Dispersion",
    "Dispersi\\u00f3n heterog\\u00e9nea entre coberturas",
  Metodo == "Hongos FungalTraits" & Prueba == "RDA pH + BT",
    "Asociaci\\u00f3n condicionada al subconjunto anotado",
  default = "Sin evidencia clara; no demuestra equivalencia ni ausencia de relaci\\u00f3n"
)]

# Graficos comunes.
titulo_metodo <- c(
  FAPROTAX = "a  Bacterias | grupos FAPROTAX",
  PICRUSt2 = "b  Bacterias | rutas PICRUSt2",
  FungalTraits = "c  Hongos | estilos FungalTraits"
)

pca_panel <- function(z, titulo, estad) {
  pc <- z$PCA
  ev <- 100 * pc$sdev^2 / sum(pc$sdev^2)
  a <- data.table(z$ambiente, PC1 = pc$x[, 1], PC2 = pc$x[, 2])
  ggplot(a, aes(PC1, PC2, colour = Cobertura)) +
    geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
    geom_point(size = 3) +
    ggrepel::geom_text_repel(aes(label = ParcelaUID), size = 2.8, seed = 42,
                             show.legend = FALSE, max.overlaps = Inf) +
    scale_colour_manual(values = PALETA_COBERTURA, drop = FALSE) +
    coord_equal(clip = "off") + tema_tesis(10) +
    labs(title = titulo,
      subtitle = sprintf("Cobertura: R2 = %.3f; p = %.4f | dispersi\\u00f3n: p = %.4f",
        estad[Prueba == "Cobertura exacta 3x3", R2],
        estad[Prueba == "Cobertura exacta 3x3", p_nominal],
        estad[Prueba == "Dispersion", p_nominal]),
      x = sprintf("PC1 (%.1f%%)", ev[1]), y = sprintf("PC2 (%.1f%%)", ev[2])) +
    theme(plot.title = element_text(face = "bold", size = 11),
          plot.subtitle = element_text(size = 8.5), plot.margin = margin(12, 15, 10, 15))
}

rda_panel <- function(z, titulo, estad) {
  fit <- z$modelo; e <- z$ambiente
  a <- as.data.frame(vegan::scores(fit, display = "sites", choices = 1:2, scaling = 2))
  names(a) <- c("X", "Y"); a <- cbind(a, e)
  f <- as.data.frame(vegan::scores(fit, display = "bp", choices = 1:2, scaling = 2))
  names(f) <- c("X", "Y"); f$Variable <- c(pH = "pH", BT = "Bases totales")[rownames(f)]
  mul <- 0.62 * min(max(abs(a$X)) / max(abs(f$X)), max(abs(a$Y)) / max(abs(f$Y)))
  f[, 1:2] <- f[, 1:2] * mul
  texto <- rbind(
    data.frame(X = a$X, Y = a$Y, Texto = a$ParcelaUID,
               Color = unname(PALETA_COBERTURA[as.character(a$Cobertura)])),
    data.frame(X = f$X, Y = f$Y, Texto = f$Variable, Color = "#303943")
  )
  eig <- 100 * fit$CCA$eig / fit$tot.chi
  rr <- estad[Prueba == "RDA pH + BT"]
  ggplot(a, aes(X, Y, colour = Cobertura)) +
    geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
    geom_point(size = 3) +
    geom_segment(data = f, aes(x = 0, y = 0, xend = X, yend = Y),
      inherit.aes = FALSE, colour = "#303943", linewidth = 0.45,
      arrow = grid::arrow(length = grid::unit(0.16, "cm"))) +
    ggrepel::geom_text_repel(data = texto, aes(X, Y, label = Texto), inherit.aes = FALSE,
      colour = texto$Color, size = 2.8, seed = 42, max.overlaps = Inf) +
    scale_colour_manual(values = PALETA_COBERTURA, drop = FALSE) +
    coord_equal(clip = "off") + tema_tesis(10) +
    labs(title = titulo,
      subtitle = sprintf("R2 ajustado = %.3f; p global = %.4f", rr$R2_ajustado, rr$p_nominal),
      x = sprintf("RDA1 (%.1f%% total)", eig[1]), y = sprintf("RDA2 (%.1f%% total)", eig[2])) +
    theme(plot.title = element_text(face = "bold", size = 11),
          plot.subtitle = element_text(size = 8.5), plot.margin = margin(12, 15, 10, 15))
}

# Ordenacion y RDA integradas.
fo <- pca_panel(fap, titulo_metodo["FAPROTAX"], fap$resumen) |
  pca_panel(previos$`16S`, titulo_metodo["PICRUSt2"],
            previos$`16S`$resumen) |
  pca_panel(previos$ITS2, titulo_metodo["FungalTraits"],
            previos$ITS2$resumen)
fo <- fo + patchwork::plot_layout(guides = "collect") +
  patchwork::plot_annotation(
    title = "Variaci\\u00f3n de los perfiles funcionales entre parcelas",
    caption = paste0(
      "PCA de Hellinger sobre nueve parcelas. FAPROTAX: 54 grupos ecol\\u00f3gicos despu\\u00e9s de excluir 13 categor\\u00edas representadas no pertinentes; ",
      "PICRUSt2: 429 rutas MetaCyc; FungalTraits: 22 estilos informativos.\n",
      "Los p corresponden a pruebas globales y de dispersi\\u00f3n sobre las matrices completas;\nno son pruebas de los ejes mostrados."
    ))
fo <- fo & theme(legend.position = "bottom", plot.caption = element_text(hjust = 0, size = 8.5))
guardar_figura(fo, "Figura_O2_funcional_integrada_ordenacion", 43, 15, objetivo = "Objetivo_2")

fr <- rda_panel(fap, titulo_metodo["FAPROTAX"], fap$resumen) |
  rda_panel(previos$`16S`, titulo_metodo["PICRUSt2"], previos$`16S`$resumen) |
  rda_panel(previos$ITS2, titulo_metodo["FungalTraits"], previos$ITS2$resumen)
fr <- fr + patchwork::plot_layout(guides = "collect") +
  patchwork::plot_annotation(
    title = "Perfiles funcionales, acidez y bases del suelo",
    caption = paste0(
      "RDA de matrices Hellinger frente a pH y bases totales; nueve parcelas. Los porcentajes de los ejes corresponden a variaci\\u00f3n total.\n",
      "FAPROTAX y FungalTraits describen las fracciones anotables; PICRUSt2 representa potencial metagen\\u00f3mico predicho."
    ))
fr <- fr & theme(legend.position = "bottom", plot.caption = element_text(hjust = 0, size = 8.5))
guardar_figura(fr, "Figura_O2_funcional_integrada_RDA_suelo", 43, 15, objetivo = "Objetivo_2")

# Mapa de calor principal: FAPROTAX y FungalTraits. PICRUSt2 queda en anexo.
top_fap <- names(sort(colMeans(perfil_fap), decreasing = TRUE))[1:12]
trad_fap <- c(
  chemoheterotrophy = "Quimioheterotrof\\u00eda",
  aerobic_chemoheterotrophy = "Quimioheterotrof\\u00eda aerobia",
  cellulolysis = "Celul\\u00f3lisis", fermentation = "Fermentaci\\u00f3n",
  nitrate_reduction = "Reducci\\u00f3n de nitrato", nitrification = "Nitrificaci\\u00f3n",
  aerobic_ammonia_oxidation = "Oxidaci\\u00f3n aerobia de amonio",
  aerobic_nitrite_oxidation = "Oxidaci\\u00f3n aerobia de nitrito",
  nitrogen_fixation = "Fijaci\\u00f3n de nitr\\u00f3geno", ureolysis = "Ure\\u00f3lisis",
  methanotrophy = "Metanotrof\\u00eda", methylotrophy = "Metilotrof\\u00eda",
  hydrocarbon_degradation = "Degradaci\\u00f3n de hidrocarburos",
  aromatic_compound_degradation = "Degradaci\\u00f3n de compuestos arom\\u00e1ticos",
  xylanolysis = "Xilan\\u00f3lisis", sulfate_respiration = "Respiraci\\u00f3n de sulfato",
  iron_respiration = "Respiraci\\u00f3n de hierro", photoautotrophy = "Fotoautotrof\\u00eda",
  oxygenic_photoautotrophy = "Fotoautotrof\\u00eda oxig\\u00e9nica",
  plant_pathogen = "Pat\\u00f3genos vegetales",
  nonphotosynthetic_cyanobacteria = "Cianobacterias no fotosint\\u00e9ticas"
)
et_fap <- setNames(ifelse(top_fap %in% names(trad_fap), trad_fap[top_fap],
                          tools::toTitleCase(gsub("_", " ", top_fap))), top_fap)
perfil_h <- insumos$perfiles_parcela$FT_lifestyle_ANOTADAS
top_h <- names(sort(colMeans(perfil_h), decreasing = TRUE))[1:10]
trad_h <- c(
  soil_saprotroph = "Sapr\\u00f3trofos del suelo", wood_saprotroph = "Sapr\\u00f3trofos de madera",
  litter_saprotroph = "Sapr\\u00f3trofos de hojarasca", plant_pathogen = "Pat\\u00f3genos vegetales",
  animal_parasite = "Par\\u00e1sitos animales", mycoparasite = "Micopar\\u00e1sitos",
  foliar_endophyte = "End\\u00f3fitos foliares", root_endophyte = "End\\u00f3fitos radiculares",
  ectomycorrhizal = "Ectomicorr\\u00edzicos", sooty_mold = "Hongos de fumagina",
  unspecified_saprotroph = "Sapr\\u00f3trofos no especificados", lichenized = "Liquenizados",
  dung_saprotroph = "Sapr\\u00f3trofos de esti\\u00e9rcol",
  arbuscular_mycorrhizal = "Micorr\\u00edzicos arbusculares",
  `nectar/tap_saprotroph` = "Sapr\\u00f3trofos de n\\u00e9ctar o savia"
)
et_h <- setNames(ifelse(top_h %in% names(trad_h), trad_h[top_h],
                        tools::toTitleCase(gsub("_", " ", top_h))), top_h)

long_heat <- list()
heat_panel <- function(mat, seleccion, etiquetas, metodo, titulo, unidad) {
  m <- mat[, seleccion, drop = FALSE]
  z <- scale(m)
  z[!is.finite(z)] <- 0
  z <- pmax(pmin(z, 3), -3)
  d <- melt(data.table(ParcelaUID = rownames(m), m), id.vars = "ParcelaUID",
            variable.name = "Funcion", value.name = "Proporcion")
  dz <- melt(data.table(ParcelaUID = rownames(z), z), id.vars = "ParcelaUID",
             variable.name = "Funcion", value.name = "Z")
  d <- merge(d, dz, by = c("ParcelaUID", "Funcion"))
  d[, Cobertura := ambiente_para(ParcelaUID)$Cobertura]
  d[, Media_pct := 100 * colMeans(m)[match(Funcion, colnames(m))]]
  d[, Etiqueta := paste0(unname(etiquetas[as.character(Funcion)]),
                          "  [", sprintf("%.2f", Media_pct), "%]")]
  niveles <- d[match(seleccion, Funcion), Etiqueta]
  d[, Etiqueta := factor(Etiqueta, levels = rev(niveles))]
  d[, ParcelaUID := factor(ParcelaUID, levels = rownames(mat))]
  d[, `:=`(Metodo = metodo, Unidad_proporcion = unidad)]
  long_heat[[metodo]] <<- d
  ggplot(d, aes(ParcelaUID, Etiqueta, fill = Z)) +
    geom_tile(colour = "white", linewidth = 0.65) +
    facet_grid(. ~ Cobertura, scales = "free_x", space = "free_x") +
    scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                         midpoint = 0, limits = c(-3, 3), name = "Z por fila") +
    scale_x_discrete(labels = function(v) paste0("P", sub(".*0", "", v)), expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    labs(title = titulo, x = NULL, y = NULL) + tema_tesis(10) +
    theme(panel.grid = element_blank(), axis.ticks = element_blank(),
      strip.background = element_rect(fill = "#EDF1F4", colour = NA),
      plot.title = element_text(face = "bold", size = 12), legend.position = "right",
      plot.margin = margin(10, 12, 10, 12))
}

fh <- heat_panel(perfil_fap, top_fap, et_fap, "FAPROTAX",
    "a  Bacterias | grupos ecol\\u00f3gicos FAPROTAX", "Proporci\\u00f3n de asignaciones funcionales") /
  heat_panel(perfil_h, top_h, et_h, "FungalTraits",
    "b  Hongos | estilos de vida FungalTraits", "Proporci\\u00f3n de lecturas con estilo informativo")
fh <- fh + patchwork::plot_layout(guides = "collect", heights = c(12, 10)) +
  patchwork::plot_annotation(
    title = "Perfiles funcionales ecol\\u00f3gicos en bosque, cacao y caucho",
    caption = paste0(
      "Color: desviaci\\u00f3n respecto de la media de cada fila (Z); no indica significaci\\u00f3n. Entre corchetes: media de nueve parcelas.\n",
      "FAPROTAX: proporci\\u00f3n de asignaciones entre 54 grupos retenidos; las funciones pueden superponerse;\n",
      "la cobertura \\u00fanica fue 10,84% de las lecturas. FungalTraits: proporci\\u00f3n dentro de las lecturas con estilo informativo.\n",
      "Selecci\\u00f3n por abundancia media global, sin utilizar p."
    ))
fh <- fh & theme(plot.caption = element_text(hjust = 0, size = 8.5))
guardar_figura(fh, "Figura_O2_funcional_integrada_mapa_calor", 31, 30, objetivo = "Objetivo_2")

# Salidas tabulares y objeto reproducible.
guardar_tabla(qc_sub, "O2_faprotax_QC_submuestra", "Objetivo_2")
guardar_tabla(qc_parcela, "O2_faprotax_QC_parcela", "Objetivo_2")
guardar_tabla(qc_cobertura, "O2_faprotax_QC_cobertura", "Objetivo_2")
guardar_tabla(qc_global, "O2_faprotax_QC_global", "Objetivo_2")
guardar_tabla(data.table(ParcelaUID = rownames(perfil_fap), perfil_fap),
              "O2_faprotax_matriz_parcela", "Objetivo_2")
guardar_tabla(data.table(Funcion = top_fap, Etiqueta = unname(et_fap[top_fap]),
                         Media = colMeans(perfil_fap)[top_fap],
                         Criterio = "Doce grupos de mayor media global despues de exclusiones"),
              "O2_faprotax_seleccion_figura", "Objetivo_2")
guardar_tabla(rbindlist(list(fap$resumen, fap_sens$resumen)),
              "O2_faprotax_pruebas_y_sensibilidad", "Objetivo_2")
guardar_tabla(rbindlist(list(fap$marginal, fap_sens$marginal)),
              "O2_faprotax_RDA_marginales", "Objetivo_2")
guardar_tabla(rbindlist(list(fap$loo, fap_sens$loo)),
              "O2_faprotax_RDA_LOO", "Objetivo_2")
guardar_tabla(rbindlist(lapply(list(Principal = fap, Sin_Caucho_P1_R4 = fap_sens), function(z)
  data.table(Variable = names(z$VIF), VIF = as.numeric(z$VIF))), idcol = "Escenario"),
  "O2_faprotax_RDA_VIF", "Objetivo_2")
guardar_tabla(calidad_parcela, "O2_funcional_integrado_calidad_parcela", "Objetivo_2")
guardar_tabla(calidad_cobertura, "O2_funcional_integrado_calidad_cobertura", "Objetivo_2")
guardar_tabla(tabla_integrada, "O2_funcional_integrado_pruebas_principales", "Objetivo_2")
guardar_tabla(rbindlist(long_heat, fill = TRUE),
              "O2_funcional_integrado_mapa_calor_datos", "Objetivo_2")

saveRDS(list(
  FAPROTAX = fap, sensibilidad_sin_Caucho_P1_R4 = fap_sens,
  perfiles = list(FAPROTAX = perfil_fap, PICRUSt2 = previos$`16S`$matriz,
                  FungalTraits = previos$ITS2$matriz),
  calidad = list(global = qc_global, submuestra = qc_sub, parcela = calidad_parcela,
                 cobertura = calidad_cobertura),
  exclusiones = list(especificadas = excluir, presentes = excluir_presentes,
                     no_representadas = setdiff(excluir, excluir_presentes)),
  parametros = list(version = "FAPROTAX 1.2.12", funciones_retenidas = length(funciones),
                    unidad = "parcela", normalizacion = "proporcion de asignaciones retenidas",
                    transformacion = "Hellinger", permutaciones = 9999L)
), file.path(s$objetos, "O2_funcional_integrado_FAPROTAX.rds"))
capture.output(sessionInfo(), file = file.path(s$objetos, "O2_faprotax_sessionInfo.txt"))

print(fap$resumen)
print(fap_sens$resumen)
print(qc_cobertura)
message("Integracion funcional FAPROTAX, PICRUSt2 y FungalTraits completada.")
