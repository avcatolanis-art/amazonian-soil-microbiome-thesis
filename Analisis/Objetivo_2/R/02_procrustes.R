source("Analisis/00_comun/setup.R")
source("Analisis/00_comun/cargar.R")
requerir_paquetes(c("data.table", "vegan", "ggplot2", "ggrepel"))
SALIDA_O2 <- crear_salida("Objetivo_2")
VARIANTE_O2 <- Sys.getenv("O2_VARIANTE", "")
SUFIJO_O2 <- if (nzchar(VARIANTE_O2)) paste0("_", VARIANTE_O2) else ""
nombre_o2 <- function(x) paste0(x, SUFIJO_O2)
ARCHIVO_BASE_O2 <- Sys.getenv("O2_BASE_ARCHIVO", "O2_base_analitica.rds")
base_o2 <- readRDS(file.path(SALIDA_O2$objetos, ARCHIVO_BASE_O2))

ordenar_configuracion <- function(distancia, k) {
  z <- stats::cmdscale(distancia, k = k, add = TRUE, eig = TRUE)
  puntos <- z$points
  puntos[order(rownames(puntos)), , drop = FALSE]
}

ids <- Reduce(intersect, lapply(base_o2$distancias, function(x) attr(x, "Labels")))
d_its <- as.dist(as.matrix(base_o2$distancias$ITS2)[ids, ids])
d_16s <- as.dist(as.matrix(base_o2$distancias$`16S`)[ids, ids])

var_acumulada <- function(distancia) {
  z <- stats::cmdscale(distancia, k = attr(distancia, "Size") - 2L, add = TRUE, eig = TRUE)
  e <- z$eig[z$eig > sqrt(.Machine$double.eps)]
  100 * cumsum(e) / sum(e)
}
vac_its <- var_acumulada(d_its)
vac_16s <- var_acumulada(d_16s)
max_k <- min(length(vac_its), length(vac_16s), 7L)
k_principal <- which(vac_its[seq_len(max_k)] >= 60 & vac_16s[seq_len(max_k)] >= 60)[1]
if (is.na(k_principal)) k_principal <- max_k

sens <- lapply(seq_len(max_k), function(k) {
  x <- ordenar_configuracion(d_its, k)
  y <- ordenar_configuracion(d_16s, k)
  set.seed(SEMILLA + k)
  pr <- vegan::protest(x, y, permutations = 9999, symmetric = TRUE)
  data.table::data.table(Ejes = k, Correlacion_Procrustes = unname(pr$t0),
                         p = pr$signif, n_permutaciones = 9999L,
                         Var_acumulada_ITS2 = vac_its[k],
                         Var_acumulada_16S = vac_16s[k],
                         Regla_principal = k == k_principal)
})
sens <- data.table::rbindlist(sens)

x <- ordenar_configuracion(d_its, k_principal)
y <- ordenar_configuracion(d_16s, k_principal)
proc <- vegan::procrustes(x, y, symmetric = TRUE)
set.seed(SEMILLA)
ptest <- vegan::protest(x, y, permutations = 9999, symmetric = TRUE)

coord <- data.table::data.table(
  ParcelaUID = rownames(proc$X),
  ITS2_1 = proc$X[, 1], ITS2_2 = proc$X[, 2],
  Bacteria_1 = proc$Yrot[, 1], Bacteria_2 = proc$Yrot[, 2]
)
coord <- merge(coord, base_o2$suelos[, .(ParcelaUID, Cobertura)], by = "ParcelaUID")
coord[, Cobertura := factor(Cobertura, levels = c("Bosque", "Cacao", "Caucho"))]

p <- ggplot2::ggplot(coord) +
  ggplot2::geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
  ggplot2::geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.3) +
  ggplot2::geom_segment(ggplot2::aes(x = ITS2_1, y = ITS2_2,
    xend = Bacteria_1, yend = Bacteria_2, colour = Cobertura),
    arrow = grid::arrow(length = grid::unit(0.12, "cm")), alpha = 0.75,
    show.legend = FALSE) +
  ggplot2::geom_point(ggplot2::aes(ITS2_1, ITS2_2, colour = Cobertura),
    size = 3, shape = 16) +
  ggplot2::geom_point(ggplot2::aes(Bacteria_1, Bacteria_2, colour = Cobertura),
    size = 3, shape = 17, show.legend = FALSE) +
  ggrepel::geom_text_repel(ggplot2::aes(Bacteria_1, Bacteria_2, label = ParcelaUID),
    size = 3, show.legend = FALSE) +
  ggplot2::scale_colour_manual(values = PALETA_COBERTURA, drop = FALSE) +
  ggplot2::labs(
    title = "Concordancia entre la composicion fungica y bacteriana",
    subtitle = sprintf("Procrustes simetrico con %d ejes, r = %.3f; p = %.4f",
                       k_principal, ptest$t0, ptest$signif),
    x = "Dimension 1", y = "Dimension 2",
    caption = "La prueba usa el minimo de ejes que retiene >=60% en ambos marcadores; se proyectan las dimensiones 1 y 2.\nCirculo: ITS2; triangulo: 16S rotado. Cada flecha une la misma parcela.") +
  tema_tesis()
guardar_figura(p, nombre_o2("Figura_O2_02_Procrustes_ITS2_16S"), 18, 14, objetivo = "Objetivo_2")

# Sensibilidad usando exclusivamente las 38 submuestras presentes en ambos marcadores.
ids_pair <- base_o2$mapa_pareado$SampleID
perfil_parcela <- function(matriz, meta, ids) {
  z <- matriz[ids, , drop = FALSE]
  z <- z / rowSums(z)
  parcelas <- meta[match(ids, SampleID), ParcelaUID]
  agregado <- rowsum(z, group = parcelas, reorder = TRUE) / as.vector(table(parcelas)[sort(unique(parcelas))])
  agregado <- sqrt(agregado / rowSums(agregado))
  stats::dist(agregado, method = "euclidean")
}
d_pair_its <- perfil_parcela(conteos_ITS2, meta_ITS2, ids_pair)
d_pair_16 <- perfil_parcela(conteos_16S, meta_16S, ids_pair)
xp <- ordenar_configuracion(d_pair_its, k_principal)
yp <- ordenar_configuracion(d_pair_16, k_principal)
set.seed(SEMILLA + 100L)
ptest_pair <- vegan::protest(xp, yp, permutations = 9999, symmetric = TRUE)

resumen <- data.table::data.table(
  Escenario = c("Principal: parcelas, Hellinger rarefaccion repetida",
                "Sensibilidad: 38 submuestras pareadas, Hellinger sin rarefaccion"),
  Ejes = k_principal,
  Correlacion_Procrustes = c(ptest$t0, ptest_pair$t0),
  p = c(ptest$signif, ptest_pair$signif),
  n_parcelas = 9L, n_permutaciones = 9999L
)
guardar_tabla(resumen, nombre_o2("O2_procrustes_resumen"), "Objetivo_2")
guardar_tabla(sens, nombre_o2("O2_procrustes_sensibilidad_ejes"), "Objetivo_2")
guardar_tabla(coord, nombre_o2("O2_procrustes_coordenadas"), "Objetivo_2")
saveRDS(list(procrustes = proc, protest = ptest, sensibilidad_pareada = ptest_pair,
             coordenadas = coord, sensibilidad_ejes = sens),
        file.path(SALIDA_O2$objetos, paste0(nombre_o2("O2_procrustes_resultados"), ".rds")))
message("Procrustes terminado.")
