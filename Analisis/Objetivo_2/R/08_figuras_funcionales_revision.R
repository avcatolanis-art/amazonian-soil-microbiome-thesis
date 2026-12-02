# Figuras funcionales revisadas (versión final de la tesis).
# Figura 12: mapas de calor FAPROTAX (A), FungalTraits (B) y rutas MetaCyc seleccionadas (C).
# Figura 13: PC1 de rutas MetaCyc frente al NSTI (A) y PCA de estilos FungalTraits (B).
# Figura 14: variación explicada por la cobertura y por pH + BT en composición y perfiles funcionales.
# Solo reorganiza resultados ya calculados; no ejecuta análisis nuevos, salvo el PCA de FungalTraits
# para obtener el porcentaje de variación de sus ejes.

suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(data.table); library(ggrepel); library(vegan)
})
args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", args[grep("^--file=", args)])
O2 <- normalizePath(file.path(dirname(script), ".."), winslash = "/")
O1 <- file.path(dirname(O2), "Objetivo_1")
TAB <- file.path(O2, "resultados", "tablas")
PER <- file.path(O2, "resultados", "funcionales", "perfiles_parcela")
FIG <- file.path(O2, "resultados", "figuras")

PALETA <- c(Bosque = "#009E73", Cacao = "#D55E00", Caucho = "#0072B2")
coma <- function(x, d = 2) formatC(x, format = "f", digits = d, decimal.mark = ",")
eje_coma <- function(d = 2) function(x) formatC(x, format = "f", digits = d, decimal.mark = ",")
tema <- function(bs = 10) theme_bw(base_size = bs, base_family = "sans") +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "#E6E6E6", linewidth = 0.25),
        axis.text = element_text(colour = "black"), axis.title = element_text(colour = "black"),
        legend.title = element_blank(), legend.position = "bottom",
        plot.title = element_text(face = "bold", size = bs + 1))
guardar <- function(g, nombre, ancho, alto) {
  ggsave(file.path(FIG, paste0(nombre, ".png")), g, width = ancho, height = alto,
         units = "cm", dpi = 300, bg = "white")
}

# ---------------- Figura 12 ----------------
heat <- fread(file.path(TAB, "O2_funcional_integrado_mapa_calor_datos.tsv"))
heat[, Etiqueta := gsub("(\\d)%", "\\1 %", gsub("(\\d)\\.(\\d)", "\\1,\\2", Etiqueta))]
mc <- fread(file.path(PER, "perfil_MetaCyc_parcela.tsv"))
sel <- fread(file.path(TAB, "O2_funcional_seleccion_MetaCyc.tsv"))
m <- as.matrix(mc[, sel$pathway, with = FALSE]); rownames(m) <- mc$ParcelaUID
z <- scale(m); z[!is.finite(z)] <- 0; z <- pmax(pmin(z, 3), -3)
dmc <- data.table(ParcelaUID = rep(rownames(m), ncol(m)),
                  Funcion = rep(colnames(m), each = nrow(m)),
                  Z = as.vector(z), Proporcion = as.vector(m))
dmc[, Cobertura := mc$Cobertura[match(ParcelaUID, mc$ParcelaUID)]]
dmc[, Etiqueta := paste0(sel$Etiqueta[match(Funcion, sel$pathway)], "  [",
                         coma(100 * colMeans(m)[Funcion]), " %]")]
dmc[, Etiqueta := factor(Etiqueta, levels = rev(unique(Etiqueta[match(sel$pathway, Funcion)])))]
dmc[, Metodo := "MetaCyc"]

panel_heat <- function(d, titulo) {
  if (!is.factor(d$Etiqueta)) {
    niveles <- unique(d$Etiqueta)
    d[, Etiqueta := factor(Etiqueta, levels = rev(niveles))]
  }
  d[, ParcelaUID := factor(ParcelaUID, levels = sort(unique(ParcelaUID)))]
  ggplot(d, aes(ParcelaUID, Etiqueta, fill = Z)) +
    geom_tile(colour = "white", linewidth = 0.65) +
    facet_grid(. ~ Cobertura, scales = "free_x", space = "free_x") +
    scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0,
                         limits = c(-3, 3), name = "Z por fila") +
    scale_x_discrete(labels = function(v) paste0("P", sub(".*0", "", v)), expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    labs(title = titulo, x = NULL, y = NULL) + tema(10) +
    theme(panel.grid = element_blank(), axis.ticks = element_blank(),
          strip.background = element_rect(fill = "#EDF1F4", colour = NA),
          strip.text = element_text(face = "bold"),
          legend.position = "right", legend.title = element_text(size = 9))
}
f12 <- panel_heat(heat[Metodo == "FAPROTAX"], "A  Bacterias: grupos ecológicos (FAPROTAX)") /
  panel_heat(heat[Metodo == "FungalTraits"], "B  Hongos: estilos de vida (FungalTraits)") /
  panel_heat(dmc, "C  Bacterias: rutas metabólicas seleccionadas (PICRUSt2)") +
  plot_layout(guides = "collect", heights = c(12, 10, 8))
guardar(f12, "Figura_12_funcional_mapas_calor_final", 31, 36)

# ---------------- Figura 13 ----------------
cal <- fread(file.path(TAB, "O2_funcional_integrado_calidad_parcela.tsv"))
p16 <- fread(file.path(TAB, "O2_funcional_16S_coordenadas_PCA.tsv"))
p16[, NSTI := cal$PICRUSt2_NSTI[match(ParcelaUID, cal$ParcelaUID)]]
var_mc <- 60.1
gA <- ggplot(p16, aes(NSTI, PC1)) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "grey55",
              linetype = "dashed", linewidth = 0.5) +
  geom_point(aes(colour = Cobertura), size = 3.2) +
  geom_text_repel(aes(label = ParcelaUID), size = 3, seed = 42, box.padding = 0.35) +
  scale_colour_manual(values = PALETA) +
  scale_x_continuous(labels = eje_coma(2)) + scale_y_continuous(labels = eje_coma(2)) +
  labs(title = "A  Bacterias: rutas MetaCyc frente al NSTI",
       x = "NSTI ponderado (distancia a los genomas de referencia)",
       y = paste0("PC1 de las rutas MetaCyc (", coma(var_mc, 1), " %)")) + tema(10)

ft <- fread(file.path(PER, "perfil_FT_lifestyle_parcela_ANOTADAS.tsv"))
mf <- as.matrix(ft[, -(1:2)]); rownames(mf) <- ft$ParcelaUID
mf <- mf[, colSums(mf) > 0, drop = FALSE]
pc <- prcomp(decostand(mf, "hellinger"), center = TRUE, scale. = FALSE)
ve <- 100 * pc$sdev^2 / sum(pc$sdev^2)
pits <- fread(file.path(TAB, "O2_funcional_ITS2_coordenadas_PCA.tsv"))
chk <- abs(cor(pc$x[pits$ParcelaUID, 1], pits$PC1))
message("Correlación |r| entre PC1 recalculado y el de la tabla: ", round(chk, 4))
dft <- data.table(ParcelaUID = rownames(pc$x), PC1 = pc$x[, 1], PC2 = pc$x[, 2],
                  Cobertura = ft$Cobertura)
gB <- ggplot(dft, aes(PC1, PC2)) +
  geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
  geom_point(aes(colour = Cobertura), size = 3.2) +
  geom_text_repel(aes(label = ParcelaUID), size = 3, seed = 42, box.padding = 0.35) +
  scale_colour_manual(values = PALETA) +
  scale_x_continuous(labels = eje_coma(2)) + scale_y_continuous(labels = eje_coma(2)) +
  labs(title = "B  Hongos: estilos de vida (FungalTraits)",
       x = paste0("PC1 (", coma(ve[1], 1), " %)"), y = paste0("PC2 (", coma(ve[2], 1), " %)")) + tema(10)
f13 <- (gA | gB) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
guardar(f13, "Figura_13_funcional_NSTI_FungalTraits_final", 26, 12.5)

# ---------------- Figura 14 ----------------
per <- fread(file.path(O1, "resultados", "tablas", "O1_beta_PERMANOVA_PERMDISP_Hellinger.tsv"))[Prueba == "PERMANOVA"]
dbr <- fread(file.path(TAB, "O2_dbrda_resumen_Hellinger.tsv"))
dbp <- fread(file.path(TAB, "O2_dbrda_pruebas_Hellinger.tsv"))[Prueba == "Modelo global pH + BT" & Termino == "Model"]
fun <- fread(file.path(TAB, "O2_funcional_integrado_pruebas_principales.tsv"))
filas <- rbind(
  data.table(Conjunto = "Hongos: composición (ITS2)", Grupo = "Composición",
             Cob = per[Marcador == "ITS2", R2], pCob = per[Marcador == "ITS2", p],
             Sue = dbr[Marcador == "ITS2", R2_ajustado][1], pSue = dbp[Marcador == "ITS2", p]),
  data.table(Conjunto = "Bacterias: composición (16S)", Grupo = "Composición",
             Cob = per[Marcador == "16S", R2], pCob = per[Marcador == "16S", p],
             Sue = dbr[Marcador == "16S", R2_ajustado][1], pSue = dbp[Marcador == "16S", p]),
  rbindlist(lapply(list(c("Hongos FungalTraits", "Hongos: estilos de vida (FungalTraits)"),
                        c("Bacterias FAPROTAX", "Bacterias: grupos ecológicos (FAPROTAX)"),
                        c("Bacterias PICRUSt2", "Bacterias: rutas metabólicas (PICRUSt2)")), function(v)
    data.table(Conjunto = v[2], Grupo = "Función inferida",
               Cob = fun[Metodo == v[1] & grepl("^Cobertura", Prueba), R2],
               pCob = fun[Metodo == v[1] & grepl("^Cobertura", Prueba), p_nominal],
               Sue = fun[Metodo == v[1] & grepl("^RDA", Prueba), R2_ajustado],
               pSue = fun[Metodo == v[1] & grepl("^RDA", Prueba), p_nominal])))
)
print(filas)
largo <- rbind(filas[, .(Conjunto, Grupo, Prueba = "Cobertura (R²)", Valor = Cob, p = pCob)],
               filas[, .(Conjunto, Grupo, Prueba = "pH y bases totales (R² ajustado)", Valor = Sue, p = pSue)])
largo[, Sig := ifelse(p < 0.05, "p < 0,05", "p ≥ 0,05")]
largo[, Conjunto := factor(Conjunto, levels = rev(filas$Conjunto))]
largo[, Grupo := factor(Grupo, levels = c("Composición", "Función inferida"))]
largo[, Etq := paste0(coma(Valor, 3), "  (p = ", ifelse(p < 0.01, coma(p, 4), coma(p, 3)), ")")]
f14 <- ggplot(largo, aes(Valor, Conjunto)) +
  geom_segment(aes(x = 0, xend = Valor, yend = Conjunto), colour = "grey70", linewidth = 0.6) +
  geom_point(aes(fill = Sig), shape = 21, size = 3.6, colour = "grey20", stroke = 0.7) +
  geom_text(aes(label = Etq), hjust = -0.18, size = 3) +
  scale_fill_manual(values = c("p < 0,05" = "grey20", "p ≥ 0,05" = "white")) +
  scale_x_continuous(limits = c(0, 0.62), breaks = seq(0, 0.4, 0.1), labels = eje_coma(1),
                     expand = expansion(mult = c(0, 0.02))) +
  facet_grid(Grupo ~ Prueba, scales = "free_y", space = "free_y") +
  labs(x = "Proporción de variación explicada", y = NULL) + tema(10) +
  theme(strip.background = element_rect(fill = "#EDF1F4", colour = NA),
        strip.text = element_text(face = "bold"), panel.grid.major.y = element_blank())
guardar(f14, "Figura_14_variacion_explicada_final", 26, 11)
message("Figuras guardadas en ", FIG)
