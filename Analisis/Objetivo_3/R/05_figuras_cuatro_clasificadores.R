# Figuras del clasificador con cuatro modelos (RF, RL, SVM y consenso).
# Figura 17: cobertura predicha por parcela y modelo. Figura 18: SHAP del consenso.
# Figura S16: distribuciones nulas de la exactitud. Lee modelos_servidor/resultados/resultados.
suppressPackageStartupMessages({ library(ggplot2); library(data.table); library(patchwork) })
args <- commandArgs(trailingOnly = FALSE)
O3 <- normalizePath(file.path(dirname(sub("^--file=", "", args[grep("^--file=", args)])), ".."), winslash = "/")
RES <- file.path(O3, "modelos_servidor", "resultados", "resultados")
FIG <- file.path(O3, "resultados", "figuras")
PAL <- c(Bosque = "#009E73", Cacao = "#D55E00", Caucho = "#0072B2")
NIV <- c("Bosque", "Cacao", "Caucho")
ETQ <- c(RF = "Bosque aleatorio", RL = "Regresión logística L2", SVM = "SVM lineal", Consenso = "Consenso")
coma <- function(d) function(x) formatC(x, format = "f", digits = d, decimal.mark = ",")
tema <- theme_bw(base_size = 10, base_family = "sans") +
  theme(panel.grid.minor = element_blank(), axis.text = element_text(colour = "black"),
        strip.background = element_rect(fill = "#EDF1F4", colour = NA), strip.text = element_text(face = "bold"),
        legend.position = "bottom")

# ---- Figura 17
pr <- fread(file.path(RES, "predicciones_LOPO.tsv"))
pr[, Predicha := NIV[max.col(as.matrix(.SD), ties.method = "first")], .SDcols = NIV]
pr[, Acierto := ifelse(Predicha == Observada, "✓", "✗")]
pr[, Modelo := factor(ETQ[Modelo], levels = rev(ETQ))]
pr[, Marcador := factor(ifelse(Marcador == "16S", "A  Bacterias (16S)", "B  Hongos (ITS2)"))]
pr[, Observada := factor(Observada, NIV)]
setorder(pr, Observada, ParcelaUID)
pr[, ParcelaUID := factor(ParcelaUID, levels = unique(ParcelaUID))]
f17 <- ggplot(pr, aes(ParcelaUID, Modelo, fill = Predicha)) +
  geom_tile(colour = "white", linewidth = 1.2) +
  geom_text(aes(label = Acierto), colour = "white", size = 5, fontface = "bold") +
  facet_grid(Marcador ~ Observada, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = PAL, name = "Cobertura predicha") +
  labs(x = "Parcela excluida del entrenamiento (agrupada por cobertura observada)", y = NULL) + tema +
  theme(panel.grid = element_blank(), axis.ticks = element_blank(), legend.title = element_text(size = 9))
ggsave(file.path(FIG, "Figura_17_cuatro_clasificadores.png"), f17, width = 22, height = 12, units = "cm", dpi = 300, bg = "white")

# ---- Figura 18
res <- fread(file.path(RES, "shap_resumen.tsv"))
top <- fread(file.path(RES, "shap_top4_por_modelo.tsv"))
con <- fread(file.path(RES, "shap_concordancia_entre_modelos.tsv"))
cons <- res[Modelo == "Consenso"][order(-SHAP_abs_medio), head(.SD, 4L), by = .(Marcador, Cobertura_objetivo)]
cons <- merge(cons, con[, .(Marcador, Cobertura_objetivo, Variable, Modelos_en_top4)],
              by = c("Marcador", "Cobertura_objetivo", "Variable"), all.x = TRUE)
cons[is.na(Modelos_en_top4), Modelos_en_top4 := 0L]
cons[, Robusto := ifelse(Modelos_en_top4 == 3L, "En los tres algoritmos", "En uno o dos algoritmos")]
cons[, Direccion := ifelse(SHAP_medio >= 0, "Aumenta la probabilidad", "Reduce la probabilidad")]
cons[, Marcador := ifelse(Marcador == "16S", "A  Bacterias (16S)", "B  Hongos (ITS2)")]
cons[, Cobertura_objetivo := factor(Cobertura_objetivo, NIV)]
# Candidatus en cursiva y el epíteto en redonda; SWB02 no es un nombre formal
cons[, Etq := fifelse(grepl("^Candidatus ", Variable), paste0("italic(Candidatus)~", sub("^Candidatus ", "", Variable)),
                      fifelse(grepl("^[A-Z][a-z]+$", Variable), paste0("italic(", Variable, ")"), paste0("'", Variable, "'")))]
cons[, Orden := paste(Marcador, Cobertura_objetivo, Variable)]
cons[, Orden := factor(Orden, levels = Orden[order(Marcador, Cobertura_objetivo, SHAP_abs_medio)])]
xmax <- max(cons$SHAP_abs_medio) * 1.08
panel18 <- function(m) {
  dd <- cons[Marcador == m]
  ggplot(dd, aes(SHAP_abs_medio, Orden)) +
    geom_segment(aes(x = 0, xend = SHAP_abs_medio, yend = Orden), colour = "grey70") +
    geom_point(aes(shape = Robusto, fill = Direccion, size = Parcelas_seleccionado), colour = "grey15", stroke = 0.6) +
    scale_shape_manual(values = c("En los tres algoritmos" = 21, "En uno o dos algoritmos" = 24), name = NULL, drop = FALSE) +
    scale_fill_manual(values = c("Aumenta la probabilidad" = "grey20", "Reduce la probabilidad" = "white"), name = NULL, drop = FALSE) +
    scale_size_continuous(range = c(2, 4.2), limits = c(1, 3), breaks = 1:3, name = "Parcelas con el género") +
    scale_y_discrete(labels = function(v) parse(text = dd$Etq[match(v, dd$Orden)])) +
    scale_x_continuous(labels = coma(2), limits = c(0, xmax), expand = c(0, 0)) +
    facet_grid(Cobertura_objetivo ~ Marcador, scales = "free_y", space = "free_y") +
    labs(x = "|SHAP| medio del consenso", y = NULL) + tema
}
cons[, Robusto := factor(Robusto, c("En los tres algoritmos", "En uno o dos algoritmos"))]
cons[, Direccion := factor(Direccion, c("Aumenta la probabilidad", "Reduce la probabilidad"))]
f18 <- (panel18("A  Bacterias (16S)") | panel18("B  Hongos (ITS2)")) +
  plot_layout(guides = "collect") &
  guides(fill = guide_legend(override.aes = list(shape = 21, size = 3), order = 1),
         shape = guide_legend(override.aes = list(size = 3, fill = "grey60"), order = 2),
         size = guide_legend(order = 3)) &
  theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0, "pt"), legend.title = element_text(size = 9))
ggsave(file.path(FIG, "Figura_18_SHAP_consenso.png"), f18, width = 22, height = 13.5, units = "cm", dpi = 300, bg = "white")

# ---- Figura S16
nulo <- fread(file.path(RES, "distribucion_nula.tsv"))
obs <- fread(file.path(RES, "metricas_observadas.tsv"))
for (d in list(nulo, obs)) {
  d[, Modelo := factor(ETQ[Modelo], levels = ETQ)]
  d[, Marcador := factor(ifelse(Marcador == "16S", "Bacterias (16S)", "Hongos (ITS2)"))]
}
fS16 <- ggplot(nulo, aes(Exactitud)) +
  geom_histogram(binwidth = 1/9, boundary = -1/18, fill = "grey75", colour = "white") +
  geom_vline(data = obs, aes(xintercept = Exactitud), colour = "#B2182B", linewidth = 0.8) +
  facet_grid(Marcador ~ Modelo) +
  scale_x_continuous(breaks = seq(0, 1, by = 2/9), labels = coma(2)) +
  labs(x = "Exactitud bajo 499 permutaciones de las etiquetas", y = "Frecuencia") + tema
ggsave(file.path(FIG, "Figura_S16_nulas_cuatro_clasificadores.png"), fS16, width = 22, height = 11, units = "cm", dpi = 300, bg = "white")
message("Figuras guardadas en ", FIG)
