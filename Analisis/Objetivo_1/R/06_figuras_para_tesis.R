# Presentacion de resultados existentes. No ejecuta estimadores ni pruebas.
source("Analisis/00_comun/setup.R", encoding = "UTF-8")
requerir_paquetes(c("data.table", "ggplot2", "ggrepel", "patchwork"))
base   <- file.path(RUTAS$objetivo_1, "resultados")
base_h <- file.path(RUTAS$objetivo_1, "resultados")
leer <- function(nombre) data.table::fread(file.path(base, "tablas", paste0(nombre, ".tsv")))
leer_suelo <- function(nombre) data.table::fread(file.path(SALIDA$tablas, paste0(nombre, ".tsv")))
FUENTE_TESIS <- "serif"
pal <- PALETA_COBERTURA
alfa <- leer("O1_alfa_Hill_parcela")
alfa[, Cobertura := factor(Cobertura, levels = names(pal))]
q_titulos <- c("q = 0  Riqueza", "q = 1  exp(Shannon)", "q = 2  1/Simpson")
panels <- list()
for (m in c("ITS2", "16S")) for (q in 0:2) {
  dat <- alfa[Marcador == m & Order.q == q]
  res <- dat[, .(media = mean(Diversidad), de = sd(Diversidad)), by = Cobertura]
  panels[[length(panels)+1L]] <- ggplot2::ggplot(dat, ggplot2::aes(Cobertura, Diversidad)) +
    ggplot2::geom_errorbar(data = res, ggplot2::aes(x = Cobertura, ymin = media-de, ymax = media+de),
                          inherit.aes = FALSE, width = .16, linewidth = .35) +
    ggplot2::geom_point(ggplot2::aes(colour = Cobertura), size = 2,
                        position = ggplot2::position_jitter(width = .045, height = 0, seed = 42)) +
    ggplot2::geom_point(data = res, ggplot2::aes(Cobertura, media), inherit.aes = FALSE,
                        shape = 95, size = 7) +
    ggplot2::scale_colour_manual(values = pal) +
    ggplot2::labs(title = paste(m, q_titulos[q+1L], sep = " | "), x = NULL,
                  y = if(q == 0) "Diversidad efectiva" else NULL) +
    tema_tesis(10) + ggplot2::theme(legend.position = "none",
                                  plot.title = ggplot2::element_text(size = 10),
                                  axis.text.x = ggplot2::element_text(angle = 25,hjust=1))
}
guardar_figura(patchwork::wrap_plots(panels,ncol=3),"O1_Tesis_F03_alfa",ancho=22,alto=15)

pc <- data.table::fread(file.path(base_h,"tablas","O1_beta_coordenadas_PCoA_Hellinger.tsv"))
coord_plot <- function(dat, title, xlab, ylab, x="Eje1",y="Eje2") {
  ggplot2::ggplot(dat, ggplot2::aes(.data[[x]],.data[[y]], colour=Cobertura,label=ParcelaUID)) +
    ggplot2::geom_hline(yintercept=0,colour="grey85",linewidth=.3) +
    ggplot2::geom_vline(xintercept=0,colour="grey85",linewidth=.3) +
    ggplot2::geom_point(size=2.5) +
    ggrepel::geom_text_repel(seed=42,size=3,min.segment.length=0,max.overlaps=Inf,
                            box.padding=.3,point.padding=.3,show.legend=FALSE) +
    ggplot2::scale_colour_manual(values=pal) +
    ggplot2::scale_x_continuous(expand=ggplot2::expansion(mult=.13)) +
    ggplot2::scale_y_continuous(expand=ggplot2::expansion(mult=.13)) +
    ggplot2::coord_fixed() + ggplot2::labs(title=title,x=xlab,y=ylab) + tema_tesis(11)
}
panels <- lapply(c("ITS2","16S"), function(m) {
  z <- pc[Marcador==m]
  coord_plot(z,m,sprintf("PCoA 1 (%.1f %%)",z$VarEje1[1]),sprintf("PCoA 2 (%.1f %%)",z$VarEje2[1]))
})
fig <- patchwork::wrap_plots(panels,ncol=2,guides="collect") +
  patchwork::plot_annotation(tag_levels="A") & ggplot2::theme(legend.position="bottom")
guardar_figura(fig,"O1_Tesis_F04_Hellinger",ancho=22,alto=13)

# La Figura 5 y sus suplementos se generan en 06_taxonomia_detallada.R,
# porque requieren auditar la cobertura de clasificacion y fijar el rango por marcador.

scores<-leer_suelo("O1_suelos_PCA_scores"); cargas<-leer_suelo("O1_suelos_PCA_cargas")
va<-leer_suelo("O1_suelos_PCA_varianza")
fig<-coord_plot(scores,"",sprintf("PC1 (%.1f %%)",va$Varianza_porcentaje[1]),
                sprintf("PC2 (%.1f %%)",va$Varianza_porcentaje[2]),"PC1","PC2") +
  ggplot2::geom_segment(data=cargas,ggplot2::aes(x=0,y=0,xend=PC1_graf,yend=PC2_graf),
                       inherit.aes=FALSE,arrow=grid::arrow(length=grid::unit(.15,"cm")),colour="grey35") +
  ggrepel::geom_text_repel(data=cargas,
                         ggplot2::aes(PC1_graf,PC2_graf,label=ifelse(Variable=="log10_P","log10(P)",
                           ifelse(Variable=="Acidez","Acidez int.",Variable))),
                         inherit.aes=FALSE,
                         colour="grey20",size=3.3,seed=42,min.segment.length=0)
guardar_figura(fig,"O1_Tesis_F06_suelos_PCA",ancho=18,alto=14)

suelo <- leer_suelo("O1_suelos_valores_parcela")
seleccion <- data.table::melt(
  suelo,
  id.vars=c("ParcelaUID","Cobertura"),
  measure.vars=c("pH (1:1)","Acidez intercambiable (cmol(+)/kg)","CO (%)","CIC (cmol(+)/kg)",
                 "P disponible (mg/kg)","BT (cmol(+)/kg)"),
  variable.name="Variable",value.name="Valor"
)
etiquetas <- c(
  "pH (1:1)"="pH",
  "Acidez intercambiable (cmol(+)/kg)"="Acidez intercambiable (cmol(+)/kg)",
  "CO (%)"="Carbono org\\u00e1nico (%)",
  "CIC (cmol(+)/kg)"="CIC (cmol(+)/kg)",
  "P disponible (mg/kg)"="P disponible (mg/kg)",
  "BT (cmol(+)/kg)"="Bases totales (cmol(+)/kg)"
)
seleccion[, Variable := factor(Variable,levels=names(etiquetas),labels=etiquetas)]
seleccion[, Cobertura := factor(Cobertura,levels=names(pal))]
fig <- ggplot2::ggplot(seleccion,ggplot2::aes(Cobertura,Valor,colour=Cobertura)) +
  ggplot2::geom_point(size=2.2,position=ggplot2::position_jitter(width=.045,height=0,seed=42)) +
  ggplot2::stat_summary(fun=mean,geom="crossbar",colour="black",width=.42,linewidth=.4) +
  ggplot2::stat_summary(fun.data=ggplot2::mean_sdl,fun.args=list(mult=1),geom="errorbar",
                       colour="black",width=.14,linewidth=.35) +
  ggplot2::facet_wrap(~Variable,scales="free_y",ncol=3) +
  ggplot2::scale_colour_manual(values=pal) +
  ggplot2::labs(x=NULL,y=NULL) + tema_tesis(10) +
  ggplot2::theme(legend.position="none",strip.text=ggplot2::element_text(size=9),
                 axis.text.x=ggplot2::element_text(angle=25,hjust=1))
guardar_figura(fig,"O1_Tesis_F07_suelos_variables",ancho=22,alto=14)
message("Figuras para tesis generadas a partir de tablas guardadas.")
