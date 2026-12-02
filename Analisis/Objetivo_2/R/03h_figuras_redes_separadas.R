source("Analisis/00_comun/setup.R")
requerir_paquetes(c("data.table","igraph","ggraph","ggplot2","patchwork"))
salida <- crear_salida("Objetivo_2")
su <- readRDS(file.path(salida$objetos,"O2_red_separadas_entrada.rds"))$suelos
resumen <- list()
for (marcador in c("16S","ITS2")) {
  pr <- paste0("O2_red_separadas_",marcador)
  x <- readRDS(file.path(salida$objetos,paste0(pr,"_resultados.rds")))
  e <- x$entrada
  a <- if (!is.null(x$asociaciones_estabilidad)) x$asociaciones_estabilidad else x$resultado$asociaciones
  sig <- data.table::copy(a[q_omnibus<0.1])
  titulo_reino <- if (marcador=="16S") "Bacterias" else "Hongos"
  familias <- colnames(e$cuentas)
  meta_p <- unique(e$meta[,.(ParcelaUID,Cobertura)])
  meta_p <- meta_p[match(rownames(e$prop_parcela),ParcelaUID)]
  medias <- rowsum(e$prop_parcela,as.character(meta_p$Cobertura),reorder=TRUE)/3
  nod <- data.table::data.table(Taxon=familias,
    Abundancia_media=colMeans(e$prop_parcela),
    Mayor_media_observada=rownames(medias)[max.col(t(medias),ties.method="first")])
  nod[, Grado:=0L]
  if (nrow(sig)) {
    g <- igraph::graph_from_data_frame(sig[,.(from=Taxon_1,to=Taxon_2,
      r=r_descriptivo,q=q_omnibus)],directed=FALSE,
      vertices=nod[,.(name=Taxon,Abundancia_media,Mayor_media_observada)])
    nod[,Grado:=as.integer(igraph::degree(g)[Taxon])]
    g <- igraph::induced_subgraph(g,vids=igraph::V(g)[igraph::degree(g)>0])
    igraph::V(g)$Grado <- igraph::degree(g)
    igraph::E(g)$Signo <- ifelse(igraph::E(g)$r>=0,"Positivo","Negativo")
    set.seed(42)
    lay <- igraph::layout_with_fr(g,weights=pmax(abs(igraph::E(g)$r),0.05),niter=3000)
    p <- ggraph::ggraph(g,layout="manual",x=lay[,1],y=lay[,2]) +
      ggraph::geom_edge_link(ggplot2::aes(edge_colour=Signo),edge_width=0.5,alpha=0.35) +
      ggraph::geom_node_point(ggplot2::aes(size=Grado,fill=Mayor_media_observada),
        shape=21,colour="white",stroke=0.6) +
      ggraph::geom_node_text(ggplot2::aes(label=name),repel=TRUE,size=2.8,
        max.overlaps=Inf,point.padding=0.2,box.padding=0.35,segment.alpha=0.35) +
      ggraph::scale_edge_colour_manual(values=c(Positivo="#397FA6",Negativo="#C66A42"),
                                      name="Signo de r (descriptivo)") +
      ggplot2::scale_fill_manual(values=PALETA_COBERTURA,
        name="Cobertura con mayor\nabundancia media observada") +
      ggplot2::scale_size_continuous(range=c(3,9),name="N\\u00famero de conexiones") +
      ggplot2::guides(size=ggplot2::guide_legend(override.aes=list(
        fill="#647786",colour="#253746",shape=21,stroke=0.3)),
        fill=ggplot2::guide_legend(override.aes=list(size=4))) +
      ggplot2::labs(title=paste0(titulo_reino,": red de coabundancia entre familias"),
        subtitle=paste0(igraph::vcount(g)," familias conectadas \\u00b7 ",nrow(sig),
          " aristas con q \\u00f3mnibus < 0,10 \\u00b7 ",nrow(e$cuentas)," submuestras / 9 parcelas"),
        caption=paste0(ncol(e$cuentas)," familias evaluadas. TestNet 1.0; permutaciones por parcela y tama\\u00f1o.\n",
          "El color del nodo describe abundancia observada, no especificidad. Las aristas no demuestran interacciones.")) +
      ggplot2::theme_void(base_family=FUENTE_TESIS) +
      ggplot2::theme(legend.position="bottom",plot.margin=ggplot2::margin(18,30,18,30),
        plot.title=ggplot2::element_text(size=16,face="bold"),
        plot.subtitle=ggplot2::element_text(size=11),
        plot.caption=ggplot2::element_text(size=9,hjust=0),
        legend.title=ggplot2::element_text(size=9),
        legend.text=ggplot2::element_text(size=9)) +
      ggplot2::coord_cartesian(clip="off")
    guardar_figura(p,paste0("Figura_O2_red_",marcador),32,25,objetivo="Objetivo_2")
    saveRDS(list(grafo=g,coordenadas=lay,nodos=nod,aristas=sig),
      file.path(salida$objetos,paste0(pr,"_grafo.rds")))
  } else {
    # Mostrar los nodos evaluados sin inventar conexiones.
    pos <- data.table::data.table(Taxon=familias,
      xx=cos(seq(0,2*pi,length.out=length(familias)+1)[-1]),
      yy=sin(seq(0,2*pi,length.out=length(familias)+1)[-1]))
    p <- ggplot2::ggplot(pos,ggplot2::aes(xx,yy)) +
      ggplot2::geom_point(size=2.5,colour="#B1BAC2") +
      ggplot2::annotate("text",x=0,y=0.1,label="Sin aristas con q < 0,10",size=5,fontface="bold") +
      ggplot2::annotate("text",x=0,y=-0.13,label=paste0(length(familias),
        " familias evaluadas\nq m\\u00ednima = ",formatC(min(a$q_omnibus),digits=3,format="f")),size=4) +
      ggplot2::coord_equal(xlim=c(-1.3,1.3),ylim=c(-1.2,1.2)) +
      ggplot2::theme_void() +
      ggplot2::labs(title="Hongos: resultado de la inferencia de red",
        subtitle="42 submuestras en nueve parcelas; TestNet con estructura de agrupaci\\u00f3n",
        caption="Cada punto representa una familia evaluada. La ausencia de aristas no demuestra ausencia de asociaciones.") +
      ggplot2::theme(plot.margin=ggplot2::margin(15,15,15,15),
        plot.title=ggplot2::element_text(size=14,face="bold"),
        plot.caption=ggplot2::element_text(size=8,hjust=0))
    guardar_figura(p,"Figura_O2_red_ITS2",25,20,objetivo="Objetivo_2")
  }
  guardar_tabla(nod,paste0(pr,"_nodos"),"Objetivo_2")
  resumen[[marcador]] <- data.table::data.table(Marcador=marcador,
    Submuestras=nrow(e$cuentas),Parcelas=9,Familias_evaluadas=ncol(e$cuentas),
    Pruebas=nrow(a),Nodos_conectados=sum(nod$Grado>0),Aristas_q10=nrow(sig),
    Signo_r_positivo=sum(sig$r_descriptivo>0),Signo_r_negativo=sum(sig$r_descriptivo<0),
    q_min=min(a$q_omnibus),
    Aristas_persistentes_7de9=if("Fraccion_LOO_q10" %in% names(sig))
      sum(sig$Fraccion_LOO_q10>=7/9) else if(!nrow(sig)) 0L else NA_integer_)

  if (nrow(sig)) {
    # Mapa de calor de familias conectadas por parcela, seguido de suelos.
    usadas <- nod[Grado>0,Taxon]
    mp <- e$prop_parcela[,usadas,drop=FALSE]
    z <- scale(log10(mp+1e-6))
    orden <- colnames(z)[hclust(dist(t(z)))$order]
    dt <- data.table::as.data.table(as.table(z))
    names(dt) <- c("ParcelaUID","Taxon","Z")
    dt <- merge(dt,meta_p,by="ParcelaUID")
    dt[,Taxon:=factor(Taxon,levels=rev(orden))]
    dt[,ParcelaUID:=factor(ParcelaUID,levels=sort(unique(as.character(ParcelaUID))))]
    pal <- ggplot2::scale_fill_gradient2(low="#397FA6",mid="white",high="#C66A42",
      limits=c(-2.5,2.5),oob=scales::squish,name="Z")
    ph <- ggplot2::ggplot(dt,ggplot2::aes(ParcelaUID,Taxon,fill=Z)) +
      ggplot2::geom_tile(colour="white",linewidth=0.2) +
      ggplot2::facet_grid(~Cobertura,scales="free_x",space="free_x") + pal +
      ggplot2::labs(x=NULL,y=NULL,title="Distribuci\\u00f3n de las familias conectadas",
        subtitle="Abundancia relativa media por parcela; log10 y estandarizaci\\u00f3n por familia") +
      tema_tesis(9) + ggplot2::theme(panel.grid=ggplot2::element_blank())
    vars <- c("pH (1:1)","Al (cmol(+)/kg)","CO (%)","CIC (cmol(+)/kg)",
              "P disponible (mg/kg)","BT (cmol(+)/kg)")
    ss <- as.data.frame(su)[match(rownames(mp),su$ParcelaUID),vars,drop=FALSE]
    ss[["P disponible (mg/kg)"]] <- log10(ss[["P disponible (mg/kg)"]])
    colnames(ss) <- c("pH","Acidez","CO","CIC","log10(P)","BT")
    zs <- scale(as.matrix(ss))
    rownames(zs) <- rownames(mp)
    ds <- data.table::as.data.table(as.table(zs))
    names(ds) <- c("ParcelaUID","Variable","Z")
    ds <- merge(ds,meta_p,by="ParcelaUID")
    ds[,ParcelaUID:=factor(ParcelaUID,levels=levels(dt$ParcelaUID))]
    ps <- ggplot2::ggplot(ds,ggplot2::aes(ParcelaUID,Variable,fill=Z)) +
      ggplot2::geom_tile(colour="white",linewidth=0.2) +
      ggplot2::facet_grid(~Cobertura,scales="free_x",space="free_x") + pal +
      ggplot2::labs(x="Parcela",y=NULL,
        caption="Acidez: acidez intercambiable (H\\u207a + Al\\u00b3\\u207a). Suelos estandarizados por variable. Comparaci\\u00f3n descriptiva; no es una prueba independiente de asociaci\\u00f3n.") +
      tema_tesis(9) + ggplot2::theme(panel.grid=ggplot2::element_blank(),
        strip.text=ggplot2::element_blank(),strip.background=ggplot2::element_blank())
    conjunto <- patchwork::wrap_plots(ph,ps,ncol=1,heights=c(length(usadas)+4,10),guides="collect")
    guardar_figura(conjunto,paste0("Figura_O2_red_",marcador,"_parcelas_suelo"),
      25,max(24,0.48*length(usadas)+10),objetivo="Objetivo_2")
    guardar_tabla(data.table::data.table(ParcelaUID=rownames(mp),mp,check.names=FALSE),
      paste0(pr,"_abundancia_parcela"),"Objetivo_2")
    rho <- stats::cor(mp,as.matrix(ss),method="spearman")
    dr <- data.table::as.data.table(as.table(rho))
    names(dr) <- c("Familia","Variable_suelo","rho_descriptivo")
    dr[,Nota:="Nueve parcelas; sin p; familias seleccionadas en los mismos datos"]
    guardar_tabla(dr,paste0(pr,"_suelo_descriptivo"),"Objetivo_2")
  }
}
guardar_tabla(data.table::rbindlist(resumen),"O2_red_separadas_resumen","Objetivo_2")
print(data.table::rbindlist(resumen))
