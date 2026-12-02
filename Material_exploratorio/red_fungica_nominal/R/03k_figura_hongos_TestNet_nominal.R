# Refiltrado y figura: no vuelve a estimar TestNet.
source("Analisis/00_comun/setup.R")
requerir_paquetes(c("data.table","igraph","ggraph","ggplot2"))
salida <- crear_salida("Objetivo_2")
pr <- "O2_red_hongos_genero_TestNet_ITS2"
x <- readRDS(file.path(salida$objetos,paste0(pr,"_resultados.rds")))
e <- x$entrada
a <- data.table::copy(x$resultado$asociaciones)
ar <- a[abs(r_descriptivo)>=0.6 & p_omnibus<0.05]
stopifnot(nrow(a)==choose(ncol(e$cuentas),2))
metap <- unique(e$meta[,.(ParcelaUID,Cobertura)])
metap <- metap[match(rownames(e$prop_parcela),ParcelaUID)]
medias <- rowsum(e$prop_parcela,as.character(metap$Cobertura),reorder=TRUE)/3
nod <- data.table::data.table(name=colnames(e$cuentas),
  Mayor_media=rownames(medias)[max.col(t(medias),ties.method="first")])
g <- igraph::graph_from_data_frame(ar[,.(from=Taxon_1,to=Taxon_2,
  r=r_descriptivo,p=p_omnibus)],directed=FALSE,vertices=nod)
nod[,Grado:=as.integer(igraph::degree(g)[name])]
guardar_tabla(ar,paste0(pr,"_aristas_nominales"),"Objetivo_2")
guardar_tabla(nod,paste0(pr,"_nodos_nominales"),"Objetivo_2")
res <- data.table::data.table(Generos_evaluados=nrow(nod),Pares=nrow(a),
  Generos_conectados=sum(nod$Grado>0),Aristas=nrow(ar),
  Positivas=sum(ar$r_descriptivo>0),Negativas=sum(ar$r_descriptivo<0),
  Filtro="|r CLR modificado| >= 0.60 y p omnibus < 0.05, sin correccion")
guardar_tabla(res,paste0(pr,"_resumen_nominal"),"Objetivo_2")
print(res)
if (!nrow(ar)) stop("Ninguna arista cumple el filtro nominal.")
g <- igraph::induced_subgraph(g,igraph::V(g)[igraph::degree(g)>0])
igraph::V(g)$Grado <- igraph::degree(g)
igraph::E(g)$Signo <- ifelse(igraph::E(g)$r>0,"Positiva","Negativa")
set.seed(42)
lay <- igraph::layout_with_fr(g,weights=abs(igraph::E(g)$r),niter=3000)
p <- ggraph::ggraph(g,layout="manual",x=lay[,1],y=lay[,2])+
  ggraph::geom_edge_link(ggplot2::aes(edge_colour=Signo),edge_width=0.7,alpha=0.5)+
  ggraph::geom_node_point(ggplot2::aes(size=Grado,fill=Mayor_media),shape=21,colour="white")+
  ggraph::geom_node_text(ggplot2::aes(label=name),repel=TRUE,size=3.3,fontface="italic",
    max.overlaps=Inf,box.padding=0.5,point.padding=0.3)+
  ggraph::scale_edge_colour_manual(values=c(Positiva="#397FA6",Negativa="#C66A42"),name="Correlaci\\u00f3n descriptiva")+
  ggplot2::scale_fill_manual(values=PALETA_COBERTURA,name="Mayor abundancia\nmedia observada")+
  ggplot2::scale_size_continuous(range=c(4,10),breaks=seq_len(max(igraph::degree(g))),name="Conexiones")+
  ggplot2::guides(size=ggplot2::guide_legend(override.aes=list(fill="#647786")),
    fill=ggplot2::guide_legend(override.aes=list(size=4)))+
  ggplot2::labs(title="Hongos: red exploratoria con TestNet",
    subtitle=paste0(igraph::vcount(g)," g\\u00e9neros conectados \\u00b7 ",nrow(ar),
      " aristas con |r| \\u2265 0,60 y p \\u00f3mnibus nominal < 0,05"),
    caption="42 submuestras / 9 parcelas. r: Pearson sobre CLR modificado; p: TestNet con permutaciones por parcela.\nSin correcci\\u00f3n m\\u00faltiple. Las conexiones son candidatas; el color del nodo no demuestra especificidad.")+
  ggplot2::theme_void(base_family=FUENTE_TESIS)+
  ggplot2::theme(legend.position="bottom",plot.margin=ggplot2::margin(20,30,20,30),
    plot.title=ggplot2::element_text(size=17,face="bold"),
    plot.subtitle=ggplot2::element_text(size=11),plot.caption=ggplot2::element_text(size=9,hjust=0))+
  ggplot2::coord_cartesian(clip="off")
guardar_figura(p,"Figura_O2_red_ITS2_genero_TestNet_nominal",32,25,objetivo="Objetivo_2")
saveRDS(list(grafo=g,coordenadas=lay,filtro=list(r=0.6,p_omnibus=0.05,ajuste="ninguno")),
  file.path(salida$objetos,paste0(pr,"_grafo_nominal.rds")))
writeLines(c("# Figura exploratoria de TestNet: hongos, genero", "",
  "Reutiliza las 1225 asociaciones guardadas de TestNet para 50 generos. El filtro solicitado es |r descriptivo|>=0,60 y p omnibus nominal<0,05. No se repitio la inferencia ni se modificaron los datos.",
  paste0("Resultado: ",nrow(ar)," aristas, ",sum(nod$Grado>0)," generos conectados; ",sum(ar$r_descriptivo>0)," positivas y ",sum(ar$r_descriptivo<0)," negativas."),
  "El coeficiente es Pearson sobre CLR modificado usado como descripcion de signo/magnitud. El p omnibus de TestNet combina evidencia lineal y no lineal, por lo que no es el p de ese coeficiente Pearson. No denominar r de TestNet ni r de SparCC a este coeficiente.",
  "Se conserva la inferencia original (cero aristas con q<0,10). El filtro nominal fue solicitado despues de examinar ese resultado y se presenta como exploratorio. No controla falsos descubrimientos. La estabilidad obtenida para SparCC no se transfiere a estas doce aristas de TestNet.",
  "Reproducir desde la raiz: Rscript Analisis/Objetivo_2/R/03k_figura_hongos_TestNet_nominal.R"),
  file.path(salida$base,"anexos","O2_red_hongos_genero_TestNet_nominal.md"))
