source("Analisis/00_comun/setup.R")
requerir_paquetes(c("data.table", "SpiecEasi", "igraph", "ggraph", "ggplot2"))
salida <- crear_salida("Objetivo_2")
pr <- "O2_red_hongos_genero_SparCC"
e <- readRDS(file.path(salida$objetos,"O2_red_hongos_genero_TestNet_entrada.rds"))$entradas$ITS2
tn <- readRDS(file.path(salida$objetos,"O2_red_hongos_genero_TestNet_ITS2_resultados.rds"))$resultado$asociaciones
if (any(tn$q_omnibus < 0.1)) stop("El fallback estaba previsto solo si TestNet no seleccionaba aristas.")
# Umbral descriptivo fijado antes de calcular SparCC. No equivale a significacion.
umbral <- 0.6
B <- 499L
archivo <- file.path(salida$objetos,paste0(pr,"_resultados.rds"))
if (!file.exists(archivo)) {
  cuentas <- e$cuentas
  grupo <- e$grupo
  metap <- unique(e$meta[,.(ParcelaUID,Cobertura)])
  bloques <- split(as.character(metap$ParcelaUID),as.character(metap$Cobertura))
  calcular <- function(x,semilla) {
    set.seed(semilla)
    z <- SpiecEasi::sparcc(x,iter=20,inner_iter=10,th=0.1)$Cor
    if (any(!is.finite(z))) stop("Correlacion SparCC no finita.")
    z
  }
  message("SparCC: estimacion original")
  original <- calcular(cuentas,73001L)
  parcelas <- unique(grupo)
  cl <- parallel::makePSOCKcluster(4L)
  parallel::clusterExport(cl,c("cuentas","grupo","bloques","calcular","parcelas"),envir=environment())
  message("SparCC: nueve exclusiones de parcela")
  loo <- parallel::parLapply(cl,seq_along(parcelas),function(i)
    calcular(cuentas[grupo!=parcelas[i],,drop=FALSE],74000L+i))
  names(loo) <- parcelas
  message("SparCC: 499 bootstrap de parcelas, estratificado por cobertura")
  boot <- parallel::parLapply(cl,seq_len(B),function(i) {
    set.seed(75000L+i)
    seleccion <- unlist(lapply(bloques,function(p) sample(p,length(p),replace=TRUE)),use.names=FALSE)
    idx <- unlist(lapply(seleccion,function(p) which(grupo==p)),use.names=FALSE)
    calcular(cuentas[idx,,drop=FALSE],76000L+i)
  })
  parallel::stopCluster(cl)
  saveRDS(list(original=original,loo=loo,bootstrap=boot,entrada=e,
    parametros=list(paquete=as.character(packageVersion("SpiecEasi")),iter=20,
      inner_iter=10,th=0.1,umbral_grafico=umbral,B=B,
      bootstrap="Parcelas completas con reemplazo dentro de cobertura; taxones fijos",
      semilla_original=73001L,semillas_LOO=74000L+seq_along(parcelas),
      semillas_muestreo=75000L+seq_len(B),semillas_SparCC=76000L+seq_len(B))),archivo)
}
x <- readRDS(archivo)
x$parametros$umbral_grafico <- umbral
x$parametros$p_nominal_grafico <- 0.05
x$parametros$correccion_multiple_grafico <- "Ninguna; exploratorio"
saveRDS(x,archivo)
ij <- which(lower.tri(x$original),arr.ind=TRUE)
extraer <- function(z) z[ij]
fperm <- file.path(salida$objetos,paste0(pr,"_permutaciones.rds"))
if (!file.exists(fperm)) {
  source("Analisis/Objetivo_2/R/red_separadas_funciones.R")
  cuentas <- e$cuentas
  grupo <- e$grupo
  verificar_permutaciones_separadas(grupo)
  cl <- parallel::makePSOCKcluster(4L)
  parallel::clusterExport(cl,c("cuentas","grupo","generar_perms_grupos","ij"),envir=environment())
  message("SparCC: 999 permutaciones por bloques de igual tamano; columnas independientes")
  nulos <- parallel::parLapply(cl,seq_len(999L),function(i) {
    set.seed(81000L+i)
    z <- cuentas
    for (j in seq_len(ncol(z))) z[,j] <- cuentas[generar_perms_grupos(grupo,1L)[1,],j]
    SpiecEasi::sparcc(z,iter=20,inner_iter=10,th=0.1)$Cor[ij]
  })
  parallel::stopCluster(cl)
  saveRDS(list(correlaciones=do.call(cbind,nulos),B=999L,
    metodo="Permutacion independiente por taxon: parcelas completas de igual tamano y orden interno aleatorio",
    semillas=81000L+seq_len(999L)),fperm)
}
np <- readRDS(fperm)
stopifnot(all(is.finite(np$correlaciones)))
bm <- vapply(x$bootstrap,extraer,numeric(nrow(ij)))
lm <- vapply(x$loo,extraer,numeric(nrow(ij)))
r <- extraer(x$original)
ci <- t(apply(bm,1,quantile,probs=c(0.025,0.975)))
a <- data.table::data.table(Taxon_1=colnames(e$cuentas)[ij[,1]],
  Taxon_2=colnames(e$cuentas)[ij[,2]],r_SparCC=r,
  IC_boot_025=ci[,1],IC_boot_975=ci[,2],
  Fraccion_boot_mismo_signo=rowMeans(sign(bm)==sign(r)),
  Fraccion_boot_abs_r_06=rowMeans(abs(bm)>=umbral),
  Parcelas_LOO_mismo_signo=rowSums(sign(lm)==sign(r)),
  Parcelas_LOO_abs_r_06=rowSums(abs(lm)>=umbral),
  r_LOO_min=apply(lm,1,min),r_LOO_max=apply(lm,1,max))
a[,IC_boot_excluye_cero:=IC_boot_025>0 | IC_boot_975<0]
a[,p_nominal:=(1+rowSums(abs(np$correlaciones)>=abs(r_SparCC)))/(np$B+1)]
a[,Seleccion_descriptiva:=abs(r_SparCC)>=umbral & p_nominal<0.05]
ar <- a[Seleccion_descriptiva==TRUE]
metap <- unique(e$meta[,.(ParcelaUID,Cobertura)])
metap <- metap[match(rownames(e$prop_parcela),ParcelaUID)]
medias <- rowsum(e$prop_parcela,as.character(metap$Cobertura),reorder=TRUE)/3
nod <- data.table::data.table(name=colnames(e$cuentas),
  Mayor_media=rownames(medias)[max.col(t(medias),ties.method="first")],
  Abundancia_media=colMeans(e$prop_parcela))
g <- igraph::graph_from_data_frame(ar[,.(from=Taxon_1,to=Taxon_2,r=r_SparCC,
  LOO=Parcelas_LOO_mismo_signo)],directed=FALSE,vertices=nod)
nod[,Grado:=as.integer(igraph::degree(g)[name])]
guardar_tabla(a,paste0(pr,"_asociaciones"),"Objetivo_2")
guardar_tabla(ar,paste0(pr,"_aristas_descriptivas"),"Objetivo_2")
guardar_tabla(nod,paste0(pr,"_nodos"),"Objetivo_2")
res <- data.table::data.table(Submuestras=nrow(e$cuentas),Parcelas=9,Generos=ncol(e$cuentas),
  Aristas_TestNet_q10=sum(tn$q_omnibus<0.1),q_min_TestNet=min(tn$q_omnibus),
  Aristas_SparCC_abs_r_06=nrow(ar),Nodos_conectados=sum(nod$Grado>0),
  Positivas=sum(ar$r_SparCC>0),Negativas=sum(ar$r_SparCC<0),
  Aristas_signo_LOO_9=sum(ar$Parcelas_LOO_mismo_signo==9),
  Aristas_umbral_LOO_7=sum(ar$Parcelas_LOO_abs_r_06>=7),
  Aristas_IC_boot_excluye_cero=sum(ar$IC_boot_excluye_cero))
guardar_tabla(res,paste0(pr,"_resumen"),"Objetivo_2")
print(res)
tn_nom <- tn[abs(r_descriptivo)>=0.6 & p_omnibus<0.05]
guardar_tabla(tn_nom,"O2_red_hongos_genero_TestNet_ITS2_aristas_nominales","Objetivo_2")
guardar_tabla(data.table::data.table(Metodo=c("TestNet","SparCC"),
  Correlacion=c("Pearson CLR modificado: descriptiva","SparCC"),
  p=c("Omnibus TestNet","Empirico bilateral por permutacion"),
  Umbral_r=0.6,Umbral_p=0.05,Ajuste="Ninguno",Aristas=c(nrow(tn_nom),nrow(ar))),
  "O2_red_hongos_genero_comparacion_nominal","Objetivo_2")
dir.create(file.path(salida$base,"anexos"),showWarnings=FALSE)
writeLines(c("# Hongos: redes exploratorias a nivel de genero", "",
  "## Datos y estimacion", "",
  "Se utilizaron los conteos ITS2 depurados de 42 submuestras agrupadas en nueve parcelas (tres por cobertura), agregados a genero. Se retuvieron 50 generos con abundancia relativa media por parcela >=0,1%, presencia en al menos nueve submuestras y cuatro parcelas. Las abundancias para filtrar se calcularon respecto de todas las lecturas originales. No se rarefacciono ni se alteraron Datos/.", "",
  "TestNet no selecciono aristas con q<0,10 (1225 pares; q minima=0,1020833). A peticion del usuario se cambio despues el criterio de visualizacion a |r|>=0,60 y p nominal<0,05. Se conserva el resultado anterior para documentar la exploracion.", "",
  paste0("Con el criterio nominal, TestNet produjo ",nrow(tn_nom)," conexiones. Su r es Pearson sobre CLR modificado, y su p es omnibus; no es la misma estimacion que SparCC."), "",
  "SparCC se ejecuto con SpiecEasi 2.1.1, iter=20, inner_iter=10 y th=0,1. th es un parametro interno del algoritmo, distinto del umbral grafico de 0,60. Se usaron los mismos 50 generos y conteos, sin centrar por parcela.", "",
  "## Permutaciones y estabilidad", "",
  "Se calcularon 999 matrices nulas permutando independientemente cada columna de taxon: las parcelas completas se intercambiaron solo con parcelas de igual numero de submuestras y se aleatorizo el orden interno. No se restringio por cobertura: se estudia covariacion total del paisaje, que puede deberse a respuestas compartidas a cobertura. El p nominal bilateral se obtuvo como (1 + numero de |r nulo| >= |r observado|)/1000. Este remuestreo es una adaptacion propia por bloques; no corresponde a pval.sparccboot() ni se ha validado su calibracion por simulacion en este diseno. Requiere intercambiabilidad entre bloques del mismo tamano y dentro de parcela.", "",
  "Se realizaron 499 bootstrap estratificados por cobertura, remuestreando tres parcelas con reemplazo dentro de cada cobertura y conservando juntas sus submuestras. Se calcularon intervalos percentiles 95% y persistencia de signo y magnitud. Ademas se repitio SparCC excluyendo cada parcela (nueve ajustes). Los 50 generos se mantuvieron fijos: estos diagnosticos no incorporan incertidumbre de seleccion taxonomica. Con nueve parcelas los intervalos son orientativos, no una validacion definitiva.", "",
  "## Resultado y figura", "",
  paste0("SparCC: ",nrow(ar)," conexiones candidatas entre ",sum(nod$Grado>0)," generos: ",sum(ar$r_SparCC>0)," positivas y ",sum(ar$r_SparCC<0)," negativas. Todas cumplen |r|>=0,60 y p nominal<0,05, sin correccion multiple."),
  paste0(sum(ar$Parcelas_LOO_mismo_signo==9)," mantienen signo en las nueve exclusiones; ",sum(ar$Parcelas_LOO_abs_r_06>=7)," mantienen |r|>=0,60 en al menos siete exclusiones; ",sum(ar$IC_boot_excluye_cero)," tienen intervalo bootstrap que excluye cero. Estos diagnosticos no son filtros adicionales de la figura."), "",
  "Los nodos se colorean por cobertura con mayor abundancia media observada y se escalan por grado. Azul indica correlacion positiva y naranja negativa. Los generos sin conexiones seleccionadas no se muestran, pero permanecen en la tabla de nodos. No se interpreta color como especificidad ni signo como facilitacion/competencia.", "",
  "Esta es una red exploratoria sin control de falsos descubrimientos. Cambiar el filtro no elimina las limitaciones del diseno ni convierte asociaciones candidatas en interacciones demostradas. No comparar directamente su densidad con la red bacteriana obtenida mediante otro filtro/metodo. Las tablas conservan los 1225 pares, los p nominales y todos los diagnosticos.", "",
  "## Reproduccion", "",
  "Desde la raiz del proyecto: Rscript Analisis/Objetivo_2/R/03i_hongos_genero_TestNet.R ITS2; despues Rscript Analisis/Objetivo_2/R/03j_hongos_genero_SparCC.R. El segundo reutiliza estimaciones y remuestreos guardados para actualizar tablas y figuras sin recalcularlos.", "",
  "Instalacion en R: install.packages('pulsar', repos=c('https://zdk123.r-universe.dev','https://cloud.r-project.org')); install.packages('SpiecEasi', repos=c('https://bioc.r-universe.dev','https://cloud.r-project.org')).",
  "Referencia de implementacion: https://github.com/zdk123/SpiecEasi/blob/master/R/spaRcc.R"),
  file.path(salida$base,"anexos","O2_red_hongos_genero_metodo_y_resultados.md"))
if (nrow(ar)) {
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
    ggraph::scale_edge_colour_manual(values=c(Positiva="#397FA6",Negativa="#C66A42"),name="Correlaci\\u00f3n SparCC")+
    ggplot2::scale_fill_manual(values=PALETA_COBERTURA,name="Mayor abundancia\nmedia observada")+
    ggplot2::scale_size_continuous(range=c(4,10),breaks=seq_len(max(igraph::degree(g))),name="Conexiones")+
    ggplot2::guides(size=ggplot2::guide_legend(override.aes=list(fill="#647786")),
      fill=ggplot2::guide_legend(override.aes=list(size=4)))+
    ggplot2::labs(title="Hongos: red exploratoria entre g\\u00e9neros",
      subtitle=paste0(igraph::vcount(g)," g\\u00e9neros conectados \\u00b7 ",nrow(ar),
        " aristas con |r SparCC| \\u2265 0,60 y p nominal < 0,05"),
      caption="42 submuestras / 9 parcelas. 999 permutaciones por bloques; sin correcci\\u00f3n por comparaciones m\\u00faltiples.\nEl color describe abundancia; las conexiones son candidatas y no demuestran interacciones ecol\\u00f3gicas.")+
    ggplot2::theme_void(base_family=FUENTE_TESIS)+
    ggplot2::theme(legend.position="bottom",plot.margin=ggplot2::margin(20,30,20,30),
      plot.title=ggplot2::element_text(size=17,face="bold"),
      plot.subtitle=ggplot2::element_text(size=11),plot.caption=ggplot2::element_text(size=9,hjust=0))+
    ggplot2::coord_cartesian(clip="off")
  guardar_figura(p,"Figura_O2_red_ITS2_genero_SparCC",32,25,objetivo="Objetivo_2")
  saveRDS(list(grafo=g,coordenadas=lay),file.path(salida$objetos,paste0(pr,"_grafo.rds")))
}
capture.output(sessionInfo(),file=file.path(salida$objetos,paste0(pr,"_sessionInfo.txt")))
