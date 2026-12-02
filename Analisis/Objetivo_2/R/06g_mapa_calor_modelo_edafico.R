# Revision edafica y figuras principales del bloque funcional.
# Seleccion de predictores basada en ecologia y matriz de suelo, no en respuesta/p.
source("Analisis/00_comun/setup.R")
requerir_paquetes(c("data.table","vegan","ggplot2","ggrepel","patchwork"))
library(data.table); library(ggplot2)
s <- crear_salida("Objetivo_2")
x <- readRDS(file.path(s$objetos,"O2_funcional_insumos_validados.rds"))
prev <- readRDS(file.path(s$objetos,"O2_funcional_analisis_resultados.rds"))
su <- fread(file.path(RUTAS$datos,"00_metadata/fisicoquimicos_parcela.tsv"))
cov <- c(bosque="Bosque",cacao="Cacao",caucho="Caucho")[tolower(trimws(su$Origen))]
env <- data.frame(ParcelaUID=su[["Parcela UID"]],Cobertura=factor(cov,levels=names(PALETA_COBERTURA)),
 pH=su[["pH (1:1)"]],CO=su[["CO (%)"]],logP=log10(su[["P disponible (mg/kg)"]]),BT=su[["BT (cmol(+)/kg)"]],Arcilla=su[["Arcilla (%)"]])
env <- env[order(env$ParcelaUID),]; rownames(env)<-env$ParcelaUID
stopifnot(nrow(env)==9,all(table(env$Cobertura)==3),!anyNA(env))
tabla <- function(d,n) guardar_tabla(d,paste0("O2_funcional_",n),"Objetivo_2")
v <- c("pH","CO","logP","BT","Arcilla")
tabla(data.table(Variable=v,cor(env[,v])),"edafico_correlaciones")
decision <- data.table(Variable=v,Decision=c(rep("Incluir en modelo ampliado",3),rep("Excluir del modelo ampliado",2)),
 Motivo=c("Acidez del suelo","Reserva de carbono organico; no equivale a carbono biodisponible","Disponibilidad de fosforo; log10 para representar variaciones proporcionales",
 "Redundancia con pH (r=0.830); conservar modelo previo pH+BT como referencia",
 "Valores identicos dentro de cada cobertura; no separa textura de cobertura en esta tabla"))
decision[,R2_con_cobertura:=vapply(Variable,function(nm) summary(lm(env[[nm]]~env$Cobertura))$r.squared,numeric(1))]
tabla(decision,"edafico_decision_predictores")
tabla(as.data.table(env),"edafico_datos_modelo")
datos <- list(`16S`=x$perfiles_parcela$MetaCyc_,ITS2=x$perfiles_parcela$FT_lifestyle_ANOTADAS)
firma <- list(datos=datos,ambiente=env,formula="Hellinger ~ pH + CO + logP",permutaciones=9999L,semilla=91301L)
archivo <- file.path(s$objetos,"O2_funcional_modelo_edafico.rds")
cache <- if(file.exists(archivo)) readRDS(archivo) else NULL
if (!is.null(cache) && identical(cache$firma,firma)) {
  res <- cache$resultados
  message("Modelos edaficos recuperados: no se repiten permutaciones.")
} else {
  res <- list()
  for (mar in names(datos)) {
    p <- datos[[mar]]; e <- env[rownames(p),]; y <- vegan::decostand(p,"hellinger")
    fit <- vegan::rda(y~pH+CO+logP,data=e)
    stopifnot(fit$CCA$rank==3,fit$CCA$qrank==3,fit$CA$rank>0)
    vv <- vegan::vif.cca(fit); stopifnot(all(vv<5))
    set.seed(91301); ag<-anova(fit,permutations=9999)
    set.seed(91302); am<-anova(fit,by="margin",permutations=9999)
    rr<-vegan::RsquareAdj(fit)
    loo<-rbindlist(lapply(seq_len(9),function(i) {
      m<-vegan::rda(y[-i,,drop=FALSE]~pH+CO+logP,data=e[-i,]); r<-vegan::RsquareAdj(m)
      data.table(Marcador=mar,Parcela_excluida=e$ParcelaUID[i],R2=r$r.squared,R2_ajustado=r$adj.r.squared)
    }))
    res[[mar]]<-list(modelo=fit,ambiente=e,matriz=p,global=ag,marginal=am,VIF=vv,loo=loo,
      resumen=data.table(Marcador=mar,Prueba="RDA pH + CO + log10(P)",F=ag$F[1],p_nominal=ag$`Pr(>F)`[1],
       R2=rr$r.squared,R2_ajustado=rr$adj.r.squared,Permutaciones=9999L,Parcelas=9L,Categorias=ncol(p),gl_modelo=3L,gl_residuales=5L))
  }
  saveRDS(list(firma=firma,resultados=res),archivo)
}
tabla(rbindlist(lapply(res,`[[`,"resumen")),"edafico_resumen")
tabla(rbindlist(lapply(names(res),function(m) data.table(Marcador=m,Variable=names(res[[m]]$VIF),VIF=as.numeric(res[[m]]$VIF)))),"edafico_VIF")
tabla(rbindlist(lapply(names(res),function(m) {
 a<-res[[m]]$marginal; data.table(Marcador=m,Termino=rownames(a),Df=a$Df,F=a$F,p_nominal=a$`Pr(>F)`)
})),"edafico_marginales")
tabla(rbindlist(lapply(res,`[[`,"loo")),"edafico_LOO")

labs_mar<-c(`16S`="Bacterias: rutas MetaCyc",ITS2="Hongos: estilos de vida anotados")
graficar_rda <- function(z,titulo) {
  fit<-z$modelo; e<-z$ambiente
  a<-as.data.frame(vegan::scores(fit,display="sites",choices=1:2,scaling=2));names(a)<-c("X","Y")
  a<-cbind(a,e)
  f<-as.data.frame(vegan::scores(fit,display="bp",choices=1:2,scaling=2));names(f)<-c("X","Y")
  f$Variable<-c(pH="pH",BT="Bases totales",CO="Carbono org\\u00e1nico",logP="P disponible (log10)")[rownames(f)]
  mul<-.65*min(max(abs(a$X))/max(abs(f$X)),max(abs(a$Y))/max(abs(f$Y)))
  f[,1:2]<-f[,1:2]*mul
  texto<-rbind(data.frame(X=a$X,Y=a$Y,Texto=a$ParcelaUID,Color=unname(PALETA_COBERTURA[as.character(a$Cobertura)])),
   data.frame(X=f$X,Y=f$Y,Texto=f$Variable,Color="#303943"))
  eig<-100*fit$CCA$eig/fit$tot.chi
  r<-z$resumen
  ggplot(a,aes(X,Y,colour=Cobertura))+geom_hline(yintercept=0,colour="grey85")+geom_vline(xintercept=0,colour="grey85")+
   geom_point(size=3)+geom_segment(data=f,aes(x=0,y=0,xend=X,yend=Y),inherit.aes=FALSE,colour="#303943",arrow=grid::arrow(length=grid::unit(.17,"cm")))+
   ggrepel::geom_text_repel(data=texto,aes(X,Y,label=Texto),inherit.aes=FALSE,colour=texto$Color,size=3,seed=42,max.overlaps=Inf,box.padding=.55)+
   scale_colour_manual(values=PALETA_COBERTURA,drop=FALSE)+coord_equal(clip="off")+tema_tesis(11)+
   labs(title=titulo,subtitle=sprintf("R\\u00b2 ajustado = %.3f; p global = %.4f",r$R2_ajustado,r$p_nominal),
    x=sprintf("RDA1 (%.1f%% de variaci\\u00f3n total)",eig[1]),y=sprintf("RDA2 (%.1f%% de variaci\\u00f3n total)",eig[2]))+
   theme(plot.margin=margin(16,22,12,18),plot.title=element_text(face="bold",size=12))
}
fr<-(graficar_rda(res$`16S`,"a  Bacterias: rutas MetaCyc")|graficar_rda(res$ITS2,"b  Hongos: estilos de vida anotados"))+
 patchwork::plot_layout(guides="collect")+patchwork::plot_annotation(title="Asociaci\\u00f3n de los perfiles funcionales con el suelo",
 caption="Modelo: pH + carbono org\\u00e1nico + log10(P disponible); nueve parcelas. Ejes: porcentaje de variaci\\u00f3n TOTAL.\nSe representa el plano de los dos primeros ejes de tres restringidos. Asociaciones exploratorias; P covar\\u00eda fuertemente con cobertura.")
fr<-fr & theme(legend.position="bottom",plot.caption=element_text(hjust=0,size=9))
guardar_figura(fr,"Figura_O2_funcional_RDA_pH_CO_P",34,18,objetivo="Objetivo_2")
# Mantener la especificacion inicial como principal; revision ampliada explicita en anexo.
inicial<-lapply(prev,function(z) {z$resumen<-z$resumen[z$resumen$Prueba=="RDA pH + BT",];z})
fp<-(graficar_rda(inicial$`16S`,"a  Bacterias: rutas MetaCyc")|graficar_rda(inicial$ITS2,"b  Hongos: estilos de vida anotados"))+
 patchwork::plot_layout(guides="collect")+patchwork::plot_annotation(title="Perfiles funcionales, acidez y bases del suelo",
 caption="Especificaci\\u00f3n inicial: pH + bases totales; nueve parcelas. Ejes: porcentaje de variaci\\u00f3n TOTAL.\nAsociaci\\u00f3n exploratoria; no identifica efectos independientes de cobertura. Revisi\\u00f3n con CO y P documentada en anexo.")
fp<-fp & theme(legend.position="bottom",plot.caption=element_text(hjust=0,size=9))
guardar_figura(fp,"Figura_O2_funcional_RDA_suelo",34,18,objetivo="Objetivo_2")

# Ordenacion no restringida: figuras existentes, sin recalcular pruebas.
pcas<-lapply(names(prev),function(m) {
 a<-prev[[m]]$pca_fig+labs(title=labs_mar[m])+theme(plot.title=element_text(face="bold",size=12),plot.margin=margin(12,18,12,18))
 a+coord_equal(clip="off")
});names(pcas)<-names(prev)
fo<-(pcas$`16S`|pcas$ITS2)+patchwork::plot_layout(guides="collect")+
 patchwork::plot_annotation(title="Variaci\\u00f3n de los perfiles funcionales entre parcelas",
 caption="PCA de Hellinger; nueve parcelas. Pruebas globales y de dispersi\\u00f3n previamente calculadas.\nEn hongos, la heterogeneidad de dispersi\\u00f3n impide atribuir autom\\u00e1ticamente el resultado a diferencias entre centroides.")
fo<-fo & theme(legend.position="bottom",plot.caption=element_text(hjust=0,size=9))
guardar_figura(fo,"Figura_O2_funcional_ordenacion",34,18,objetivo="Objetivo_2")

# Mapa de calor principal. Z por fila de proporciones; no se utiliza para ajustar modelos.
de<-fread(file.path(s$base,"funcionales/bacterias_picrust2/picrust2_out/pathways_out/path_abun_unstrat_descrip.tsv.gz"))[,1:2,with=FALSE]
de[,Media:=colMeans(datos$`16S`)[match(pathway,colnames(datos$`16S`))]]
de<-de[!grepl("engineered|superpathway|plastidic",description,ignore.case=TRUE)][order(-Media)]
de[,Familia_nombre:=trimws(gsub(" \\([^)]*\\)","",gsub(" \\b[IVX]+\\b","",description)))]
de<-de[!duplicated(Familia_nombre)][1:12]
trad<-c("PWY-3781"="Respiraci\\u00f3n aerobia I","PWY-5101"="Bios\\u00edntesis de L-isoleucina II","VALSYN-PWY"="Bios\\u00edntesis de L-valina",
 "PWY-5973"="Bios\\u00edntesis de cis-vaccenato","PWY-7663"="Bios\\u00edntesis de gondoato (anaerobia)","FASYN-ELONG-PWY"="Elongaci\\u00f3n de \\u00e1cidos grasos saturados",
 "NONOXIPENT-PWY"="Pentosas fosfato (rama no oxidativa)","TCA"="Ciclo TCA I (procariotas)","PWY-5667"="Bios\\u00edntesis de CDP-diacilglicerol I",
 "PWY-6122"="Bios\\u00edntesis de 5-aminoimidazol ribonucle\\u00f3tido II","PWY-7229"="Bios\\u00edntesis de nucle\\u00f3tidos de adenosina I",
 "SER-GLYSYN-PWY"="Bios\\u00edntesis de L-serina y glicina","PWY-7219"="Bios\\u00edntesis de ribonucle\\u00f3tidos de adenosina",
 "PWY4FS-8"="Bios\\u00edntesis de fosfatidilglicerol II","PWY-5686"="Bios\\u00edntesis de UMP")
de[,Etiqueta:=ifelse(pathway%in%names(trad),unname(trad[pathway]),description)]
de[,Criterio:="Doce rutas de mayor media, sin p; excluye engineered/superpathway/plastidic y conserva una variante por nombre base"]
tabla(de,"mapa_calor_seleccion_MetaCyc")
h<-datos$ITS2; top_h<-names(sort(colMeans(h),decreasing=TRUE))[1:10]
lh<-c(soil_saprotroph="Sapr\\u00f3trofos del suelo",wood_saprotroph="Sapr\\u00f3trofos de madera",litter_saprotroph="Sapr\\u00f3trofos de hojarasca",plant_pathogen="Pat\\u00f3genos vegetales",
 animal_parasite="Par\\u00e1sitos animales",mycoparasite="Micopar\\u00e1sitos",foliar_endophyte="End\\u00f3fitos foliares",root_endophyte="End\\u00f3fitos radiculares",ectomycorrhizal="Ectomicorr\\u00edcicos",sooty_mold="Hongos de fumagina",
 unspecified_saprotroph="Sapr\\u00f3trofos no especificados",lichenized="Liquenizados",dung_saprotroph="Sapr\\u00f3trofos de esti\\u00e9rcol",
 `nectar/tap_saprotroph`="Sapr\\u00f3trofos de n\\u00e9ctar/savia",arbuscular_mycorrhizal="Micorr\\u00edcicos arbusculares")
lh<-setNames(ifelse(top_h%in%names(lh),lh[top_h],gsub("_"," ",top_h)),top_h)
longs<-list()
hm<-function(mat,seleccion,etiquetas,reino,titulo) {
 m<-mat[,seleccion,drop=FALSE]; z<-scale(m);stopifnot(all(is.finite(z)))
 d<-melt(data.table(ParcelaUID=rownames(m),m),id.vars="ParcelaUID",variable.name="Funcion",value.name="Proporcion")
 dz<-melt(data.table(ParcelaUID=rownames(z),z),id.vars="ParcelaUID",variable.name="Funcion",value.name="Z")
 d<-merge(d,dz,by=c("ParcelaUID","Funcion"));d[,Cobertura:=env[ParcelaUID,"Cobertura"]]
 d[,Media_pct:=100*colMeans(m)[match(Funcion,colnames(m))]]
 d[,Etiqueta:=paste0(unname(etiquetas[as.character(Funcion)]),"  [",sprintf("%.2f",Media_pct),"%]")]
 niveles<-d[match(seleccion,Funcion),Etiqueta];d[,Etiqueta:=factor(Etiqueta,levels=rev(niveles))]
 d[,ParcelaUID:=factor(ParcelaUID,levels=rownames(mat))];d[,Reino:=reino]
 longs[[reino]]<<-d
 ggplot(d,aes(ParcelaUID,Etiqueta,fill=Z))+geom_tile(colour="white",linewidth=.7)+facet_grid(.~Cobertura,scales="free_x",space="free_x")+
 scale_fill_gradient2(low="#2166AC",mid="#F7F7F7",high="#B2182B",midpoint=0,limits=c(-3,3),name="Z por fila")+
 scale_x_discrete(labels=function(v) paste0("P",sub(".*0","",v)),expand=c(0,0))+scale_y_discrete(expand=c(0,0))+
 labs(title=titulo,x=NULL,y=NULL)+tema_tesis(10)+theme(panel.grid=element_blank(),axis.ticks=element_blank(),strip.background=element_rect(fill="#edf1f4",colour=NA),
 plot.title=element_text(face="bold",size=12),legend.position="right",plot.margin=margin(12,12,12,12))
}
fm<-(hm(datos$`16S`,de$pathway,setNames(de$Etiqueta,de$pathway),"Bacterias","a  Bacterias | rutas MetaCyc predichas") /
 hm(h,top_h,lh,"Hongos","b  Hongos | estilos de vida asignados"))+
 patchwork::plot_layout(guides="collect",heights=c(12,10))+
 patchwork::plot_annotation(title="Perfiles funcionales en bosque, cacao y caucho",
 caption="Color: desviaci\\u00f3n respecto de la media de cada fila (Z). Rojo = mayor; azul = menor. No indica significaci\\u00f3n.\nEntre corchetes: abundancia relativa media de las nueve parcelas. Bacterias: total de rutas; hongos: lecturas anotadas.\nColumnas: parcelas (P1-P3 por cobertura). Selecci\\u00f3n por representaci\\u00f3n global, sin utilizar p; matrices completas en anexos.")
fm<-fm & theme(plot.caption=element_text(hjust=0,size=9))
guardar_figura(fm,"Figura_O2_funcional_mapa_calor",30,30,objetivo="Objetivo_2")
tabla(rbindlist(longs),"mapa_calor_datos")
writeLines(capture.output(sessionInfo()),file.path(s$objetos,"O2_funcional_edafico_sessionInfo.txt"))
print(rbindlist(lapply(res,`[[`,"resumen")))
message("Mapa de calor y revision edafica completados.")
