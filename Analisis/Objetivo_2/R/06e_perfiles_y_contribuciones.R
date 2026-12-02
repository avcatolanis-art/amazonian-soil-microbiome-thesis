# Presentacion funcional y contribuciones: no repite PERMANOVA, RDA, redes o SEM.
source("Analisis/00_comun/setup.R")
source("Analisis/00_comun/cargar.R")
requerir_paquetes(c("data.table", "ggplot2", "patchwork", "ggalluvial", "FuncDiv"))
library(data.table)
library(ggplot2)
library(ggalluvial)
s <- crear_salida("Objetivo_2")
x <- readRDS(file.path(s$objetos,"O2_funcional_insumos_validados.rds"))
stopifnot(all(x$auditoria$Correcto))
b <- file.path(s$base,"funcionales/bacterias_picrust2/picrust2_out")
qc <- list()
control <- function(nombre, ok, detalle="") {
  qc[[length(qc)+1L]] <<- data.table(Control=nombre,Correcto=all(ok),Detalle=detalle)
  if (!all(ok)) stop(nombre,": ",detalle)
}
tabla <- function(d,n) guardar_tabla(d,paste0("O2_funcional_",n),"Objetivo_2")
familia <- function(v) {
  v <- sub("^f__","",trimws(v))
  v[is.na(v)|!nzchar(v)|grepl("unclassified|unidentified|unknown|unassigned|uncultured|incertae|^NA$|^none$|^nan$",v,ignore.case=TRUE)] <- "Sin familia identificada"
  v
}
parcelar <- function(z,meta) {
  meta <- meta[match(rownames(z),SampleID)]
  control("Alineacion muestras",!anyNA(meta$SampleID))
  rowsum(z,meta$ParcelaUID,reorder=TRUE)/as.numeric(table(meta$ParcelaUID))
}
long <- function(z) melt(data.table(ParcelaUID=rownames(z),z),id.vars="ParcelaUID",variable.name="Funcion",value.name="Proporcion")
meta <- unique(metadata[,.(ParcelaUID,Cobertura)])[order(ParcelaUID)]
control("Diseno nueve parcelas 3x3",nrow(meta)==9 && all(table(meta$Cobertura)==3))

# Seleccion biologica anterior al calculo de contrastes; no depende de p.
ec <- data.table(Funcion=c("EC:3.2.1.4","EC:3.2.1.21","EC:3.2.1.14","EC:3.5.1.5","EC:3.1.3.1","EC:3.1.6.1"),
 Etiqueta=c("Celulasa","Beta-glucosidasa","Quitinasa","Ureasa","Fosfatasa alcalina","Arilsulfatasa"),
 Contexto=c("Hidrolisis de glucanos","Hidrolisis de beta-glucosidos","Hidrolisis de quitina","Hidrolisis de urea","Hidrolisis de fosfomonoesteres","Hidrolisis de esteres sulfato"))
ec[,Fuente:=paste0("https://enzyme.expasy.org/EC/",sub("EC:","",Funcion))]
ec[,Criterio:="Panel de seis enzimas relacionadas con transformacion de sustratos C/N/P/S; sin seleccionar por significacion"]
tabla(ec,"seleccion_EC")
top_h <- names(sort(colMeans(x$perfiles_parcela$FT_lifestyle_ANOTADAS),decreasing=TRUE))[1:6]
lab_h <- c(soil_saprotroph="Sapr\\u00f3trofos del suelo",wood_saprotroph="Sapr\\u00f3trofos de madera",litter_saprotroph="Sapr\\u00f3trofos de hojarasca",plant_pathogen="Pat\\u00f3genos vegetales",animal_parasite="Par\\u00e1sitos animales",mycoparasite="Micopar\\u00e1sitos")
stopifnot(all(top_h%in%names(lab_h)))

# Reconstruccion EC: conteo ASV / copias 16S predichas * copias EC predichas.
# seqtab_norm conserva solamente los ASV retenidos, pero esta redondeada.
norm <- fread(file.path(b,"EC_metagenome_out/seqtab_norm.tsv.gz"))
mk <- fread(file.path(b,"marker_predicted_and_nsti.tsv.gz"))
ids <- norm[[1]]
control("IDs retenidos unicos",!anyDuplicated(ids) && all(ids%in%colnames(conteos_16S)))
copies <- mk[["16S_rRNA_Count"]][match(ids,mk$sequence)]
control("Copias 16S positivas",all(is.finite(copies)&copies>0))
n <- t(sweep(conteos_16S[,ids,drop=FALSE],2,copies,"/"))
ns <- as.matrix(norm[,-1,with=FALSE]); colnames(ns)<-names(norm)[-1]
err_norm <- max(abs(n[,colnames(ns)]-ns))
control("Normalizacion reproduce tabla guardada",err_norm<=0.0051,paste("Error maximo",err_norm))
# PICRUSt2 2.5.2 usa los valores normalizados redondeados guardados para
# reconstruir los metagenomas. Se conserva esa precision de la corrida.
n <- ns
rownames(n) <- ids
pred <- fread(file.path(b,"EC_predicted.tsv.gz"),select=c("sequence",ec$Funcion))
pred <- pred[match(ids,sequence)]
control("Predicciones EC alineadas",identical(pred$sequence,ids))
gen <- as.matrix(pred[,-1,with=FALSE])
total <- fread(file.path(b,"EC_metagenome_out/pred_metagenome_unstrat.tsv.gz"))
total_mat <- as.matrix(total[,-1,with=FALSE]); rownames(total_mat)<-total[[1]]
den <- colSums(total_mat)[colnames(n)]
tax_b <- cargar_taxonomia("16S"); fam_b <- familia(tax_b$Family[match(ids,tax_b$ASV_ID)])
con_b <- list(); perfil_ec <- matrix(0,nrow=length(colnames(n)),ncol=nrow(ec),dimnames=list(colnames(n),ec$Funcion))
for (k in seq_len(nrow(ec))) {
  v <- n*gen[,k]
  observed <- total_mat[ec$Funcion[k],colnames(n)]
  err <- max(abs(colSums(v)-observed))
  control(paste("Reproduce EC",ec$Funcion[k]),err<=0.011,paste("Error absoluto maximo",err))
  perfil_ec[,k] <- colSums(v)/den
  z <- t(rowsum(v,fam_b,reorder=TRUE))/den
  p <- parcelar(z,meta_16S)
  d <- melt(data.table(ParcelaUID=rownames(p),p),id.vars="ParcelaUID",variable.name="Familia",value.name="Proporcion")
  d[,Funcion:=ec$Funcion[k]]; con_b[[k]] <- d
}
con_b <- rbindlist(con_b); con_b[,Reino:="Bacterias"]
perfil_ec <- parcelar(perfil_ec,meta_16S)
tabla(long(perfil_ec),"EC_perfiles_parcela")

# Hongos: agregar pares familia-estilo desde ASV; no asignar un gremio unico a una familia.
an <- x$anotacion[match(colnames(conteos_ITS2),ASV_ID)]
fam_h <- familia(an$UNITE_family)
con_h <- list()
for (g in colnames(x$perfiles_parcela$FT_lifestyle_ANOTADAS)) {
  sel <- an$FT_categoria=="informativa" & an$FT_primary_lifestyle==g
  sel[is.na(sel)] <- FALSE
  z <- t(rowsum(t(conteos_ITS2[,sel,drop=FALSE]),fam_h[sel],reorder=TRUE))/rowSums(conteos_ITS2)
  p <- parcelar(z,meta_ITS2)
  d <- melt(data.table(ParcelaUID=rownames(p),p),id.vars="ParcelaUID",variable.name="Familia",value.name="Proporcion")
  d[,Funcion:=g]; con_h[[g]] <- d
  control(paste("Reconstruccion fungica",g),max(abs(rowSums(p)-x$perfiles_parcela$FT_lifestyle_TODAS[rownames(p),g]))<1e-10)
}
con_h <- rbindlist(con_h); con_h[,Reino:="Hongos"]
con <- rbindlist(list(con_b,con_h)); con[,Familia:=as.character(Familia)]
con[,Cobertura:=meta$Cobertura[match(ParcelaUID,meta$ParcelaUID)]]
control("Contribuciones finitas no negativas",all(is.finite(con$Proporcion)&con$Proporcion>=0))
tabla(con,"contribuciones_familia_parcela")
tabla(an[,.(ASV_ID,UNITE_family,FT_categoria,FT_primary_lifestyle)],"asignaciones_fungicas_Sankey")
tabla(data.table(ASV_ID=ids,Familia=fam_b,Copias16S=copies,gen),"predicciones_ASV_EC_seleccionadas")

# Perfiles MetaCyc: panel pequeno equilibrado por procesos; se conserva matriz completa.
desc <- fread(file.path(b,"pathways_out/path_abun_unstrat_descrip.tsv.gz"))[,1:2,with=FALSE]
mc <- x$perfiles_parcela$MetaCyc_
desc[,Media:=colMeans(mc)[match(pathway,colnames(mc))]]
desc[,Elegible:=!grepl("engineered|superpathway|plastidic",description,ignore.case=TRUE)]
sel_mc <- unique(rbindlist(lapply(c("respiration","degradation","fermentation","biosynthesis"),function(pat) {
  a <- desc[Elegible & grepl(pat,description,ignore.case=TRUE)][order(-Media)]
  a <- head(a,2); a[,Grupo_seleccion:=pat]; a
})),by="pathway")
sel_mc[,Etiqueta:=gsub(" -- "," - ",description,fixed=TRUE)]
traducciones <- c("PWY-3781"="Respiraci\\u00f3n aerobia I (citocromo c)","PWY-181"="Fotorrespiraci\\u00f3n",
 "SALVADEHYPOX-PWY"="Degradaci\\u00f3n de nucle\\u00f3tidos de adenosina II","PWY-5695"="Bios\\u00edntesis de urato / degradaci\\u00f3n de IMP",
 "P108-PWY"="Fermentaci\\u00f3n de piruvato a propanoato I","ANAEROFRUCAT-PWY"="Fermentaci\\u00f3n homol\\u00e1ctica",
 "PWY-5101"="Bios\\u00edntesis de L-isoleucina II","ILEUSYN-PWY"="Bios\\u00edntesis de L-isoleucina I (desde treonina)")
sel_mc[pathway%in%names(traducciones),Etiqueta:=unname(traducciones[pathway])]
sel_mc[,Criterio:="Dos rutas de mayor media por grupo de proceso; sin p; excluye engineered, superpathway y plastidic; panel descriptivo no exhaustivo"]
tabla(sel_mc,"seleccion_MetaCyc")
labels <- c(setNames(sel_mc$Etiqueta,sel_mc$pathway),lab_h,setNames(ec$Etiqueta,ec$Funcion))
perfiles <- rbindlist(list(
  long(mc[,sel_mc$pathway,drop=FALSE])[,Reino:="Bacterias"],
  long(x$perfiles_parcela$FT_lifestyle_ANOTADAS[,top_h,drop=FALSE])[,Reino:="Hongos"]
))
perfiles[,Cobertura:=meta$Cobertura[match(ParcelaUID,meta$ParcelaUID)]]
tabla(perfiles,"perfiles_figura_principal")
wrap <- function(z,w=31) vapply(z,function(a) paste(strwrap(a,width=w),collapse="\n"),character(1))
perfil_plot <- function(d,titulo,eje,orden) {
  d <- copy(d); d[,Etiqueta:=factor(wrap(labels[as.character(Funcion)]),levels=rev(wrap(labels[orden])))]
  d[,Y:=as.numeric(Etiqueta)+(as.numeric(factor(Cobertura,levels=names(PALETA_COBERTURA)))-2)*0.22]
  d[,Yp:=Y+(match(ParcelaUID,sort(unique(ParcelaUID)))-2)*0.04,by=.(Funcion,Cobertura)]
  med <- d[,.(Proporcion=mean(Proporcion),Y=mean(Y)),by=.(Etiqueta,Cobertura)]
  ggplot(d,aes(x=100*Proporcion,y=Yp,colour=Cobertura))+
    geom_point(size=1.7,alpha=.7)+geom_point(data=med,aes(y=Y),shape=18,size=3.4)+
    scale_colour_manual(values=PALETA_COBERTURA,drop=FALSE)+
    scale_y_continuous(breaks=seq_along(levels(d$Etiqueta)),labels=levels(d$Etiqueta),expand=expansion(add=.55))+
    labs(title=titulo,x=eje,y=NULL)+tema_tesis(10)+theme(panel.grid.major.y=element_line(colour="#eeeeee"),plot.title=element_text(size=12,face="bold"))
}
fig1 <- (perfil_plot(perfiles[Reino=="Bacterias"],"a  Rutas bacterianas predichas","Abundancia relativa entre rutas (%)",sel_mc$pathway) |
 perfil_plot(perfiles[Reino=="Hongos"],"b  Estilos de vida f\\u00fangicos","Lecturas dentro del subconjunto anotado (%)",top_h))+
 patchwork::plot_layout(guides="collect")+patchwork::plot_annotation(title="Potencial funcional y estilos de vida por parcela",
 caption="C\\u00edrculos: parcelas; rombos: medias de tres parcelas por cobertura. Selecci\\u00f3n descriptiva independiente de p.\nBacterias: MetaCyc; hongos: FungalTraits. Los porcentajes tienen denominadores diferentes entre reinos.")
fig1 <- fig1 & theme(legend.position="bottom")
guardar_figura(fig1,"Figura_O2_funcional_perfiles",36,23,objetivo="Objetivo_2")
ep <- long(perfil_ec); ep[,Cobertura:=meta$Cobertura[match(ParcelaUID,meta$ParcelaUID)]]
guardar_figura(perfil_plot(ep,"Enzimas del panel de contribuciones bacterianas","Abundancia relativa respecto de todas las EC (%)",ec$Funcion),"Figura_O2_funcional_EC_perfiles",23,19,objetivo="Objetivo_2")

# Sankey: medias por cobertura de contribuciones relativas, luego reescala el conjunto mostrado a 100 por cobertura.
# La seleccion de familias sirve solo al dibujo; no a los calculos de diversidad.
flujos <- list(); destacados <- list()
for (r in c("Bacterias","Hongos")) {
  ff <- if(r=="Bacterias") ec$Funcion else top_h
  d <- con[Reino==r & Funcion%in%ff]
  ranking <- d[Familia!="Sin familia identificada",.(Media=sum(Proporcion)/9),by=Familia][order(-Media)]
  top <- head(ranking$Familia,5)
  destacados[[r]] <- data.table(Reino=r,Familia=top,Criterio="Cinco mayores contribuciones medias al conjunto seleccionado, sin p")
  d[,Familia_figura:=ifelse(Familia%in%top,Familia,ifelse(Familia=="Sin familia identificada",Familia,"Otras familias"))]
  d <- d[,.(Proporcion=sum(Proporcion)),by=.(ParcelaUID,Cobertura,Funcion,Familia_figura)]
  d <- d[,.(Media=sum(Proporcion)/3),by=.(Cobertura,Funcion,Familia_figura)]
  d[,Porcentaje:=100*Media/sum(Media),by=Cobertura]
  d[,Reino:=r]; d[,Etiqueta:=unname(labels[Funcion])]
  control(paste("Sankey suma 100",r),max(abs(d[,sum(Porcentaje),by=Cobertura]$V1-100))<1e-8)
  flujos[[r]] <- d
}
fl <- rbindlist(flujos); tabla(fl,"Sankey_flujos"); tabla(rbindlist(destacados),"Sankey_familias_destacadas")
sankey <- function(d,titulo) {
 d <- copy(d)[Porcentaje>0]
 d[,Cobertura:=factor(Cobertura,levels=names(PALETA_COBERTURA))]
 ggplot(d,aes(y=Porcentaje,axis1=Cobertura,axis2=Familia_figura,axis3=Etiqueta))+
  ggalluvial::geom_flow(aes(fill=Cobertura),width=.09,alpha=.62,knot.pos=.4)+
  ggalluvial::geom_stratum(width=.09,fill="#F4F4F4",colour="#7F8790",linewidth=.25)+
  geom_label(stat="stratum",aes(label=after_stat(stratum)),size=2.9,fill="white",alpha=.9,label.size=NA,label.padding=grid::unit(.1,"lines"))+
  scale_fill_manual(values=PALETA_COBERTURA)+scale_x_discrete(limits=c("Cobertura","Familia","Funci\\u00f3n / estilo"),expand=c(.15,.12))+
  labs(title=titulo,x=NULL,y=NULL)+theme_void(base_size=10)+
  theme(legend.position="none",axis.text.x=element_text(size=10,face="bold"),plot.title=element_text(size=12,face="bold"),plot.margin=margin(10,25,10,25))
}
fig2 <- (sankey(fl[Reino=="Bacterias"],"a  Bacterias | contribuciones predichas a seis enzimas EC") /
 sankey(fl[Reino=="Hongos"],"b  Hongos | familias y seis estilos de vida asignados"))+
 patchwork::plot_annotation(title="V\\u00ednculos entre cobertura, familias y perfiles funcionales",
 caption="Cada cobertura suma 100% del conjunto mostrado en cada reino; anchos no comparables entre reinos.\nMedias de tres parcelas; cinco familias destacadas y resto agrupado. Bandas = contribuciones/asignaciones, no interacciones.\nEC son familias enzimaticas predichas, no rutas MetaCyc completas ni actividades medidas. Fraccion no anotada: anexo de calidad.")
guardar_figura(fig2,"Figura_O2_funcional_Sankey",36,31,objetivo="Objetivo_2")

# Diversidad contribucional de familias identificadas. Las desconocidas no se convierten en una familia artificial.
dv <- list(); calidad_div <- list()
for (r in c("Bacterias","Hongos")) {
  d <- con[Reino==r & Funcion%in%if(r=="Bacterias") ec$Funcion else top_h]
  calidad_div[[r]] <- d[,.(Fraccion_familia_identificada=sum(Proporcion[Familia!="Sin familia identificada"])/sum(Proporcion)),by=.(Reino,ParcelaUID,Funcion)]
  z <- d[Familia!="Sin familia identificada" & Proporcion>0]
  a <- FuncDiv::alpha_div_contrib(metrics=c("richness","shannon_index","berger_parker_dominance"),contrib_tab=as.data.frame(z),
    samp_colname="ParcelaUID",func_colname="Funcion",taxon_colname="Familia",abun_colname="Proporcion",ncores=1,replace_NA=FALSE)
  dd <- rbindlist(lapply(names(a),function(nm) {
    m<-a[[nm]]; zz<-data.table(Funcion=rownames(m),m)
    zz<-melt(zz,id.vars="Funcion",variable.name="ParcelaUID",value.name="Valor"); zz[,Metrica:=nm]; zz
  }))
  dd[,Reino:=r]; dv[[r]] <- dd
}
dv <- rbindlist(dv); dv[,ParcelaUID:=as.character(ParcelaUID)]
dv[,Cobertura:=meta$Cobertura[match(ParcelaUID,meta$ParcelaUID)]]
# Verificacion independiente de Shannon contra las contribuciones de todas las familias identificadas.
manual <- con[Familia!="Sin familia identificada" & Proporcion>0,.(H=-sum((Proporcion/sum(Proporcion))*log2(Proporcion/sum(Proporcion)))),by=.(Reino,ParcelaUID,Funcion)]
cmp <- merge(dv[Metrica=="shannon_index"],manual,by=c("Reino","ParcelaUID","Funcion"))
control("FuncDiv Shannon coincide con formula directa",max(abs(cmp$Valor-cmp$H))<1e-10)
dv[Metrica=="shannon_index",Metrica:="shannon_log2"]
dv <- rbind(dv,dv[Metrica=="shannon_log2"][,`:=`(Valor=2^Valor,Metrica="familias_efectivas_q1")])
tabla(dv,"diversidad_contribucional"); tabla(rbindlist(calidad_div),"diversidad_contribucional_cobertura_taxonomica")
des <- dv[,.(Media=mean(Valor),Min=min(Valor),Max=max(Valor)),by=.(Reino,Funcion,Metrica,Cobertura)]
tabla(des,"diversidad_contribucional_resumen")
dd <- dv[Metrica=="familias_efectivas_q1",.(ParcelaUID,Funcion,Proporcion=Valor/100,Reino,Cobertura)]
figd <- (perfil_plot(dd[Reino=="Bacterias"],"a  Familias contribuyentes a enzimas predichas","N\\u00famero efectivo de familias (q = 1)",ec$Funcion) |
 perfil_plot(dd[Reino=="Hongos"],"b  Familias dentro de estilos de vida","N\\u00famero efectivo de familias (q = 1)",top_h))+
 patchwork::plot_layout(guides="collect")+patchwork::plot_annotation(title="Diversidad de familias en el subconjunto funcional identificado",
 caption="Descriptivo exploratorio por parcela. Excluye familia desconocida; su fracci\\u00f3n se reporta por funci\\u00f3n y parcela.\nBacterias: ponderaci\\u00f3n por contribuci\\u00f3n EC; hongos: por lecturas asignadas. No demuestra redundancia ni resiliencia.")
figd <- figd & theme(legend.position="bottom")
guardar_figura(figd,"Figura_O2_funcional_diversidad_contribucional",34,22,objetivo="Objetivo_2")
tabla(rbindlist(qc),"contribuciones_auditoria")
saveRDS(list(perfiles=perfiles,perfil_ec=perfil_ec,contribuciones=con,flujos=fl,diversidad=dv,calidad_div=rbindlist(calidad_div),seleccion_mc=sel_mc,seleccion_ec=ec,seleccion_h=top_h),
 file.path(s$objetos,"O2_funcional_contribuciones.rds"))
writeLines(capture.output(sessionInfo()),file.path(s$objetos,"O2_funcional_contribuciones_sessionInfo.txt"))
message("Perfiles, Sankey y diversidad contribucional completados. Sin repetir contrastes globales.")
