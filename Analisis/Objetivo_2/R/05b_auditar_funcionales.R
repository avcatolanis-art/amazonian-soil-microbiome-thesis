source("Analisis/00_comun/setup.R")
source("Analisis/00_comun/cargar.R")
requerir_paquetes(c("data.table","ggplot2","patchwork"))
salida <- crear_salida("Objetivo_2")
f <- file.path(salida$base,"funcionales")
reg <- list()
check <- function(nombre,ok,detalle="") {
  reg[[length(reg)+1L]] <<- data.table::data.table(Control=nombre,Correcto=all(ok),Detalle=detalle)
}
leer <- function(p) data.table::fread(file.path(f,p),check.names=FALSE)
matriz <- function(p) {
  d <- leer(p); z <- as.matrix(d[,-1,with=FALSE]); storage.mode(z)<-"numeric"
  rownames(z)<-d[[1]]; t(z)
}
promediar <- function(z,meta) {
  meta <- meta[match(rownames(z),SampleID)]
  rowsum(z,as.character(meta$ParcelaUID),reorder=TRUE)/as.numeric(table(meta$ParcelaUID))
}
an <- leer("hongos_traits/anotacion_por_ASV.tsv")
check("IDs ITS2 completos y unicos",!anyDuplicated(an$ASV_ID) && setequal(an$ASV_ID,colnames(conteos_ITS2)))
an <- an[match(colnames(conteos_ITS2),ASV_ID)]
tax <- cargar_taxonomia("ITS2")
tax <- tax[match(an$ASV_ID,ASV_ID)]
limpiar <- function(v) {
  v <- sub("^[a-z]__","",trimws(v))
  v[is.na(v) | grepl("incertae_sedis|unidentified|unclassified|^gs[0-9]+|_sp$|_sp\\.|^sp$|^fungi$|^none$|^na$|^nan$",v,ignore.case=TRUE)] <- ""
  v
}
for (r in c("Phylum","Class","Order","Family","Genus","Species"))
  check(paste("Taxonomia ITS2",r),identical(limpiar(tax[[r]]),an[[paste0("UNITE_",tolower(r))]]))
sub <- list()
for (nm in c("FT_lifestyle","FT_trofico","FG_gremio","FG_trofico")) {
  z <- matriz(paste0("hongos_traits/perfil_",nm,"_submuestra.tsv"))
  check(paste(nm,"IDs muestras"),setequal(rownames(z),rownames(conteos_ITS2)))
  z <- z[rownames(conteos_ITS2),,drop=FALSE]
  check(paste(nm,"suma lecturas"),all(rowSums(z)==rowSums(conteos_ITS2)))
  check(paste(nm,"cuentas validas"),all(is.finite(z)&z>=0&z==floor(z)))
  sub[[nm]] <- z
  if (nm!="FT_trofico") {
    columna <- switch(nm,FT_lifestyle="FT_primary_lifestyle",FG_gremio="FG_guild",FG_trofico="FG_trophicMode")
    cat <- an[[paste0(substr(nm,1,2),"_categoria")]]
    cat <- ifelse(cat=="informativa",an[[columna]],cat)
    rec <- t(rowsum(t(conteos_ITS2),cat,reorder=TRUE))
    check(paste(nm,"reconstruccion ASV"),setequal(colnames(rec),colnames(z)) && max(abs(rec[,colnames(z)]-z))==0)
  }
}
map <- leer("hongos_traits/mapeo_lifestyle_a_modo_trofico.tsv")
gr <- map$modo_trofico[match(colnames(sub$FT_lifestyle),map$primary_lifestyle)]
check("Mapa trofico completo",!anyNA(gr))
rec <- t(rowsum(t(sub$FT_lifestyle),gr,reorder=TRUE))
check("FT trofico reconstruido con mapa",max(abs(rec[,colnames(sub$FT_trofico)]-sub$FT_trofico))==0)
for (nm in c("MetaCyc","KO")) {
  arch <- if(nm=="MetaCyc") "pathways_out/path_abun_unstrat.tsv.gz" else "KO_metagenome_out/pred_metagenome_unstrat.tsv.gz"
  z <- matriz(paste0("bacterias_picrust2/picrust2_out/",arch))
  check(paste(nm,"IDs muestras"),setequal(rownames(z),rownames(conteos_16S)))
  check(paste(nm,"valores validos"),all(is.finite(z)&z>=0) && all(rowSums(z)>0) && !anyDuplicated(colnames(z)))
  sub[[nm]] <- z[rownames(conteos_16S),,drop=FALSE]
}
parcelas <- list()
for (nm in names(sub)) {
  z <- sub[[nm]]
  es_hongo <- startsWith(nm,"F")
  modos <- if(es_hongo) c("TODAS","ANOTADAS") else ""
  for (modo in modos) {
    zz <- if(modo=="ANOTADAS") z[,!colnames(z)%in%c("no_asignada","ambigua"),drop=FALSE] else z
    check(paste(nm,modo,"denominador positivo"),all(rowSums(zz)>0))
    prop <- zz/rowSums(zz)
    rec <- promediar(prop,if(es_hongo) meta_ITS2 else meta_16S)
    archivo <- paste0("perfiles_parcela/perfil_",nm,"_parcela",if(nzchar(modo)) paste0("_",modo) else "",".tsv")
    d <- leer(archivo); m <- as.matrix(d[,-c(1,2),with=FALSE]); rownames(m)<-d$ParcelaUID
    diferencia <- max(abs(rec[rownames(m),colnames(m),drop=FALSE]-m))
    check(paste(nm,modo,"perfil parcela"),nrow(m)==9 && diferencia<0.000005 && max(abs(rowSums(m)-1))<0.00001,
      paste("Error maximo de redondeo:",signif(diferencia,3)))
    parcelas[[paste(nm,modo,sep="_")]] <- rec
  }
}
qc_h <- data.table::copy(meta_ITS2[,.(SampleID,ParcelaUID,Cobertura)])
qc_h[,FT_pct:=100*rowSums(conteos_ITS2[,an$FT_categoria=="informativa",drop=FALSE])/rowSums(conteos_ITS2)]
qc_h[,FG_pct:=100*rowSums(conteos_ITS2[,an$FG_categoria=="informativa",drop=FALSE])/rowSums(conteos_ITS2)]
old <- leer("hongos_traits/qc_anotacion_submuestra.tsv")[match(qc_h$SampleID,SampleID)]
check("QC fungico coincide con cuentas locales",max(abs(qc_h$FT_pct-old$pct_lecturas_FT_informativa))<=0.0051 && max(abs(qc_h$FG_pct-old$pct_lecturas_FG_informativa))<=0.0051)
qc_b <- leer("perfiles_parcela/qc_picrust2_submuestra.tsv")[match(rownames(conteos_16S),SampleID)]
check("Conteos bacterianos de entrada",all(qc_b$lecturas_entrada==rowSums(conteos_16S)))
mk <- leer("bacterias_picrust2/picrust2_out/marker_predicted_and_nsti.tsv.gz")
check("ASV colocados pertenecen a datos",!anyDuplicated(mk[[1]]) && all(mk[[1]]%in%colnames(conteos_16S)))
ret <- mk[[1]][mk$metadata_NSTI<=2]
ret_c <- rowSums(conteos_16S[,colnames(conteos_16S)%in%ret,drop=FALSE])
check("Lecturas retenidas PICRUSt2",all(ret_c==qc_b$lecturas_retenidas))
wn <- leer("bacterias_picrust2/picrust2_out/KO_metagenome_out/weighted_nsti.tsv.gz")
we <- leer("bacterias_picrust2/picrust2_out/EC_metagenome_out/weighted_nsti.tsv.gz")
check("NSTI EC y KO",setequal(wn[[1]],we[[1]]) && max(abs(wn[[2]]-we[[2]][match(wn[[1]],we[[1]])]))<1e-9)
qc_b[,NSTI_exacto:=wn[[2]][match(SampleID,wn[[1]])]]
qc_b[,Retenidas_pct_exacto:=100*ret_c/rowSums(conteos_16S)]
ph <- qc_h[,.(FT_pct=mean(FT_pct),FG_pct=mean(FG_pct),n_submuestras=.N),by=.(ParcelaUID,Cobertura)]
pb <- qc_b[,.(NSTI=mean(NSTI_exacto),Retenidas_pct=mean(Retenidas_pct_exacto),n_submuestras=.N),by=.(ParcelaUID,Cobertura)]
rh <- ph[,.(Parcelas=.N,FT_media=mean(FT_pct),FT_min=min(FT_pct),FT_max=max(FT_pct),FG_media=mean(FG_pct)),by=Cobertura]
rb <- pb[,.(Parcelas=.N,NSTI_media=mean(NSTI),NSTI_min=min(NSTI),NSTI_max=max(NSTI),Retenidas_media=mean(Retenidas_pct)),by=Cobertura]
guardar_tabla(ph,"O2_funcional_QC_hongos_parcela","Objetivo_2")
guardar_tabla(pb,"O2_funcional_QC_bacterias_parcela","Objetivo_2")
guardar_tabla(rh,"O2_funcional_QC_hongos_cobertura","Objetivo_2")
guardar_tabla(rb,"O2_funcional_QC_bacterias_cobertura","Objetivo_2")
an[,Lecturas:=colSums(conteos_ITS2)]
anom <- an[FT_categoria=="informativa",.(ASV=.N,Lecturas=sum(Lecturas)),by=FT_concordancia_UNITE]
guardar_tabla(anom,"O2_funcional_concordancia_taxonomica_FT","Objetivo_2")
reg <- data.table::rbindlist(reg)
guardar_tabla(reg,"O2_funcional_auditoria","Objetivo_2")
saveRDS(list(perfiles_parcela=parcelas,qc_hongos=ph,qc_bacterias=pb,
  anotacion=an,auditoria=reg,dimensiones=lapply(sub,dim)),file.path(salida$objetos,"O2_funcional_insumos_validados.rds"))
print(reg[Correcto==FALSE]); print(rh); print(rb); print(anom); print(lapply(sub,dim))
p1 <- ggplot2::ggplot(pb,ggplot2::aes(Cobertura,NSTI,colour=Cobertura))+
  ggplot2::geom_point(size=3,position=ggplot2::position_jitter(width=0.07,seed=42))+
  ggplot2::scale_colour_manual(values=PALETA_COBERTURA)+tema_tesis()+
  ggplot2::labs(title="a  Bacterias: distancia a referencias",y="NSTI ponderado medio por parcela",x=NULL)+
  ggplot2::theme(legend.position="none")
p2 <- ggplot2::ggplot(ph,ggplot2::aes(Cobertura,FT_pct,colour=Cobertura))+
  ggplot2::geom_point(size=3,position=ggplot2::position_jitter(width=0.07,seed=42))+
  ggplot2::scale_colour_manual(values=PALETA_COBERTURA)+tema_tesis()+
  ggplot2::labs(title="b  Hongos: anotaci\\u00f3n informativa",y="Lecturas anotadas por FungalTraits (%)",x=NULL)+
  ggplot2::scale_y_continuous(limits=c(0,100))+
  ggplot2::theme(legend.position="none")
p <- (p1+p2)+patchwork::plot_annotation(caption="Cada punto es una parcela (tres por cobertura). Indicadores distintos: NSTI no es porcentaje de anotaci\\u00f3n.")
guardar_figura(p,"Figura_O2_funcional_QC",28,14,objetivo="Objetivo_2")
if (any(!reg$Correcto)) stop("Hay controles no superados: revisar tabla O2_funcional_auditoria.")
