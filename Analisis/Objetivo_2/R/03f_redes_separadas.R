source("Analisis/00_comun/setup.R")
source("Analisis/Objetivo_2/R/red_separadas_funciones.R")
requerir_paquetes(c("TestNet","data.table","permute","igraph"))
salida <- crear_salida("Objetivo_2")
modo <- commandArgs(trailingOnly=TRUE)
prefijo <- "O2_red_separadas"
archivo_entrada <- file.path(salida$objetos,paste0(prefijo,"_entrada.rds"))
if (!file.exists(archivo_entrada) || "preparar" %in% modo) {
  source("Analisis/00_comun/cargar.R")
  preparar <- function(cuentas,tax,meta,marcador) {
    meta <- meta[match(rownames(cuentas),SampleID)]
    stopifnot(identical(meta$SampleID,rownames(cuentas)))
    fam <- sub("^f__","",trimws(tax$Family[match(colnames(cuentas),tax$ASV_ID)]))
    invalida <- is.na(fam) | fam=="" |
      grepl("unknown|uncultured|unclassified|sin clas|incertae[ _]sedis|_fam_|unidentified",
            fam,ignore.case=TRUE)
    z <- t(rowsum(t(cuentas[,!invalida,drop=FALSE]),fam[!invalida],reorder=TRUE))
    prop <- z/rowSums(cuentas)
    grupo <- as.character(meta$ParcelaUID)
    prop_parcela <- rowsum(prop,grupo,reorder=TRUE)/as.numeric(table(grupo))
    prev_p <- vapply(seq_len(ncol(z)),function(j)
      length(unique(grupo[z[,j]>0])),integer(1))
    aud <- data.table::data.table(Marcador=marcador,Taxon=colnames(z),
      Media_relativa_parcelas=colMeans(prop_parcela),
      Prevalencia_muestras=colSums(z>0),Prevalencia_parcelas=prev_p)
    aud[, Seleccionada := Media_relativa_parcelas>=0.001 &
      Prevalencia_muestras>=max(8L,ceiling(0.2*nrow(cuentas))) & Prevalencia_parcelas>=4]
    seleccion <- sort(aud[Seleccionada==TRUE,Taxon])
    stopifnot(length(seleccion)>=3)
    tab <- z[,seleccion,drop=FALSE]
    stopifnot(all(rowSums(tab)>0),all(rowSums(tab)<=rowSums(cuentas)))
    diag <- data.table::data.table(SampleID=rownames(cuentas),ParcelaUID=grupo,
      Cobertura=as.character(meta$Cobertura),Lecturas_originales=rowSums(cuentas),
      Lecturas_familias_incluidas=rowSums(tab),
      Fraccion_incluida=rowSums(tab)/rowSums(cuentas))
    guardar_tabla(aud,paste0(prefijo,"_",marcador,"_filtrado"),"Objetivo_2")
    guardar_tabla(diag,paste0(prefijo,"_",marcador,"_cobertura_lecturas"),"Objetivo_2")
    guardar_tabla(data.table::data.table(SampleID=rownames(tab),tab,check.names=FALSE),
      paste0(prefijo,"_",marcador,"_cuentas"),"Objetivo_2")
    list(cuentas=tab,grupo=grupo,meta=meta,auditoria=aud,diagnostico=diag,
         prop_parcela=prop_parcela[,seleccion,drop=FALSE])
  }
  entradas <- list(ITS2=preparar(conteos_ITS2,cargar_taxonomia("ITS2"),meta_ITS2,"ITS2"),
    Bacteria=preparar(conteos_16S,cargar_taxonomia("16S"),meta_16S,"16S"))
  names(entradas)[2] <- "16S"
  saveRDS(list(entradas=entradas,suelos=suelos),archivo_entrada)
} else entradas <- readRDS(archivo_entrada)$entradas
print(lapply(entradas,function(e)c(Submuestras=nrow(e$cuentas),
  Parcelas=length(unique(e$grupo)),Familias=ncol(e$cuentas),Pruebas=choose(ncol(e$cuentas),2))))
if ("preparar" %in% modo) quit(save="no")
seleccion_marcador <- intersect(modo,names(entradas))
if (!length(seleccion_marcador)) seleccion_marcador <- names(entradas)
for (marcador in seleccion_marcador) {
  e <- entradas[[marcador]]
  verificar_permutaciones_separadas(e$grupo)
  inicio <- Sys.time()
  message("TestNet separado: ",marcador,"; ",ncol(e$cuentas)," familias.")
  r <- ejecutar_separada(e,19999L,if (marcador=="ITS2") 51001L else 52001L)
  a <- r$asociaciones
  guardar_tabla(a,paste0(prefijo,"_",marcador,"_asociaciones"),"Objetivo_2")
  guardar_tabla(a[q_omnibus<0.1],paste0(prefijo,"_",marcador,"_aristas_q10"),"Objetivo_2")
  saveRDS(list(entrada=e,resultado=r,parametros=list(TestNet="1.0",
    adaptacion="Permutaciones estratificadas por tamano de parcela",
    max_permutaciones=19999L,q=0.1,umbral_abundancia=0.001,
    min_prevalencia=0.2,min_parcelas=4,segundos=as.numeric(difftime(Sys.time(),inicio,units="secs")))),
    file.path(salida$objetos,paste0(prefijo,"_",marcador,"_resultados.rds")))
  message(marcador,": ",sum(a$q_omnibus<0.1)," aristas q<0.10; menor q=",min(a$q_omnibus))
}
capture.output(sessionInfo(),file=file.path(salida$objetos,paste0(prefijo,"_sessionInfo.txt")))
