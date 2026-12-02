source("Analisis/00_comun/setup.R")
source("Analisis/Objetivo_2/R/red_separadas_funciones.R")
requerir_paquetes(c("TestNet","data.table"))
salida <- crear_salida("Objetivo_2")
modo <- commandArgs(trailingOnly=TRUE)
marcadores <- intersect(modo,c("ITS2","16S"))
if (!length(marcadores)) marcadores <- c("ITS2","16S")
for (marcador in marcadores) {
  pr <- paste0("O2_red_separadas_",marcador)
  archivo <- file.path(salida$objetos,paste0(pr,"_resultados.rds"))
  x <- readRDS(archivo)
  if (!any(x$resultado$asociaciones$q_omnibus<0.1)) {
    message(marcador,": no hay aristas originales; no procede evaluar su persistencia.")
    next
  }
  entrada_red <- x$entrada
  parcelas_red <- unique(entrada_red$grupo)
  cl <- parallel::makePSOCKcluster(4L)
  parallel::clusterExport(cl,c("RAIZ","entrada_red"),envir=environment())
  parallel::clusterEvalQ(cl,{
    source(file.path(RAIZ,"Analisis/Objetivo_2/R/red_separadas_funciones.R"))
    requireNamespace("data.table")
    NULL
  })
  resultados_loo <- list()
  for (ii in split(seq_along(parcelas_red),ceiling(seq_along(parcelas_red)/4))) {
    tareas <- lapply(ii,function(i)list(g=parcelas_red[i],
      seed=if(marcador=="ITS2") 61000L+i else 62000L+i))
    rr <- parallel::parLapply(cl,tareas,function(tarea) {
      e <- entrada_red
      ok <- e$grupo!=tarea$g
      e$cuentas <- e$cuentas[ok,,drop=FALSE]
      e$grupo <- e$grupo[ok]
      z <- ejecutar_separada(e,19999L,tarea$seed)$asociaciones
      z[,Parcela_excluida:=tarea$g]
      z
    })
    resultados_loo <- c(resultados_loo,rr)
    guardar_tabla(data.table::rbindlist(resultados_loo),paste0(pr,"_LOO"),"Objetivo_2")
    message(marcador,": exclusiones terminadas ",length(resultados_loo),"/9")
  }
  parallel::stopCluster(cl)
  loo <- data.table::rbindlist(resultados_loo)
  stab <- loo[,.(Fraccion_LOO_q10=mean(q_omnibus<0.1),
    r_LOO_min=min(r_descriptivo),r_LOO_max=max(r_descriptivo)),
    by=.(Taxon_1,Taxon_2)]
  a <- merge(x$resultado$asociaciones,stab,by=c("Taxon_1","Taxon_2"))
  data.table::setorder(a,q_omnibus,p_omnibus)
  x$loo <- loo; x$asociaciones_estabilidad <- a
  saveRDS(x,archivo)
  guardar_tabla(a,paste0(pr,"_asociaciones_estabilidad"),"Objetivo_2")
  guardar_tabla(a[q_omnibus<0.1],paste0(pr,"_aristas_q10"),"Objetivo_2")
  message(marcador,": ",sum(a$q_omnibus<0.1 & a$Fraccion_LOO_q10>=7/9),
    " aristas originales persisten en al menos 7/9 exclusiones.")
}
