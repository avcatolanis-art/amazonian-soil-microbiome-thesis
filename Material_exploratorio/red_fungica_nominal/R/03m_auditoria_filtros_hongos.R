source("Analisis/00_comun/setup.R")
requerir_paquetes("data.table")
salida <- crear_salida("Objetivo_2")
prefijos <- c(Genero="O2_red_hongos_genero_TestNet_ITS2",Familia="O2_red_separadas_ITS2")
res <- lapply(names(prefijos),function(nivel) {
  pr <- prefijos[[nivel]]
  x <- readRDS(file.path(salida$objetos,paste0(pr,"_resultados.rds")))
  e <- x$entrada
  a <- e$auditoria
  min_n <- max(8L,ceiling(0.2*nrow(e$cuentas)))
  s <- a$Prevalencia_muestras>=min_n
  sp <- s & a$Prevalencia_parcelas>=4
  ar <- x$resultado$asociaciones[abs(r_descriptivo)>=0.6 & p_omnibus<0.05]
  d <- e$diagnostico
  # Resumen pondera cada parcela por igual, como el filtro de abundancia.
  incluida <- mean(tapply(d$Fraccion_incluida,d$ParcelaUID,mean))
  data.table::data.table(Nivel=nivel,Taxones_asignados_validos=nrow(a),
    Prevalencia_minima_submuestras=min_n,Pasan_prevalencia_submuestras=sum(s),
    Pasan_ademas_4_parcelas=sum(sp),Pasan_ademas_abundancia_01pct=sum(a$Seleccionada),
    Descartados_por_abundancia_tras_prevalencia=sum(sp & !a$Seleccionada),
    Fraccion_lecturas_originales_incluida_media_parcela=incluida,
    Pares_evaluados=nrow(x$resultado$asociaciones),
    Nodos_conectados=length(unique(c(ar$Taxon_1,ar$Taxon_2))),
    Aristas_nominales=nrow(ar),Positivas=sum(ar$r_descriptivo>0),Negativas=sum(ar$r_descriptivo<0))
})
res <- data.table::rbindlist(res)
guardar_tabla(res,"O2_red_hongos_auditoria_filtros","Objetivo_2")
print(res)
