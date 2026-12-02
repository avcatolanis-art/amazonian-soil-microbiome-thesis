# Ejecutar desde la raiz. Solo Mantel y sus salidas; no repite rarefacciones ni otros bloques.
source("Analisis/00_comun/setup.R")
requerir_paquetes(c("data.table","vegan","permute","ggplot2","patchwork","readxl","ggrepel"))
library(data.table);library(ggplot2)
s<-crear_salida("Objetivo_2")
dir.create(file.path(s$base,"anexos"),showWarnings=FALSE)
tabla<-function(d,n) guardar_tabla(d,paste0("O2_mantel_",n),"Objetivo_2")

# Alcance ampliado solicitado: todos los atributos quimicos, sin textura.
pregunta<-"Como se relacionan las diferencias quimicas del suelo entre parcelas con la disimilitud de las comunidades bacterianas y fungicas?"
vars<-c(pH="pH (1:1)",Acidez="Al (cmol(+)/kg)",SAI="SAI (%)",CO="CO (%)",CIC="CIC (cmol(+)/kg)",CICE="CICE (cmol(+)/kg)",P="P disponible (mg/kg)",Ca="Ca (cmol(+)/kg)",Mg="Mg (cmol(+)/kg)",K="K (cmol(+)/kg)",Na="Na (cmol(+)/kg)",BT="BT (cmol(+)/kg)",SB="SB (%)")
etiquetas<-setNames(names(vars),names(vars))
reinos<-c(`16S`="Bacterias",ITS2="Hongos")
archivo_h<-file.path(RUTAS$objetivo_1,"resultados","objetos","O1_beta_resultados_Hellinger.rds")
h<-readRDS(archivo_h)
stopifnot(h$parametros$metrica=="hellinger",h$parametros$n_rarefacciones==1000)
ids<-attr(h$principal$ITS2$dist,"Labels")
su<-fread(file.path(RUTAS$datos,"00_metadata/fisicoquimicos_parcela.tsv"))
su<-su[match(ids,su[["Parcela UID"]])]
env<-data.frame(ParcelaUID=su[["Parcela UID"]],Cobertura=factor(c(bosque="Bosque",cacao="Cacao",caucho="Caucho")[tolower(su$Origen)],levels=names(PALETA_COBERTURA)))
env[,names(vars)]<-as.data.frame(su[,unname(vars),with=FALSE]);rownames(env)<-ids
stopifnot(nrow(env)==9,all(table(env$Cobertura)==3),!anyNA(env),all(vapply(env[,names(vars)],sd,numeric(1))>0))
D<-lapply(h$principal,function(z)z$dist)
for(m in names(D)) {
 stopifnot(identical(attr(D[[m]],"Labels"),ids),attr(D[[m]],"method")=="hellinger",length(D[[m]])==36,all(is.finite(D[[m]])))
 stopifnot(max(abs(colMeans(h$principal[[m]]$replicas)-as.numeric(D[[m]])))<1e-10)
}
# La distancia univariada estandarizada es la diferencia absoluta en unidades de DE.
# Spearman es invariante a esta escala positiva; no se eligen transformaciones por p.
E<-lapply(names(vars),function(v) {
 e<-dist(scale(env[,v,drop=FALSE]))
 # Evitar que errores de coma flotante rompan empates de diferencias iguales.
 e[]<-round(as.numeric(e),12)
 e
});names(E)<-names(vars)
tabla(as.data.table(env),"ambiente")
tabla(data.table(Variable=names(vars),cor(env[,names(vars)],method="spearman")),"correlaciones_suelo")

# Verificar la discrepancia del insumo compartido cuando los objetos históricos
# estén disponibles. Su ausencia no impide reproducir Mantel desde el objeto
# Hellinger validado del servidor.
base_path<-file.path(s$objetos,"O2_base_analitica.rds")
bray_path<-file.path(RUTAS$analisis,"Objetivo_1/resultados/objetos/O1_beta_resultados.rds")
if (file.exists(base_path) && file.exists(bray_path)) {
 base<-readRDS(base_path)
 bray<-readRDS(bray_path)
 aud<-rbindlist(lapply(names(D),function(m) data.table(Marcador=m,
  Metodo_base_O2=attr(base$distancias[[m]],"method"),Metodo_usado_Mantel=attr(D[[m]],"method"),
  Max_diferencia_base_vs_Hellinger=max(abs(as.numeric(base$distancias[[m]])-as.numeric(D[[m]]))),
  Base_igual_Bray=isTRUE(all.equal(as.numeric(base$distancias[[m]]),as.numeric(bray$principal[[m]]$dist))),
  Promedio_1000_verificado=max(abs(colMeans(h$principal[[m]]$replicas)-as.numeric(D[[m]])))<1e-10)))
 tabla(aud,"auditoria_distancias")
} else {
 message("Objetos históricos de auditoría no disponibles; se conserva la auditoría existente.")
}

# Coordenadas de parcelas: no incluir pasturas ausentes del diseno molecular.
coord<-as.data.table(readxl::read_excel(file.path(RUTAS$datos,"04_fuentes_externas","Supplementary_Data_Tables_v4.xlsx"),sheet="Table S1"))
pref<-c(SF="BBP",CA="CCP",RB="CHP")
coord[,ParcelaUID:=paste0(pref[substr(plot_code,1,2)],sprintf("%02d",as.integer(plot_number)))]
coord<-coord[match(ids,ParcelaUID)]
coord[,`:=`(longitude=as.numeric(longitude),latitude=as.numeric(latitude))]
stopifnot(identical(coord$ParcelaUID,ids),!anyNA(coord[,.(longitude,latitude)]))
coord[,Cobertura:=env$Cobertura]
tabla(coord,"coordenadas")
haversine<-function(lon,lat) {
 a<-lat*pi/180;b<-lon*pi/180
 x<-outer(a,a,"-");y<-outer(b,b,"-")
 as.dist(6371008.8*2*asin(pmin(sqrt(sin(x/2)^2+outer(cos(a),cos(a))*sin(y/2)^2),1)))
}
geo<-haversine(coord$longitude,coord$latitude);attr(geo,"Labels")<-ids
stopifnot(length(geo)==36,all(is.finite(geo)),all(geo>0))

protocolo<-c("# Mantel: pregunta y especificacion fijadas para este bloque", "",pregunta,"",
 "Unidad: nueve parcelas (tres por cobertura); 36 pares dependientes. No se usan submuestras como replicas ni se mezclan ASV de reinos diferentes.",
 "Veintiseis contrastes: distancias Hellinger de cada reino frente a diferencias absolutas estandarizadas de los 13 atributos quimicos, por separado. Hipotesis direccional: mayor diferencia edafica se asocia con mayor disimilitud composicional. Mantel de Spearman; prueba unilateral superior, 9999 permutaciones libres de etiquetas de parcela, semilla 91307. Se conserva tambien cualquier coeficiente negativo, sin cambiar la cola tras observarlo.",
 "El alcance se amplio por solicitud del usuario tras el bloque inicial CO/K/CIC: se incluyen todos los atributos quimicos disponibles y se excluyen arena, limo y arcilla. Esta ampliacion no es una seleccion por significacion. Se reportan todos los resultados y se conserva el mismo metodo; no constituye un protocolo original preregistrado.",
 "Sensibilidades previamente definidas: excluir cada parcela y recalcular r sin nuevos p; repetir el contraste restringiendo permutaciones a cobertura (215 permutaciones mas observacion; hipotesis condicionada distinta). Se describen coordenadas y relacion de distancias con separacion geografica, sin interpretar ausencia de correlacion como demostracion de independencia espacial.",
 "Se reportan los 26 p nominales sin ajuste; no se controla el error familiar. La ubicacion principal no implica causalidad, efectos independientes de otros suelos o confirmacion externa. No se filtran conexiones por significacion.",
 "Fuente Hellinger: objeto del servidor, 1000 rarefacciones ya realizadas; ninguna nueva rarefaccion. La base comun O2 etiquetada como Hellinger se compara numericamente y se conserva sin cambios para auditar otros bloques.")
writeLines(protocolo,file.path(s$base,"anexos/O2_mantel_protocolo.md"))

firma<-list(distancias=D,distancias_edaficas=E,ambiente=env,metodo="spearman",alternativa="greater",permutaciones=9999L,semilla=91307L)
cache_path<-file.path(s$objetos,"O2_mantel_resultados.rds")
cache<-if(file.exists(cache_path))readRDS(cache_path) else NULL
if(!is.null(cache)&&identical(cache$firma,firma)) {
 res<-cache$resultados;message("Mantel recuperado del objeto: no se repiten permutaciones.")
} else {
 set.seed(91307)
 perms<-permute::shuffleSet(9,nset=9999,control=permute::how(within=permute::Within(type="free")))
 restr<-permute::allPerms(9,control=permute::how(blocks=env$Cobertura,within=permute::Within(type="free")))
 stopifnot(nrow(perms)==9999,nrow(restr)==215)
 res<-list()
 for(m in names(reinos)) for(v in names(vars)) {
  clave<-paste(m,v,sep="_")
  reutilizable<-!is.null(cache) && !is.null(cache$resultados[[clave]]) &&
   identical(cache$firma$distancias[[m]],D[[m]]) && identical(cache$firma$distancias_edaficas[[v]],E[[v]]) &&
   identical(cache$firma$semilla,91307L) && identical(cache$permutaciones,perms) &&
   identical(cache$permutaciones_restringidas,restr)
  if(reutilizable) {res[[clave]]<-cache$resultados[[clave]];next}
  z<-vegan::mantel(D[[m]],E[[v]],method="spearman",permutations=perms)
  zr<-vegan::mantel(D[[m]],E[[v]],method="spearman",permutations=restr)
  loo<-rbindlist(lapply(seq_along(ids),function(i) {
   dd<-as.dist(as.matrix(D[[m]])[-i,-i]);ee<-as.dist(as.matrix(E[[v]])[-i,-i])
   data.table(Marcador=m,Variable=v,Parcela_excluida=ids[i],r=cor(as.numeric(dd),as.numeric(ee),method="spearman"))
  }))
  # Verificacion independiente del coeficiente y de la formula de p permutacional.
  ro<-cor(as.numeric(D[[m]]),as.numeric(E[[v]]),method="spearman")
  pmanual<-(1+sum(z$perm>=ro-sqrt(.Machine$double.eps)))/(1+length(z$perm))
  stopifnot(abs(ro-z$statistic)<1e-12,abs(pmanual-z$signif)<1e-12)
  res[[paste(m,v,sep="_")]]<-list(test=z,restringido=zr,loo=loo,
   resumen=data.table(Marcador=m,Reino=unname(reinos[m]),Variable=v,n_parcelas=9L,n_pares=36L,
    r=unname(z$statistic),p_nominal=z$signif,Permutaciones=length(z$perm),
    p_restringido_cobertura=zr$signif,Permutaciones_restringidas=length(zr$perm),
    r_LOO_min=min(loo$r),r_LOO_max=max(loo$r),Exclusiones_mismo_signo=sum(sign(loo$r)==sign(z$statistic))))
 }
 saveRDS(list(firma=firma,resultados=res,permutaciones=perms,permutaciones_restringidas=restr),cache_path)
}
rr<-rbindlist(lapply(res,`[[`,"resumen"));loo<-rbindlist(lapply(res,`[[`,"loo"))
tabla(rr,"resumen");tabla(loo,"sensibilidad_parcelas")
tabla(rr[,.(Reino,Variable,n_parcelas,r,p_nominal)],"tabla_principal")

# Datos de cada pareja de parcelas; conservar su dependencia en los graficos.
ij<-which(lower.tri(matrix(0,9,9)),arr.ind=TRUE)
pares<-rbindlist(lapply(names(reinos),function(m) rbindlist(lapply(names(vars),function(v)
 data.table(Marcador=m,Variable=v,Parcela1=ids[ij[,1]],Parcela2=ids[ij[,2]],
  Tipo=ifelse(env$Cobertura[ij[,1]]==env$Cobertura[ij[,2]],"Misma cobertura","Distinta cobertura"),
  Diferencia_edafica=as.numeric(E[[v]]),Hellinger=as.numeric(D[[m]]),Separacion_m=as.numeric(geo))))))
tabla(pares,"pares")
espacial<-rbindlist(c(lapply(names(D),function(m)data.table(Matriz=m,rho_distancia_geografica=cor(as.numeric(D[[m]]),as.numeric(geo),method="spearman"))),
 lapply(names(E),function(v)data.table(Matriz=v,rho_distancia_geografica=cor(as.numeric(E[[v]]),as.numeric(geo),method="spearman")))))
tabla(espacial,"diagnostico_geografico_descriptivo")

# Presentacion integrada con linkET y anexos; mismo objeto y nombres estables.
source("Analisis/Objetivo_2/R/07c_figura_mantel_linkET.R",local=TRUE)
writeLines(capture.output(sessionInfo()),file.path(s$objetos,"O2_mantel_sessionInfo.txt"))
print(rr)
