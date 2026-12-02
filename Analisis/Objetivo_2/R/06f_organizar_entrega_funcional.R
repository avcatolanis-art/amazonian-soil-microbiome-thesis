# Indice, tabla principal y documentacion. No ejecuta pruebas estadisticas.
source("Analisis/00_comun/setup.R")
requerir_paquetes("data.table")
library(data.table)
s <- crear_salida("Objetivo_2")
tab <- function(n) fread(file.path(s$tablas,paste0("O2_funcional_",n,".tsv")))
q <- tab("contribuciones_auditoria"); stopifnot(all(q$Correcto))
g <- tab("pruebas_globales")
t <- g[!grepl("complementaria",Prueba)]
t[,Reino:=ifelse(Marcador=="16S","Bacterias","Hongos")]
t[,Interpretacion:=fcase(
 Marcador=="ITS2" & Prueba=="Cobertura exacta 3x3","Diferencia global acompanada de heterogeneidad de dispersion; no aisla diferencias de centroides",
 Marcador=="ITS2" & Prueba=="Dispersion","Dispersion heterogenea entre coberturas",
 Marcador=="ITS2" & grepl("RDA",Prueba),"Asociacion conjunta exploratoria con pH y BT, condicionada al subconjunto anotado y covariacion con cobertura",
 Marcador=="16S" & Prueba=="Cobertura exacta 3x3","Sin evidencia clara de diferencias; no demuestra equivalencia funcional",
 Marcador=="16S" & Prueba=="Dispersion","No se detecta heterogeneidad de dispersion",
 default="Sin evidencia clara de asociacion conjunta con pH y bases totales; no demuestra ausencia de relaciones")]
guardar_tabla(t[,.(Reino,Prueba,Parcelas,Categorias,F,R2,R2_ajustado,p_nominal,Permutaciones,Interpretacion)],"O2_funcional_tabla_principal","Objetivo_2")
qc <- merge(tab("QC_bacterias_parcela"),tab("QC_hongos_parcela"),by=c("ParcelaUID","Cobertura"),suffixes=c("_16S","_ITS2"))
qc <- melt(qc,id.vars=c("ParcelaUID","Cobertura"),measure.vars=c("NSTI","Retenidas_pct","FT_pct","FG_pct"),variable.name="Indicador",value.name="Valor")
qc <- qc[,.(Parcelas=.N,Media=mean(Valor),Minimo=min(Valor),Maximo=max(Valor)),by=.(Cobertura,Indicador)]
qc[,Cobertura:=factor(Cobertura,levels=names(PALETA_COBERTURA))];setorder(qc,Cobertura,Indicador)
guardar_tabla(qc,"O2_funcional_calidad_resumen","Objetivo_2")

# Un solo indice: apunta a originales, sin duplicar figuras o matrices.
fi <- data.table(Codigo=c("F1","F2","F3",paste0("S-F",1:7)),
 Papel=c(rep("Principal",3),rep("Anexo",7)),
 Titulo=c("Mapa de calor: patrones por parcela","Ordenacion: variacion de perfiles completos","RDA: asociacion exploratoria con el suelo",
 "Sankey: cobertura, familias y funciones","Perfiles seleccionados en escala de abundancia","Calidad de prediccion y anotacion","Denominadores fungicos",
 "Enzimas seleccionadas por parcela","Diversidad de familias contribuyentes","Revision exploratoria pH + CO + P"),
 Nombre=c("mapa_calor","ordenacion","RDA_suelo","Sankey","perfiles","QC","hongos_lifestyles","EC_perfiles","diversidad_contribucional","RDA_pH_CO_P"))
fi[,Archivo:=paste0("figuras/Figura_O2_funcional_",Nombre,".png")]
stopifnot(all(file.exists(file.path(s$base,fi$Archivo))))
tt <- data.table(Codigo=c("T1","T2","S-T1a","S-T1b","S-T2a","S-T2b","S-T3","S-T4","S-T5","S-T6a","S-T6b","S-T7a","S-T7b","S-T7c","S-T8","S-T9","S-T10","S-T11","S-T12a","S-T12b","S-T13a","S-T13b","S-T13c","S-T14"),
 Titulo=c("Calidad por cobertura: media y rango de tres parcelas","Sintesis estadistica principal","QC bacterias por parcela","QC hongos por parcela","Matriz MetaCyc analizada","Matriz FungalTraits analizada",
 "Seleccion de rutas MetaCyc","Seleccion de enzimas EC","Contribuciones de todas las familias por parcela","Flujos del Sankey","Familias destacadas en Sankey",
 "RDA: pruebas marginales","RDA: VIF","RDA: exclusiones de una parcela","Diversidad contribucional","Fraccion con familia identificada","Auditoria de contribuciones","Predicciones EC por ASV y familia",
 "Mapa de calor: seleccion y nombres completos","Mapa de calor: proporciones y Z","Suelo: decision de predictores","Suelo: correlaciones","Suelo: datos por parcela","Diagnostico de anotacion/referencias y PC1"),
 Nombre=c("calidad_resumen","tabla_principal","QC_bacterias_parcela","QC_hongos_parcela","16S_matriz_analizada","ITS2_matriz_analizada",
 "seleccion_MetaCyc","seleccion_EC","contribuciones_familia_parcela","Sankey_flujos","Sankey_familias_destacadas",
 "RDA_marginales","RDA_VIF","RDA_LOO","diversidad_contribucional","diversidad_contribucional_cobertura_taxonomica","contribuciones_auditoria","predicciones_ASV_EC_seleccionadas",
 "mapa_calor_seleccion_MetaCyc","mapa_calor_datos","edafico_decision_predictores","edafico_correlaciones","edafico_datos_modelo","diagnostico_referencia_PC1"))
tt<-rbindlist(list(tt,data.table(Codigo=paste0("S-T15",letters[1:4]),Titulo=c("Modelo ampliado: resultado global","Modelo ampliado: pruebas marginales","Modelo ampliado: VIF","Modelo ampliado: sensibilidad a parcelas"),Nombre=c("edafico_resumen","edafico_marginales","edafico_VIF","edafico_LOO"))))
tt[,Archivo:=paste0("tablas/O2_funcional_",Nombre,".tsv")]
stopifnot(all(file.exists(file.path(s$base,tt$Archivo))))
guardar_tabla(rbindlist(list(fi[,.(Codigo,Titulo,Archivo)],tt[,.(Codigo,Titulo,Archivo)])),"O2_funcional_indice_entrega","Objetivo_2")
md <- c("# Objetivo 2: bloque funcional listo para revision", "",
 "Numeracion interna de este bloque; la numeracion definitiva se asignara al integrar el objetivo 2 en la tesis. No se ha modificado el Word.","",
 "## Figuras", "", "| Codigo | Uso | Figura (PNG; PDF con el mismo nombre) |", "|---|---|---|",
 sprintf("| %s | %s | [%s](../%s) |",fi$Codigo,fi$Papel,fi$Titulo,fi$Archivo),"",
 "## Tablas", "", "| Codigo | Tabla |", "|---|---|",sprintf("| %s | [%s](../%s) |",tt$Codigo,tt$Titulo,tt$Archivo),"",
 "Otros soportes: perfiles_figura_principal, EC_perfiles_parcela, asignaciones_fungicas_Sankey, diversidad_contribucional_resumen y diagnostico_referencia_PC1 en tablas/.","",
 "## Metodos y pies de figura", "",
 "[Metodos de contribuciones y presentacion](O2_funcional_contribuciones_metodos.md).",
 "[Metodos, pies de figuras principales y revision edafica actual](O2_funcional_revision_edafica_metodos.md).",
 "[Registro de analisis multivariados iniciales](O2_funcional_metodo_y_resultados.md).","",
 "## Reproducibilidad", "",
 "Desde la raiz de Tesis_maestria: source('Analisis/Objetivo_2/ejecutar_presentacion_funcional.R'). Requiere los objetos validados y las salidas del servidor. Reutiliza los contrastes por cobertura existentes. El modelo edafico revisado usa cache y solo se recalcula si cambian los insumos o su especificacion. No ejecuta otros bloques del objetivo 2. Paquetes adicionales: ggalluvial y FuncDiv.","",
 "Objetos: O2_funcional_contribuciones.rds, O2_funcional_analisis_resultados.rds y O2_funcional_modelo_edafico.rds. Scripts: 06e, 06g y 06f, en ese orden.")
writeLines(md,file.path(s$base,"anexos/O2_funcional_INDICE.md"))

metodos <- c("# Objetivo 2: contribuciones taxonomicas y presentacion funcional", "",
 "## Alcance y unidad", "",
 "Se analizaron nueve parcelas (tres por cobertura), con 40 submuestras bacterianas y 42 fungicas. Se calcularon proporciones por submuestra y se promediaron dentro de cada parcela; los resumenes por cobertura dan igual peso a sus tres parcelas. Datos/ y las salidas originales del servidor permanecen sin cambios. No se repitieron PERMANOVA, dispersion, RDA, redes, SEM ni Procrustes.","",
 "## Seleccion descriptiva", "",
 "La figura de perfiles muestra hasta dos rutas MetaCyc con mayor abundancia media de cada grupo: respiracion, degradacion, fermentacion y biosintesis. La busqueda por nombre se documenta y se excluyen engineered, superpathway y plastidic de la seleccion grafica, no de la matriz global. Es una muestra descriptiva de rutas predichas, no un inventario de procesos del ecosistema. Se conservan nombres originales y codigos en S-T3. En hongos se muestran los seis estilos con mayor media entre las lecturas anotadas. Ninguna seleccion utiliza p ni seleccion diferencial entre coberturas.","",
 "## Reconstruccion bacteriana y ajuste respecto del flujo propuesto", "",
 "No se recibieron contribuciones estratificadas de rutas MetaCyc. Para no atribuir rutas completas a taxones sin respaldo, el Sankey bacteriano representa seis enzimas EC: celulasa 3.2.1.4, beta-glucosidasa 3.2.1.21, quitinasa 3.2.1.14, ureasa 3.5.1.5, fosfatasa alcalina 3.1.3.1 y arilsulfatasa 3.1.6.1. Sus nombres y reacciones se cotejaron con ENZYME/ExPASy. Son anotaciones de familias enzimaticas predichas; no actividades medidas ni pruebas de ciclos completos de C, N, P o S.","",
 "Para cada ASV retenido se multiplico su abundancia corregida por copias de 16S (seqtab_norm.tsv.gz, con la precision almacenada por PICRUSt2 2.5.2) por las copias EC predichas (EC_predicted.tsv.gz). La normalizacion se verifico contra conteos maestros / copias 16S. Las contribuciones sumadas por muestra reprodujeron las abundancias EC del servidor dentro de la tolerancia de redondeo establecida de 0,011 unidades. Los errores reales quedan en la auditoria S-T10. Se dividieron por la suma de todas las abundancias EC de la muestra y se agregaron por familia y parcela. El uso de las EC en el Sankey es un complemento: los contrastes globales conservan las 429 rutas MetaCyc.","",
 "## Reconstruccion fungica", "",
 "Cada ASV mantuvo su familia UNITE y su propio primary_lifestyle de FungalTraits. Se sumaron las lecturas por par familia-estilo; una familia puede contribuir a varios estilos por contener ASV distintos. La suma por estilo se verifico contra el perfil TODAS reconstruido. Familia desconocida se conserva como categoria visible. No se supone que todas las especies de una familia compartan el mismo estilo ni que taxonomia y asignacion funcional sean evidencias independientes.","",
 "## Pies de figura", "",
 "F1. Perfiles funcionales por parcela. Cada circulo representa una parcela y cada rombo la media de tres parcelas por cobertura. Bacterias: abundancia relativa de rutas MetaCyc respecto del total de rutas predichas; hongos: proporciones respecto de las lecturas con estilo de vida informativo, normalizadas dentro de cada submuestra antes de promediar. Paneles con denominadores propios. Los desplazamientos verticales solo separan puntos; no tienen significado cuantitativo. La seleccion es descriptiva y no implica significacion estadistica.","",
 "F2. Asociaciones descriptivas cobertura-familia-funcion. Panel bacteriano: contribuciones a seis EC; panel fungico: seis estilos de vida. Las medias de las contribuciones por cobertura se reescalan a 100% del conjunto seleccionado en cada reino. Se destacan las cinco familias identificadas de mayor contribucion global al conjunto; las restantes se agrupan en Otras familias, conservando separadamente Sin familia identificada. No se descartan flujos positivos. Los anchos no son comparables entre reinos ni representan tasas, interacciones o abundancia absoluta. Las familias agrupan conexiones; las bandas no son rutas causales. Las fracciones no anotadas se presentan en S-F1/S-F3.","",
 "F3. RDA de perfiles funcionales transformados mediante Hellinger frente a pH y BT. Se reutiliza la figura y los modelos ya calculados. El p global fungico se interpreta condicionado a la anotacion parcial y al diseno observacional; el contraste por cobertura presenta dispersion heterogenea. Los ejes no representan procesos medidos.","",
 "## Diversidad contribucional (S-F5)", "",
 "Se uso FuncDiv::alpha_div_contrib sobre contribuciones de familias identificadas por parcela y funcion. Se calcularon riqueza observada, Shannon en base 2 y dominancia de Berger-Parker; el numero efectivo de familias q=1 es 2^Shannon. Se verifico Shannon con una formula independiente. En bacterias la ponderacion corresponde a contribuciones EC predichas; en hongos a abundancias de familias dentro del estilo asignado. Se excluye Sin familia identificada para no tratar taxones desconocidos como una unica familia biologica, y se reporta la fraccion retenida por parcela y funcion (S-T9). No se usa el agrupamiento grafico Otras familias para estos calculos.","",
 "S-F5 es descriptiva exploratoria; no se realizaron nuevas pruebas individuales. La riqueza observada depende de deteccion, profundidad y cantidad de submuestras; no fue estandarizada por cobertura de muestreo. La incertidumbre de la prediccion y de la anotacion no desaparece al agregar por familia. No se interpreta esta diversidad como redundancia funcional, estabilidad o resiliencia demostradas, ni se compara numericamente como una escala equivalente entre reinos.","",
 "## Fuentes", "",
 "- PICRUSt2: https://github.com/picrust/picrust2/wiki/Frequently-Asked-Questions",
 "- FuncDiv: https://doi.org/10.1093/bioinformatics/btac809 ; https://github.com/gavinmdouglas/FuncDiv/wiki/Tutorial",
 "- Idea visual taxa-funcion: https://github.com/dhwanidesai/JarrVis . La implementacion local usa ggalluvial, no JarrVis.",
 "- Nombres EC y reacciones: https://enzyme.expasy.org/ ; enlaces individuales en S-T4.")
metodos <- gsub("S-F5","S-F6",metodos,fixed=TRUE)
metodos <- gsub("S-F1/S-F3","S-F3/S-F4",metodos,fixed=TRUE)
metodos <- sub("^F1\\.","S-F2.",metodos)
metodos <- sub("^F2\\.","S-F1.",metodos)
metodos[grepl("^F3\\.",metodos)] <- "La figura principal F3 mantiene la especificacion inicial pH+BT y sus estimaciones originales; solo se mejora la presentacion. La revision ampliada pH+CO+P se documenta como S-F7 en O2_funcional_revision_edafica_metodos.md."
metodos[grepl("^Se analizaron nueve",metodos)] <- "Se analizaron nueve parcelas (tres por cobertura), con 40 submuestras bacterianas y 42 fungicas. Se calcularon proporciones por submuestra y se promediaron dentro de cada parcela; los resumenes por cobertura dan igual peso a sus tres parcelas. Datos/ y las salidas originales del servidor permanecen sin cambios. Esta reconstruccion no recalcula contrastes; la revision del modelo edafico esta en 06g."
writeLines(metodos,file.path(s$base,"anexos/O2_funcional_contribuciones_metodos.md"))

er <- tab("edafico_resumen");el <- tab("edafico_LOO")
actual <- c("# Presentacion funcional y revision del modelo edafico", "",
 "## Decision editorial", "",
 "Principal: F1 mapa de calor; F2 ordenacion no restringida; F3 RDA exploratoria pH+BT. Cada figura presenta ambos reinos. T1 muestra calidad y alcance por cobertura; T2 resume pruebas y tamanos de efecto. Las figuras responden a preguntas diferentes (categorias, variacion global y relacion con suelo). Sankey y perfiles de puntos se conservan como anexos, porque sus detalles taxonomicos y su densidad visual distraen del resultado central.","",
 "## F1. Mapa de calor", "",
 "Se muestran doce rutas MetaCyc de mayor proporcion media entre nueve parcelas y diez estilos de vida FungalTraits de mayor media. Para la seleccion grafica bacteriana se excluyen nombres engineered, superpathway y plastidic, y se retiene una variante por nombre base (se eliminan sufijos numericos romanos y parentesis para detectar nombres equivalentes; no se suman variantes). Las 429 rutas y 22 estilos permanecen en los analisis globales. No se seleccionan categorias por p ni por diferencias entre coberturas. Codigos, nombres originales y criterio estan en S-T12a.","",
 "Pie F1. Perfiles funcionales por parcela. El color representa Z=(proporcion de la parcela - media de nueve parcelas)/desviacion estandar de nueve parcelas, calculado por categoria. Rojo indica valores superiores a la media de esa categoria; azul, inferiores. No representa significacion ni magnitudes comparables entre categorias. Entre corchetes se muestra la abundancia relativa media antes de estandarizar. El denominador bacteriano es el total de rutas predichas; el fungico, las lecturas con estilo informativo, normalizadas por submuestra antes del promedio por parcela. Las columnas mantienen el orden de cobertura y parcela; no se realiza agrupamiento jerarquico. La anotacion parcial, detallada en T1, limita el alcance a la fraccion descrita.","",
 "## F2. Ordenacion global", "",
 "Pie F2. PCA de los perfiles completos transformados mediante Hellinger; un punto por parcela. Bacterias a la izquierda, hongos a la derecha. Los porcentajes de los ejes corresponden a variacion total. Los R2 y p del subtitulo provienen de la prueba global por cobertura previamente ejecutada; no son pruebas de los ejes PCA. La prueba fungica por cobertura (p=0.025) coexiste con dispersion heterogenea (p=0.0034), por lo que no demuestra por si sola diferencias de centroides. En bacterias p=0.1929 y dispersion p=0.5346. El fuerte vinculo descriptivo PC1-NSTI bacteriano (rho=-0.9667) impide separar con estos datos la representacion de referencias de la senal biologica.","",
 "## F3. Especificacion inicial conservada", "",
 "Se conserva como principal el modelo inicial Hellinger ~ pH + BT para la pregunta sobre acidez y bases totales. Dos predictores no constituyen una insuficiencia por si mismos; nueve parcelas dejan seis grados de libertad residuales. El VIF es 3.212. Las estimaciones se reutilizaron, sin repetir permutaciones: hongos R2 ajustado=0.1846 y p=0.0209; bacterias R2 ajustado=0.0230 y p=0.3589. La asociacion global fungica no demuestra efectos causales, funciones medidas ni una contribucion independiente de cada variable. La heterogeneidad de dispersion limita ademas el contraste por cobertura.","",
 "Pie F3. RDA exploratoria de los perfiles funcionales frente a pH y bases totales. Coordenadas de sitios (WA) y vectores de predictores con escalado 2; las flechas reciben un multiplicador comun para legibilidad dentro de cada panel. Los porcentajes de los ejes se refieren a variacion TOTAL. La longitud de una flecha no expresa significacion. R2 ajustado y p global corresponden al modelo completo; nueve parcelas, tres por cobertura. Ambos predictores covarian con cobertura. La revision con CO y P se informa en S-F7 y S-T15.","",
 "## Revision ecologica ampliada (anexo S-F7)", "",
 "Se amplio la pregunta del modelo anterior pH+BT (acidez y bases) para representar acidez, reserva organica y disponibilidad de fosforo. Se eligieron pH, CO y log10(P disponible) por su significado ecologico y por las relaciones entre predictores del suelo, antes de ajustar sus respuestas funcionales. CO no equivale a carbono biodisponible. No hubo seleccion automatica ni busqueda del menor p. Se excluyeron BT por redundancia con pH (r=0.830) y arcilla porque la tabla disponible tiene un unico valor dentro de cada cobertura. La decision y las correlaciones se conservan en S-T13.","",
 "La RDA se ajusto a las matrices Hellinger completas de nueve parcelas con tres predictores continuos y cinco grados de libertad residuales. Se reportan R2, R2 ajustado, pseudo-F y p por 9999 permutaciones de parcelas, mas pruebas marginales exploratorias y VIF (1.14-1.23). No se permutan submuestras como unidades independientes. Las pruebas asumen intercambiabilidad de parcelas bajo la hipotesis nula; el diseno observacional y cualquier dependencia espacial no modelada limitan la inferencia. La transformacion es Hellinger y el metodo implementado es RDA (vegan::rda), no una dbRDA Bray-Curtis. Los predictores se centran en el ajuste; al ser efectos lineales, estandarizar su escala no cambia el subespacio restringido.","",
 "P tiene R2=0.9926 con cobertura: su asociacion no identifica un efecto de P independiente del uso del suelo. Se estudia la asociacion total con gradientes covariantes, sin condicionamiento por cobertura ni interpretacion causal. Tras conocer ambos resultados se decidio conservar la especificacion inicial pH+BT. Esta decision editorial no demuestra que ese modelo sea superior ni valida seleccionarlo por su menor p. La revision ampliada y sus resultados se conservan de forma explicita; todas las asociaciones se consideran exploratorias.","",
 "Pie S-F7. RDA exploratoria de los perfiles funcionales frente a pH, CO y log10(P). Se muestran coordenadas de sitios (WA) y vectores de predictores con escalado 2; las flechas reciben un multiplicador comun dentro de cada panel. Los dos ejes dibujados son una proyeccion de tres ejes restringidos y sus porcentajes se refieren a variacion TOTAL. La longitud de una flecha no expresa significacion. R2 ajustado y p global corresponden al modelo completo. Nueve parcelas, tres por cobertura.","",
 "## Resultados del modelo ampliado", "",
 sprintf("- %s: R2=%.4f; R2 ajustado=%.4f; F=%.4f; p=%.4f.",er$Marcador,er$R2,er$R2_ajustado,er$F,er$p_nominal),"",
 "La ampliacion ecologica no fortalecio la evidencia estadistica. Ninguno de los dos modelos alcanza p<0.05. Un R2 ajustado bacteriano negativo indica que la variacion explicada no supera la correccion por complejidad; no es varianza negativa ni evidencia de ausencia de relaciones. No se describe el resultado fungico como significativo ni como tendencia confirmada.","",
 sprintf("- Sensibilidad al excluir una parcela, %s: R2 ajustado de %.3f a %.3f.",unique(el$Marcador),sapply(unique(el$Marcador),function(m)min(el[Marcador==m,R2_ajustado])),sapply(unique(el$Marcador),function(m)max(el[Marcador==m,R2_ajustado]))),"",
 "Los modelos bacterianos son sensibles a parcelas individuales. Las exclusiones son un diagnostico y no se usan para eliminar parcelas ni escoger el resultado favorable. T2 conserva todos los resultados; los p son nominales y exploratorios.","",
 "## Tablas principales", "",
 "T1. Media y rango minimo-maximo entre tres parcelas por cobertura: NSTI ponderado bacteriano, porcentaje de lecturas retenidas en prediccion y porcentaje de lecturas con anotacion informativa FT y FG. Cada parcela pesa igual; el rango no es un intervalo de confianza. Alta retencion no equivale a alta exactitud. FT/FG son referencias distintas, no validaciones independientes.","",
 "T2. Prueba por cobertura, dispersion y RDA para ambos reinos, con n, numero de categorias, F, R2/R2 ajustado cuando corresponda y p nominal. No se ocultan resultados no significativos. Las inferencias de hongos se restringen al subconjunto anotado.","",
 "Documentacion oficial: https://vegandevs.github.io/vegan/reference/cca.html ; https://vegandevs.github.io/vegan/reference/goodness.cca.html .",
 "No se modifico la tesis en Word. Las figuras estan en PNG/PDF; los datos subyacentes, en TSV y RDS.")
writeLines(actual,file.path(s$base,"anexos/O2_funcional_revision_edafica_metodos.md"))

# Galeria local: los originales PNG/PDF permanecen en figuras/.
esc <- function(z) {z<-gsub("&","&amp;",z,fixed=TRUE); z<-gsub("<","&lt;",z,fixed=TRUE); z}
cards <- vapply(seq_len(nrow(fi)),function(i) sprintf('<section><h2>%s \\u00b7 %s</h2><p>%s \\u00b7 <a href="%s">PDF</a></p><a href="%s"><img src="%s" alt="%s"></a></section>',fi$Codigo[i],fi$Titulo[i],fi$Papel[i],sub(".png$",".pdf",fi$Archivo[i]),fi$Archivo[i],fi$Archivo[i],fi$Titulo[i]),character(1))
rows <- apply(as.data.frame(tt[,.(Codigo,Titulo,Archivo)]),1,function(z)sprintf('<tr><td>%s</td><td><a href="%s">%s</a></td></tr>',z[1],z[3],z[2]))
qc[,Texto:=ifelse(Indicador=="NSTI",sprintf("%.3f (%.3f-%.3f)",Media,Minimo,Maximo),ifelse(Indicador=="Retenidas_pct",sprintf("%.2f (%.2f-%.2f)",Media,Minimo,Maximo),sprintf("%.1f (%.1f-%.1f)",Media,Minimo,Maximo)))]
qwide<-dcast(qc,Cobertura~Indicador,value.var="Texto")
qrows<-apply(as.data.frame(qwide[,.(Cobertura,NSTI,Retenidas_pct,FT_pct,FG_pct)]),1,function(v)paste0("<tr>",paste0("<td>",v,"</td>",collapse=""),"</tr>"))
num<-function(v) ifelse(is.na(v),"\\u2014",sprintf("%.3f",v))
pr<-t[,.(Reino,Prueba,F=num(F),R2=num(R2),R2_ajustado=num(R2_ajustado),p=sprintf("%.4f",p_nominal))]
prows<-apply(as.data.frame(pr),1,function(v)paste0("<tr>",paste0("<td>",v,"</td>",collapse=""),"</tr>"))
tablas_html<-c('<section><h2>T1 \\u00b7 Calidad y alcance por cobertura</h2><p>Media (m\\u00ednimo-m\\u00e1ximo) de tres parcelas. FT: FungalTraits; FG: FUNGuild.</p><table><tr><th>Cobertura</th><th>NSTI</th><th>Lecturas retenidas, %</th><th>FT informativas, %</th><th>FG informativas, %</th></tr>',qrows,'</table><p>La alta retenci\\u00f3n bacteriana no demuestra exactitud. La fracci\\u00f3n anotada f\\u00fangica condiciona el mapa y los modelos.</p></section>',
 '<section><h2>T2 \\u00b7 Pruebas globales del bloque funcional</h2><p>Nueve parcelas. Modelo ed\\u00e1fico inicial pH + bases totales. Valores p nominales; interpretaci\\u00f3n exploratoria.</p><table><tr><th>Reino</th><th>Prueba</th><th>F</th><th>R\\u00b2</th><th>R\\u00b2 ajustado</th><th>p</th></tr>',prows,
 '</table><p>Hongos: el contraste por cobertura coexiste con dispersi\\u00f3n heterog\\u00e9nea. La RDA es significativa solo en hongos. El modelo ampliado pH + CO + P se conserva en S-F7 y S-T15: bacterias p = 0,7334; hongos p = 0,0954.</p></section>')
html <- c('<!doctype html><html lang="es"><meta charset="utf-8"><title>Objetivo 2 \\u00b7 Resultados funcionales</title>',
 '<style>body{font-family:Arial,sans-serif;max-width:1150px;margin:35px auto;padding:0 22px;color:#17313c;background:#f5f7f8}section{background:white;border:1px solid #dde3e6;padding:22px;margin:28px 0}img{width:100%;height:auto}h1{font-size:29px}h2{font-size:21px}p{line-height:1.6}td{padding:10px;border-bottom:1px solid #ddd}a{color:#006d83}table{width:100%;background:white}small{color:#52606a}</style>',
 '<h1>Objetivo 2 \\u00b7 Potencial funcional y estilos de vida</h1><p>Nueve parcelas \\u00b7 Tres coberturas \\u00b7 Bacterias y hongos</p>',
 '<p>Numeraci\\u00f3n interna para revisi\\u00f3n. Los paneles bacterianos de perfiles/RDA usan MetaCyc; el Sankey y la diversidad de contribuyentes usan seis enzimas EC. Los hongos usan asignaciones de FungalTraits. No se representan funciones medidas.</p>',
 '<p><a href="anexos/O2_funcional_INDICE.md">\\u00cdndice completo</a> \\u00b7 <a href="anexos/O2_funcional_revision_edafica_metodos.md">M\\u00e9todos y pies principales</a> \\u00b7 <a href="tablas/O2_funcional_tabla_principal.tsv">Tabla estad\\u00edstica (TSV)</a></p>',
 '<h2>Figuras principales</h2><p>Mapa de calor: qu\\u00e9 categor\\u00edas var\\u00edan. Ordenaci\\u00f3n: c\\u00f3mo var\\u00edan los perfiles completos. RDA: asociaci\\u00f3n con acidez y bases. Cada figura conserva ambos reinos.</p>',cards[1:3],tablas_html,
 '<details><summary><strong>Ver figuras de anexos</strong>: Sankey, perfiles y diagn\\u00f3sticos</summary>',cards[-(1:3)],'</details>',
 '<h2>Tablas y anexos</h2><table>',rows,'</table>',
 if(file.exists(file.path(s$base,"O2_Mantel_GALERIA.html"))) '<section><h2>Otro resultado principal del objetivo 2: Mantel</h2><p>Comunidades bacterianas y f\\u00fangicas frente a diferencias de los 13 atributos qu\\u00edmicos, sin textura. Corresponde al bloque comunitario, no a funciones predichas.</p><p><a href="O2_Mantel_GALERIA.html">Abrir Mantel: figura, tabla y anexos</a></p><img src="figuras/Figura_O2_Mantel_suelo_comunidades.png" alt="Mantel comunidades y suelo"></section>' else character(),
 '<p>Datos maestros y resultados del servidor conservados. No se ha modificado la tesis en Word.</p></html>')
writeLines(enc2utf8(html),file.path(s$base,"O2_funcional_GALERIA.html"),useBytes=TRUE)
message("Indice funcional, galeria local y tabla principal organizados.")
