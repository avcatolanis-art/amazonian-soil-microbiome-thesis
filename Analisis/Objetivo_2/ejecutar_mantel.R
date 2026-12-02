# Ejecutar desde la raiz de Tesis_maestria; no corre otros analisis.
for(script in c("07_mantel_suelo_comunidades.R","07b_presentar_mantel.R")) {
 sys.source(file.path("Analisis/Objetivo_2/R",script),envir=new.env(parent=globalenv()))
}
