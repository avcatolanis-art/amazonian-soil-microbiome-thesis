source("Analisis/00_comun/setup.R")
source("Analisis/00_comun/cargar.R")

requerir_paquetes(c("data.table", "vegan", "ggplot2"))
SALIDA_O2 <- crear_salida("Objetivo_2")
dir.create(file.path(SALIDA_O2$base, "anexos"), recursive = TRUE, showWarnings = FALSE)

archivo_beta <- file.path(RUTAS$analisis, "Objetivo_1", "resultados", "objetos",
                          "O1_beta_resultados.rds")
if (!file.exists(archivo_beta)) stop("No existe O1_beta_resultados.rds.")
beta_o1 <- readRDS(archivo_beta)

ids_pareados <- intersect(rownames(conteos_ITS2), rownames(conteos_16S))
mapa_pareado <- merge(
  data.table::as.data.table(meta_ITS2)[SampleID %in% ids_pareados,
    .(SampleID, ParcelaUID, Cobertura)],
  data.table::data.table(SampleID = ids_pareados), by = "SampleID"
)
data.table::setorder(mapa_pareado, ParcelaUID, SampleID)

inventario <- data.table::rbindlist(list(
  data.table::data.table(
    Bloque = "Comunidad-suelo", Unidad = "Parcela", n = 9L,
    Insumo = "Distancias Hellinger medias de 1.000 rarefacciones (Objetivo 1)",
    Estado = "Disponible"
  ),
  data.table::data.table(
    Bloque = "Concordancia ITS2-16S", Unidad = "Parcela", n = 9L,
    Insumo = "PCoA Hellinger de ambos marcadores", Estado = "Disponible"
  ),
  data.table::data.table(
    Bloque = "Red interreino", Unidad = "Submuestra emparejada, agrupada en parcela",
    n = nrow(mapa_pareado), Insumo = "Conteos depurados ITS2 y 16S",
    Estado = "Disponible"
  ),
  data.table::data.table(
    Bloque = "SEM exploratorio", Unidad = "Parcela", n = 9L,
    Insumo = "CO, cobertura y PCoA1 Hellinger", Estado = "Disponible"
  ),
  data.table::data.table(
    Bloque = "Funciones bacterianas", Unidad = "Parcela", n = 9L,
    Insumo = "Salidas PICRUSt2 y NSTI",
    Estado = if (file.exists(file.path(SALIDA_O2$base,"funcionales/perfiles_parcela/perfil_MetaCyc_parcela.tsv"))) "Importado: consultar auditoria funcional" else "Pendiente: salidas ausentes"
  ),
  data.table::data.table(
    Bloque = "Gremios fungicos", Unidad = "Parcela", n = 9L,
    Insumo = "FungalTraits/FUNGuild y cobertura de anotacion",
    Estado = if (file.exists(file.path(SALIDA_O2$base,"funcionales/hongos_traits/anotacion_por_ASV.tsv"))) "Importado: consultar auditoria funcional" else "Pendiente: salidas ausentes"
  )
), fill = TRUE)

guardar_tabla(inventario, "O2_inventario_insumos", "Objetivo_2")
guardar_tabla(mapa_pareado, "O2_mapa_submuestras_pareadas", "Objetivo_2")

base_o2 <- list(
  distancias = lapply(beta_o1$principal, `[[`, "dist"),
  pcoa = data.table::as.data.table(beta_o1$pcoa),
  suelos = data.table::copy(suelos),
  mapa_pareado = mapa_pareado,
  parametros = list(semilla = SEMILLA, rarefacciones_o1 = 1000L)
)
saveRDS(base_o2, file.path(SALIDA_O2$objetos, "O2_base_analitica.rds"))
message("Base comun del Objetivo 2 preparada.")
