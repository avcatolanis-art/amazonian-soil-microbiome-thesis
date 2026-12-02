source(file.path("Analisis", "Objetivo_3", "R", "00_funciones.R"))
mensaje_inicio("Objetivo 3 | IndVal exacto y estabilidad LOO")

base <- readRDS(file.path(SALIDA$objetos, "O3_base_matrices.rds"))
grupo <- base$meta_parcela$Cobertura

bloques <- list(
  ITS2_genero = list(x = base$ITS2$parcela, tipo = "Taxonomico"),
  `16S_genero` = list(x = base$`16S`$parcela, tipo = "Taxonomico"),
  FAPROTAX = list(x = base$funciones$FAPROTAX, tipo = "Funcional"),
  FungalTraits = list(x = base$funciones$FungalTraits, tipo = "Funcional")
)

resultados <- lapply(names(bloques), function(nombre) {
  message("Analizando ", nombre, "...")
  analizar_bloque_indval(bloques[[nombre]]$x, grupo, nombre, bloques[[nombre]]$tipo)
})
names(resultados) <- names(bloques)

tabla <- data.table::rbindlist(lapply(resultados, `[[`, "resumen"), fill = TRUE)
detalle_loo <- data.table::rbindlist(lapply(names(resultados), function(nm) {
  z <- data.table::copy(resultados[[nm]]$loo)
  z[, Bloque := nm]
  z
}), fill = TRUE)

orden_respaldo <- c("Alto respaldo", "Candidato local", "Senal exploratoria", "Sin respaldo suficiente")
tabla[, Respaldo := factor(Respaldo, levels = orden_respaldo)]
data.table::setorder(tabla, Tipo, Bloque, Respaldo, p_exacto, -IndVal)

guardar_tabla(tabla, "O3_indval_estabilidad_completo", "Objetivo_3")
guardar_tabla(tabla[Respaldo != "Sin respaldo suficiente"],
              "O3_candidatos_indval", "Objetivo_3")
guardar_tabla(detalle_loo, "O3_indval_LOO_detalle", "Objetivo_3")
saveRDS(list(resultados = resultados, tabla = tabla, detalle_loo = detalle_loo),
        file.path(SALIDA$objetos, "O3_indval_estabilidad.rds"))

message("Candidatos por nivel de respaldo:")
print(tabla[, .N, by = .(Bloque, Respaldo)][order(Bloque, Respaldo)])
