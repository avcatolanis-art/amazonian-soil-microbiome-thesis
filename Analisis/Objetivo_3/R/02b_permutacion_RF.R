Sys.setenv(O3_DEFINIR_SOLO = "1")
source(file.path("Analisis", "Objetivo_3", "R", "02_random_forest_shap.R"))
Sys.unsetenv("O3_DEFINIR_SOLO")
mensaje_inicio("Objetivo 3 | prueba de permutacion del clasificador")

n_perm <- as.integer(Sys.getenv("O3_N_PERM", "499"))
arboles_perm <- 1000L
grupo_obs <- as.character(base$meta_parcela$Cobertura)
names(grupo_obs) <- base$meta_parcela$ParcelaUID

asignaciones <- asignaciones_3x3()
es_observada <- apply(asignaciones, 1, function(z) all(z == grupo_obs))
asignaciones_nulas <- asignaciones[!es_observada, , drop = FALSE]
set.seed(SEMILLA + 3000L)
if (n_perm < nrow(asignaciones_nulas)) {
  asignaciones_nulas <- asignaciones_nulas[sample.int(nrow(asignaciones_nulas), n_perm), , drop = FALSE]
} else {
  n_perm <- nrow(asignaciones_nulas)
}

probar_marcador <- function(datos, marcador, semilla_base) {
  message("Referencia con ", arboles_perm, " arboles: ", marcador)
  obs <- validacion_lopo(datos, grupo_obs, marcador, arboles = arboles_perm,
                         calcular_shap = FALSE, semilla_base = semilla_base)$metricas
  nulo <- vector("list", n_perm)
  for (i in seq_len(n_perm)) {
    etiquetas <- asignaciones_nulas[i, ]
    names(etiquetas) <- base$meta_parcela$ParcelaUID
    ajuste <- validacion_lopo(
      datos, etiquetas, marcador, arboles = arboles_perm,
      calcular_shap = FALSE, semilla_base = semilla_base
    )$metricas
    nulo[[i]] <- data.table::data.table(
      Marcador = marcador,
      Permutacion = i,
      Exactitud = ajuste$exactitud,
      Brier_multiclase = ajuste$brier_multiclase
    )
    if (i %% 25L == 0L) message(marcador, ": ", i, "/", n_perm)
  }
  nulo <- data.table::rbindlist(nulo)
  resumen <- data.table::data.table(
    Marcador = marcador,
    Permutaciones = n_perm,
    Arboles_por_bosque = arboles_perm,
    Exactitud_observada = obs$exactitud,
    Exactitud_nula_media = mean(nulo$Exactitud),
    p_permutacion_exactitud = (1 + sum(nulo$Exactitud >= obs$exactitud)) / (n_perm + 1),
    Brier_observado = obs$brier_multiclase,
    Brier_nulo_medio = mean(nulo$Brier_multiclase),
    p_permutacion_Brier = (1 + sum(nulo$Brier_multiclase <= obs$brier_multiclase)) / (n_perm + 1)
  )
  list(resumen = resumen, nulo = nulo)
}

perm_ITS2 <- probar_marcador(base$ITS2, "ITS2", SEMILLA)
perm_16S <- probar_marcador(base$`16S`, "16S", SEMILLA + 100L)
resumen <- data.table::rbindlist(list(perm_ITS2$resumen, perm_16S$resumen))
nulo <- data.table::rbindlist(list(perm_ITS2$nulo, perm_16S$nulo))

guardar_tabla(resumen, "O3_RF_prueba_permutacion", "Objetivo_3")
guardar_tabla(nulo, "O3_RF_distribucion_nula", "Objetivo_3")
saveRDS(list(resumen = resumen, nulo = nulo),
        file.path(SALIDA$objetos, "O3_RF_permutacion.rds"))
print(resumen)
