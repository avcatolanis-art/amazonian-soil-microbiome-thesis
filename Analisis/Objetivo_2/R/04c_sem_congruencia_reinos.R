# Sensibilidad del eje compuesto: misma escala y direccion para ambos reinos.
source("Analisis/00_comun/setup.R")
requerir_paquetes("data.table")
salida <- crear_salida("Objetivo_2")
VARIANTE_O2 <- Sys.getenv("O2_VARIANTE", "")
SUFIJO_O2 <- if (nzchar(VARIANTE_O2)) paste0("_", VARIANTE_O2) else ""
nombre_o2 <- function(x) paste0(x, SUFIJO_O2)
d <- read.delim(file.path(salida$tablas, paste0(nombre_o2("O2_SEM_conjunto_datos"), ".tsv")))
stopifnot(nrow(d) == 9L, !anyDuplicated(d$ParcelaUID),
          all(is.finite(as.matrix(d[, 3:6]))))
modelos <- list()
tablas <- list()
loo <- list()
for (marcador in c("ITS2", "16S")) {
  respuesta <- paste0("Proyeccion_", marcador)
  f <- reformulate("Gradiente_edafico", respuesta)
  m <- lm(f, d)
  modelos[[marcador]] <- m
  cf <- coef(summary(m))["Gradiente_edafico", ]
  ci <- confint(m)["Gradiente_edafico", ]
  tablas[[marcador]] <- data.frame(
    Marcador = marcador, n_parcelas = nrow(d),
    b = unname(cf[1]), EE = unname(cf[2]),
    IC95_inf = ci[1], IC95_sup = ci[2],
    beta_estandarizado = unname(cf[1]) * sd(d$Gradiente_edafico) / sd(d[[respuesta]]),
    t = unname(cf[3]), gl = df.residual(m), p = unname(cf[4]),
    R2 = summary(m)$r.squared, R2_ajustado = summary(m)$adj.r.squared
  )
  loo[[marcador]] <- data.frame(
    Marcador = marcador, Parcela_excluida = d$ParcelaUID,
    b = vapply(seq_len(nrow(d)), function(i)
      unname(coef(lm(f, d[-i, ]))["Gradiente_edafico"]), numeric(1))
  )
}
tabla <- data.table::rbindlist(tablas)
tabla_loo <- data.table::rbindlist(loo)
# Comparacion pareada: ambas respuestas proceden de las mismas nueve parcelas.
d$Diferencia <- d$Proyeccion_ITS2 - d$Proyeccion_16S
md <- lm(Diferencia ~ Gradiente_edafico, d)
cf <- coef(summary(md))["Gradiente_edafico", ]
ci <- confint(md)["Gradiente_edafico", ]
dif <- data.frame(Contraste = "Pendiente ITS2 menos pendiente 16S",
  Diferencia_b = unname(cf[1]), IC95_inf = ci[1], IC95_sup = ci[2],
  p = unname(cf[4]), gl = df.residual(md))
guardar_tabla(tabla, nombre_o2("O2_S_SEM_congruencia_reinos"), "Objetivo_2")
guardar_tabla(tabla_loo, nombre_o2("O2_S_SEM_congruencia_reinos_LOO"), "Objetivo_2")
guardar_tabla(dif, nombre_o2("O2_S_SEM_diferencia_pendientes_pareada"), "Objetivo_2")
saveRDS(list(modelos = modelos, diferencia_pareada = md, tabla = tabla,
  loo = tabla_loo), file.path(salida$objetos,
                              paste0(nombre_o2("O2_SEM_congruencia_reinos"), ".rds")))
print(tabla)
print(dif)
print(tabla_loo[, .(b_min = min(b), b_max = max(b)), by = Marcador])
