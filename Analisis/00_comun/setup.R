# Configuracion compartida de los analisis de la tesis.
# Abrir Tesis_maestria.Rproj antes de ejecutar los scripts.

options(stringsAsFactors = FALSE, scipen = 999)
Sys.setenv(TZ = "America/Bogota")

encontrar_raiz <- function(inicio = getwd()) {
  actual <- normalizePath(inicio, winslash = "/", mustWork = TRUE)
  for (i in seq_len(8)) {
    if (file.exists(file.path(actual, "Datos", "README.md"))) return(actual)
    padre <- dirname(actual)
    if (identical(padre, actual)) break
    actual <- padre
  }
  stop("No se encontro la raiz Tesis_maestria. Abra Tesis_maestria.Rproj.")
}

RAIZ <- encontrar_raiz()
RUTAS <- list(
  raiz = RAIZ,
  datos = file.path(RAIZ, "Datos"),
  analisis = file.path(RAIZ, "Analisis"),
  objetivo_1 = file.path(RAIZ, "Analisis", "Objetivo_1")
)

SEMILLA <- 42L
set.seed(SEMILLA)
FUENTE_TESIS <- Sys.getenv("TESIS_FUENTE", "sans")

PALETA_COBERTURA <- c(
  Bosque = "#009E73",
  Cacao = "#D55E00",
  Caucho = "#0072B2"
)

crear_salida <- function(objetivo = "Objetivo_1") {
  base <- file.path(RUTAS$analisis, objetivo, "resultados")
  dirs <- file.path(base, c("figuras", "tablas", "objetos"))
  invisible(lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))
  list(base = base, figuras = dirs[1], tablas = dirs[2], objetos = dirs[3])
}

SALIDA <- crear_salida("Objetivo_1")

guardar_figura <- function(grafico, nombre, ancho = 18, alto = 12,
                           dpi = 300, objetivo = "Objetivo_1") {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Falta instalar ggplot2.")
  }
  salida <- crear_salida(objetivo)$figuras
  ggplot2::ggsave(
    filename = file.path(salida, paste0(nombre, ".png")),
    plot = grafico, width = ancho, height = alto, units = "cm",
    dpi = dpi, bg = "white"
  )
  ggplot2::ggsave(
    filename = file.path(salida, paste0(nombre, ".pdf")),
    plot = grafico, width = ancho, height = alto, units = "cm",
    device = if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf,
    bg = "white"
  )
  invisible(file.path(salida, paste0(nombre, c(".png", ".pdf"))))
}

guardar_tabla <- function(x, nombre, objetivo = "Objetivo_1") {
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("Falta instalar data.table.")
  }
  archivo <- file.path(crear_salida(objetivo)$tablas, paste0(nombre, ".tsv"))
  data.table::fwrite(x, archivo, sep = "\t", na = "NA", quote = FALSE)
  invisible(archivo)
}

tema_tesis <- function(base_size = 10) {
  ggplot2::theme_bw(base_size = base_size, base_family = FUENTE_TESIS) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(colour = "#E6E6E6", linewidth = 0.25),
      strip.background = ggplot2::element_rect(fill = "white", colour = "black"),
      strip.text = ggplot2::element_text(face = "bold"),
      legend.position = "bottom",
      legend.title = ggplot2::element_blank(),
      axis.title = ggplot2::element_text(colour = "black"),
      axis.text = ggplot2::element_text(colour = "black")
    )
}

requerir_paquetes <- function(paquetes) {
  faltantes <- paquetes[!vapply(paquetes, requireNamespace, logical(1), quietly = TRUE)]
  if (length(faltantes)) {
    stop("Faltan paquetes de R: ", paste(faltantes, collapse = ", "))
  }
}

# Las 1.680 asignaciones posibles de tres parcelas a cada cobertura.
asignaciones_3x3 <- function(n = 9L,
                             niveles = c("Bosque", "Cacao", "Caucho")) {
  if (n != 9L) stop("Esta funcion esta definida para nueve parcelas.")
  salida <- vector("list", choose(9, 3) * choose(6, 3))
  k <- 1L
  for (g1 in combn(seq_len(n), 3, simplify = FALSE)) {
    restantes <- setdiff(seq_len(n), g1)
    for (g2 in combn(restantes, 3, simplify = FALSE)) {
      z <- rep(niveles[3], n)
      z[g1] <- niveles[1]
      z[g2] <- niveles[2]
      salida[[k]] <- z
      k <- k + 1L
    }
  }
  do.call(rbind, salida)
}

estadistico_f <- function(y, grupo) {
  grupo <- factor(grupo)
  medias <- tapply(y, grupo, mean)
  n_grupo <- table(grupo)
  media_total <- mean(y)
  ss_entre <- sum(as.numeric(n_grupo) * (medias - media_total)^2)
  residuos <- y - medias[as.character(grupo)]
  ss_dentro <- sum(residuos^2)
  gl_entre <- nlevels(grupo) - 1L
  gl_dentro <- length(y) - nlevels(grupo)
  if (ss_dentro <= .Machine$double.eps) return(Inf)
  unname((ss_entre / gl_entre) / (ss_dentro / gl_dentro))
}

prueba_f_exacta <- function(y, grupo) {
  ok <- is.finite(y) & !is.na(grupo)
  y <- y[ok]
  grupo <- droplevels(factor(grupo[ok], levels = c("Bosque", "Cacao", "Caucho")))
  if (length(y) != 9L || any(table(grupo) != 3L)) {
    stop("La prueba exacta requiere nueve parcelas y tres por cobertura.")
  }
  perms <- asignaciones_3x3()
  f_obs <- estadistico_f(y, grupo)
  f_perm <- apply(perms, 1, function(g) estadistico_f(y, g))
  ss_total <- sum((y - mean(y))^2)
  medias <- tapply(y, grupo, mean)
  ss_entre <- sum(as.numeric(table(grupo)) * (medias - mean(y))^2)
  r2 <- unname(ss_entre / ss_total)
  list(
    F = f_obs,
    R2 = r2,
    p = sum(f_perm >= f_obs - sqrt(.Machine$double.eps)) / nrow(perms),
    n_asignaciones = nrow(perms)
  )
}

mensaje_inicio <- function(nombre) {
  message("\n--- ", nombre, " ---")
  message("Inicio: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
}
