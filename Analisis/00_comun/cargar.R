# Carga y valida los datos maestros. Este archivo nunca escribe en Datos/.

requerir_paquetes(c("data.table"))

cargar_matriz_conteos <- function(archivo) {
  x <- data.table::fread(archivo, sep = "\t", check.names = FALSE)
  ids <- x[[1]]
  if (anyDuplicated(ids)) stop("Hay IDs moleculares duplicados en ", archivo)
  m <- as.matrix(x[, -1, with = FALSE])
  storage.mode(m) <- "numeric"
  rownames(m) <- ids
  m <- t(m)
  if (any(!is.finite(m)) || any(m < 0) || any(m != floor(m))) {
    stop("La matriz no contiene exclusivamente conteos enteros no negativos: ", archivo)
  }
  m
}

normalizar_cobertura <- function(x) {
  y <- trimws(tolower(x))
  salida <- ifelse(grepl("bosque", y), "Bosque",
                   ifelse(grepl("cacao", y), "Cacao",
                          ifelse(grepl("caucho", y), "Caucho", NA_character_)))
  factor(salida, levels = c("Bosque", "Cacao", "Caucho"))
}

archivo_meta <- file.path(RUTAS$datos, "00_metadata", "metadata_tesis.tsv")
archivo_suelos <- file.path(RUTAS$datos, "00_metadata", "fisicoquimicos_parcela.tsv")
archivo_its <- file.path(RUTAS$datos, "01_ITS2", "ASV_table_tesis.tsv")
archivo_16s <- file.path(RUTAS$datos, "02_16S", "ASV_table_tesis.tsv")

metadata <- data.table::fread(archivo_meta, sep = "\t", check.names = FALSE)
metadata[, Cobertura := normalizar_cobertura(Cobertura)]

conteos_ITS2 <- cargar_matriz_conteos(archivo_its)
conteos_16S <- cargar_matriz_conteos(archivo_16s)

preparar_meta_marcador <- function(matriz, marcador) {
  idx <- match(rownames(matriz), metadata$SampleID)
  if (anyNA(idx)) stop("Hay muestras de ", marcador, " sin metadata.")
  x <- metadata[idx]
  if (!identical(as.character(x$SampleID), rownames(matriz))) {
    stop("Fallo al alinear metadata y matriz de ", marcador, ".")
  }
  if (anyNA(x$Cobertura) || anyNA(x$ParcelaUID)) {
    stop("Cobertura o parcela ausente en ", marcador, ".")
  }
  x
}

meta_ITS2 <- preparar_meta_marcador(conteos_ITS2, "ITS2")
meta_16S <- preparar_meta_marcador(conteos_16S, "16S")

suelos <- data.table::fread(archivo_suelos, sep = "\t", check.names = FALSE)
data.table::setnames(suelos, "Parcela UID", "ParcelaUID")
suelos[, Cobertura := normalizar_cobertura(Origen)]
suelos <- suelos[order(Cobertura, ParcelaUID)]
if (nrow(suelos) != 9L || any(table(suelos$Cobertura) != 3L)) {
  stop("La tabla de suelos no conserva tres parcelas por cobertura.")
}

cargar_taxonomia <- function(marcador = c("ITS2", "16S")) {
  marcador <- match.arg(marcador)
  archivo <- if (marcador == "ITS2") {
    file.path(RUTAS$datos, "01_ITS2", "ASV_tax_tesis_UNITE.tsv")
  } else {
    file.path(RUTAS$datos, "02_16S", "ASV_tax_tesis_SILVA.tsv")
  }
  tax <- data.table::fread(archivo, sep = "\t", check.names = FALSE)
  matriz <- if (marcador == "ITS2") conteos_ITS2 else conteos_16S
  idx <- match(colnames(matriz), tax$ASV_ID)
  if (anyNA(idx)) stop("Taxonomia incompleta para ", marcador, ".")
  tax[idx]
}

message(
  "Datos cargados: ITS2 ", nrow(conteos_ITS2), " submuestras x ",
  ncol(conteos_ITS2), " unidades; 16S ", nrow(conteos_16S),
  " x ", ncol(conteos_16S), "; suelos: ", nrow(suelos), " parcelas."
)

