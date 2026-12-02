# Instala solo las dependencias necesarias para el objetivo 1.
repositorio <- Sys.getenv("CRAN_REPO", "https://cloud.r-project.org")
paquetes <- c(
  "data.table", "ggplot2", "iNEXT", "vegan", "patchwork", "scales", "permute"
)
instalados <- rownames(installed.packages())
faltantes <- setdiff(paquetes, instalados)
if (length(faltantes)) {
  install.packages(
    faltantes, repos = repositorio,
    dependencies = c("Depends", "Imports", "LinkingTo")
  )
} else {
  message("Todos los paquetes necesarios ya estan instalados.")
}

estado <- vapply(paquetes, requireNamespace, logical(1), quietly = TRUE)
print(data.frame(Paquete = paquetes, Disponible = estado), row.names = FALSE)
if (!all(estado)) stop("No fue posible instalar todas las dependencias.")
