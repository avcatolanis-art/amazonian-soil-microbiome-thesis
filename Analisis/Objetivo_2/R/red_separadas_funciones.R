# TestNet 1.0: unica modificacion, estratificar permutaciones por tamano de parcela.
# El resto del estimador, pruebas y parada secuencial es el del paquete instalado.
testnet_parcelas <- function() {
  if (!requireNamespace("TestNet", quietly=TRUE)) stop("Instale TestNet 1.0 desde CRAN.")
  if (as.character(utils::packageVersion("TestNet")) != "1.0")
    stop("La adaptacion se verifico con TestNet 1.0; revise antes de usar otra version.")
  fn <- TestNet::TestNet
  cambios <- 0L
  reemplazar <- function(x) {
    if (is.call(x) && identical(x[[1]], quote(permute::shuffleSet)) &&
        length(x)==4L && identical(x[[4]],quote(CTRL))) {
      cambios <<- cambios + 1L
      return(quote(generar_perms_grupos(cluster.id,ttl)))
    }
    if (is.call(x)) for (i in seq_along(x)) {
      if (identical(x[[i]], quote(expr=))) next
      x[[i]] <- reemplazar(x[[i]])
    }
    x
  }
  body(fn) <- reemplazar(body(fn))
  stopifnot(cambios == 1L)
  entorno <- new.env(parent=environment(fn))
  entorno$generar_perms_grupos <- generar_perms_grupos
  environment(fn) <- entorno
  fn
}

generar_perms_grupos <- function(grupo,B) {
  bloques <- split(seq_along(grupo),grupo)
  estratos <- split(names(bloques),lengths(bloques))
  ans <- matrix(0L,B,length(grupo))
  for (k in seq_len(B)) {
    p <- seq_along(grupo)
    for (ss in estratos) {
      fuente <- ss[sample.int(length(ss))]
      for (j in seq_along(ss)) {
        ii <- bloques[[fuente[j]]]
        p[bloques[[ss[j]]]] <- ii[sample.int(length(ii))]
      }
    }
    ans[k,] <- p
  }
  ans
}

verificar_permutaciones_separadas <- function(grupo) {
  tam <- table(grupo)
  set.seed(42)
  p <- generar_perms_grupos(grupo,100L)
  for (k in seq_len(nrow(p))) {
    stopifnot(identical(sort(as.integer(p[k,])),seq_along(grupo)))
    for (g in unique(grupo)) {
      origen <- unique(grupo[p[k,grupo==g]])
      stopifnot(length(origen)==1,unname(tam[origen])==unname(tam[g]))
    }
  }
  invisible(TRUE)
}

extraer_testnet <- function(r, cuentas) {
  ii <- which(lower.tri(r$p.omni),arr.ind=TRUE)
  clr <- log(cuentas+0.5); clr <- clr-rowMeans(clr)
  for (j in seq_len(ncol(clr))) {
    cero <- cuentas[,j]==0
    if (any(cero)) clr[cero,j] <- mean(clr[cero,j])
  }
  rho <- stats::cor(clr)
  a <- data.table::data.table(
    Taxon_1=colnames(cuentas)[ii[,1]],Taxon_2=colnames(cuentas)[ii[,2]],
    r_descriptivo=rho[ii],p_lineal=r$p.linear[ii],p_distancia=r$p.nonlinear[ii],
    p_omnibus=r$p.omni[ii],q_omnibus=r$q.omni[ii],
    Componente_menor_p=r$which.pmin[ii])
  stopifnot(nrow(a)==choose(ncol(cuentas),2),all(is.finite(a$p_omnibus)),
            all(a$p_omnibus>=0 & a$p_omnibus<=1))
  data.table::setorder(a,q_omnibus,p_omnibus)
  a
}

ejecutar_separada <- function(entrada, B, semilla) {
  verificar_permutaciones_separadas(entrada$grupo)
  fn <- testnet_parcelas()
  r <- fn(otu.tab=entrada$cuentas,clustered.data=TRUE,cluster.id=entrada$grupo,
    fdr.nominal=0.1,n.perm.max=B,seed=semilla,verbose=FALSE)
  list(testnet=r,asociaciones=extraer_testnet(r,entrada$cuentas))
}
