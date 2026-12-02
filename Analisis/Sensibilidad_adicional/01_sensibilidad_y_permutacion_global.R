# ==============================================================================
# Analisis/Sensibilidad_adicional/01_sensibilidad_y_permutacion_global.R
# Verificaciones metodologicas adicionales y prueba global exacta de candidatos
# Ejecutar desde la raiz del proyecto (donde reside Tesis_maestria.Rproj)
# ==============================================================================

source(file.path("Analisis", "00_comun", "setup.R"))
source(file.path("Analisis", "00_comun", "cargar.R"))
source(file.path("Analisis", "Objetivo_3", "R", "00_funciones.R"))
suppressPackageStartupMessages(library(vegan))

# ------------------------------------------------------------------------------
# 1. Prueba global exacta por permutacion del flujo completo de candidatos LOPO
#    (1.680 asignaciones posibles de 9 parcelas a 3 coberturas balanceadas)
# ------------------------------------------------------------------------------
base_o3 <- readRDS(file.path("Analisis", "Objetivo_3", "resultados", "objetos", "O3_base_matrices.rds"))
grupo_obs <- droplevels(factor(base_o3$meta_parcela$Cobertura))
niveles <- levels(grupo_obs)
asignaciones <- asignaciones_con_conteos(grupo_obs)

x_its <- filtrar_prevalencia(base_o3$ITS2$parcela, minimo = 2L)
x_16s <- filtrar_prevalencia(base_o3$`16S`$parcela, minimo = 2L)

evaluar_global_bloque <- function(x, asignaciones, niveles, grupo_obs) {
  n_perm <- nrow(asignaciones)
  p <- ncol(x)
  iv_mat <- matrix(0, nrow = n_perm, ncol = p)
  cob_mat <- matrix(0L, nrow = n_perm, ncol = p)
  fid_mat <- matrix(0, nrow = n_perm, ncol = p)
  x_pos <- (x > 0) * 1.0

  for (r in seq_len(n_perm)) {
    g <- factor(asignaciones[r, ], levels = niveles)
    medias <- vapply(niveles, function(lv) colMeans(x[g == lv, , drop = FALSE]), numeric(p))
    fidel <- vapply(niveles, function(lv) colMeans(x_pos[g == lv, , drop = FALSE]), numeric(p))
    espec <- medias / rowSums(medias)
    espec[!is.finite(espec)] <- 0
    iv <- sqrt(espec * fidel)
    mejor <- max.col(iv, ties.method = "first")
    idx <- cbind(seq_len(p), mejor)
    iv_mat[r, ] <- iv[idx]
    cob_mat[r, ] <- mejor
    fid_mat[r, ] <- fidel[idx]
  }

  eps <- sqrt(.Machine$double.eps)
  p_mat <- matrix(0, nrow = n_perm, ncol = p)
  for (j in seq_len(p)) {
    v <- iv_mat[, j]
    v_sorted <- sort(v)
    p_mat[, j] <- (n_perm - findInterval(v - eps, v_sorted, left.open = TRUE)) / n_perm
  }

  cand_local <- integer(n_perm)
  for (r in seq_len(n_perm)) {
    pre_ok <- which(p_mat[r, ] <= 0.05 & iv_mat[r, ] >= 0.60 & fid_mat[r, ] >= (2 / 3))
    if (!length(pre_ok)) next
    g <- factor(asignaciones[r, ], levels = niveles)
    x_sub <- x[, pre_ok, drop = FALSE]
    x_pos_sub <- x_pos[, pre_ok, drop = FALSE]
    p_sub <- length(pre_ok)
    ref_cob <- cob_mat[r, pre_ok]
    conc <- integer(p_sub)
    for (i in seq_len(nrow(x))) {
      gi <- g[-i]
      xi <- x_sub[-i, , drop = FALSE]
      xpi <- x_pos_sub[-i, , drop = FALSE]
      med_i <- vapply(niveles, function(lv) colMeans(xi[gi == lv, , drop = FALSE]), numeric(p_sub))
      fid_i <- vapply(niveles, function(lv) colMeans(xpi[gi == lv, , drop = FALSE]), numeric(p_sub))
      if (p_sub == 1L) {
        med_i <- matrix(med_i, nrow = 1)
        fid_i <- matrix(fid_i, nrow = 1)
      }
      esp_i <- med_i / rowSums(med_i)
      esp_i[!is.finite(esp_i)] <- 0
      iv_i <- sqrt(esp_i * fid_i)
      mej_i <- max.col(iv_i, ties.method = "first")
      conc <- conc + as.integer(mej_i == ref_cob)
    }
    cand_local[r] <- sum(conc >= 7L)
  }

  fila_obs <- which(apply(asignaciones, 1, function(z) all(z == as.character(grupo_obs))))
  list(fila_obs = fila_obs, cand_local = cand_local, obs = cand_local[fila_obs])
}

res_its <- evaluar_global_bloque(x_its, asignaciones, niveles, grupo_obs)
res_16s <- evaluar_global_bloque(x_16s, asignaciones, niveles, grupo_obs)
tot_cand <- res_its$cand_local + res_16s$cand_local

cat(sprintf("Prueba global ITS2: obs=%d, media_nula=%.2f, p=%.4f\n",
            res_its$obs, mean(res_its$cand_local), mean(res_its$cand_local >= res_its$obs)))
cat(sprintf("Prueba global 16S:  obs=%d, media_nula=%.2f, p=%.4f\n",
            res_16s$obs, mean(res_16s$cand_local), mean(res_16s$cand_local >= res_16s$obs)))
cat(sprintf("Prueba global Total: obs=%d, media_nula=%.2f, p=%.4f\n",
            tot_cand[res_its$fila_obs], mean(tot_cand), mean(tot_cand >= tot_cand[res_its$fila_obs])))

# ------------------------------------------------------------------------------
# 2. Sensibilidades de PERMANOVA sin rarefaccion (Hellinger, CLR, rCLR y sin BBP02)
# ------------------------------------------------------------------------------
perms_exact <- function(grupo) {
  grupo <- droplevels(factor(grupo))
  niv <- levels(grupo); tam <- as.integer(table(grupo)); n <- length(grupo)
  sal <- list(); k <- 1L
  cons <- function(pos, disp, act) {
    if (pos == length(niv)) { z <- act; z[disp] <- niv[pos]; sal[[k]] <<- z; k <<- k + 1L; return() }
    for (ix in combn(disp, tam[pos], simplify = FALSE)) { z <- act; z[ix] <- niv[pos]; cons(pos + 1L, setdiff(disp, ix), z) }
  }
  cons(1L, seq_len(n), rep(NA_character_, n))
  asig <- do.call(rbind, sal)
  asig <- asig[!apply(asig, 1, function(z) all(z == as.character(grupo))), , drop = FALSE]
  p <- t(apply(asig, 1, function(dest) {
    idx <- integer(n); for (lv in niv) idx[which(grupo == lv)] <- which(dest == lv); idx
  }))
  storage.mode(p) <- "integer"; p
}

perfil_parcela <- function(mat, meta) {
  mp <- unique(meta[, .(ParcelaUID, Cobertura)])[order(Cobertura, ParcelaUID)]
  idx <- order(match(meta$ParcelaUID, mp$ParcelaUID))
  mat <- mat[idx, , drop = FALSE]; meta <- meta[idx]
  rel <- sweep(mat, 1, rowSums(mat), "/")
  g <- factor(meta$ParcelaUID, levels = mp$ParcelaUID)
  perf <- sweep(rowsum(rel, g, reorder = FALSE), 1, as.numeric(table(g)), "/")
  suma <- rowsum(mat, g, reorder = FALSE)
  list(perf = perf[, colSums(perf) > 0], suma = suma[, colSums(suma) > 0], mp = mp)
}

pi <- perfil_parcela(conteos_ITS2, meta_ITS2)
p16 <- perfil_parcela(conteos_16S, meta_16S)
pm9 <- perms_exact(pi$mp$Cobertura)

run_ad <- function(d, g, pm, nm) {
  ad <- adonis2(d ~ g, permutations = pm)
  cat(sprintf("%-44s | F=%5.3f | R2=%.4f | R2adj=%+.4f | p=%.4f\n",
              nm, ad$F[1], ad$R2[1], RsquareAdj(ad$R2[1], length(g), length(unique(g)) - 1), ad$`Pr(>F)`[1]))
}

run_ad(dist(sqrt(pi$perf)),  pi$mp$Cobertura,  pm9, "ITS2 Hellinger sin rarefaccion (media sub)")
run_ad(dist(sqrt(p16$perf)), p16$mp$Cobertura, pm9, "16S  Hellinger sin rarefaccion (media sub)")
run_ad(dist(decostand(pi$suma, "hellinger")),  pi$mp$Cobertura,  pm9, "ITS2 Hellinger sin rarefaccion (suma parcela)")
run_ad(dist(decostand(p16$suma, "hellinger")), p16$mp$Cobertura, pm9, "16S  Hellinger sin rarefaccion (suma parcela)")
run_ad(vegdist(pi$perf, "aitchison", pseudocount = 1e-6),  pi$mp$Cobertura,  pm9, "ITS2 CLR Aitchison (media sub)")
run_ad(vegdist(p16$perf, "aitchison", pseudocount = 1e-6), p16$mp$Cobertura, pm9, "16S  CLR Aitchison (media sub)")
run_ad(vegdist(pi$suma, "robust.aitchison"), pi$mp$Cobertura,  pm9, "ITS2 rCLR (suma parcela)")
run_ad(vegdist(p16$suma, "robust.aitchison"), p16$mp$Cobertura, pm9, "16S  rCLR (suma parcela)")

h_beta <- readRDS(file.path("Analisis", "Objetivo_1", "resultados", "objetos", "O1_beta_resultados_Hellinger.rds"))
k8 <- p16$mp$ParcelaUID != "BBP02"
pm8 <- perms_exact(p16$mp$Cobertura[k8])
run_ad(as.dist(as.matrix(h_beta$principal[["16S"]]$dist)[k8, k8]), droplevels(p16$mp$Cobertura[k8]), pm8, "16S Hellinger rarefaccionado sin BBP02 (n=8)")
run_ad(as.dist(as.matrix(dist(sqrt(p16$perf)))[k8, k8]),          droplevels(p16$mp$Cobertura[k8]), pm8, "16S Hellinger sin rarefaccion sin BBP02 (n=8)")

# ------------------------------------------------------------------------------
# 3. Sensibilidad con Arena (%) en dbRDA y Mantel parcial
# ------------------------------------------------------------------------------
su <- data.table::fread(file.path("Datos", "00_metadata", "fisicoquimicos_parcela.tsv"))
su <- su[match(attr(h_beta$principal$ITS2$dist, "Labels"), `Parcela UID`)]
env <- data.frame(pH = su$`pH (1:1)`, BT = su$`BT (cmol(+)/kg)`, Arena = su$`Arena (%)`, Acidez = su$`Al (cmol(+)/kg)`)

set.seed(2026)
for (m in c("ITS2", "16S")) {
  dm <- h_beta$principal[[m]]$dist
  m1 <- dbrda(dm ~ pH + BT + Arena, data = env, add = "lingoes")
  m2 <- dbrda(dm ~ pH + BT + Condition(Arena), data = env, add = "lingoes")
  a1 <- anova(m1, permutations = 9999)
  a2 <- anova(m2, permutations = 9999)
  cat(sprintf("dbRDA %s (pH+BT+Arena): gl=%d, F=%.3f, R2adj=%.3f, p=%.4f | VIF(Arena)=%.2f\n",
              m, a1$Df[1], a1$F[1], RsquareAdj(m1)$adj.r.squared, a1$`Pr(>F)`[1], vif.cca(m1)["Arena"]))
  cat(sprintf("dbRDA %s (pH+BT | Arena): gl=%d, F=%.3f, R2adj=%.3f, p=%.4f\n",
              m, a2$Df[1], a2$F[1], RsquareAdj(m2)$adj.r.squared, a2$`Pr(>F)`[1]))
}

# ------------------------------------------------------------------------------
# 4. Sensibilidad de candidatos fungicos ante umbral UNITE bootstrap >= 0.80
# ------------------------------------------------------------------------------
tax_u <- data.table::fread(file.path("Datos", "01_ITS2", "ASV_tax_tesis_UNITE.tsv"))
tax_u80 <- data.table::copy(tax_u)
conf_val <- suppressWarnings(as.numeric(tax_u80$confidence_origen_min))
tax_u80[is.na(conf_val) | conf_val < 0.80, Genus := ""]
gen_its80 <- agregar_genero(conteos_ITS2, tax_u80, meta_ITS2, "ITS2_80")
iv_its80 <- analizar_bloque_indval(gen_its80$parcela, grupo_obs, "ITS2_80", "Taxonomico")$resumen
cat(sprintf("Candidatos fungicos retenidos con bootstrap >= 80: %d\n",
            nrow(iv_its80[Respaldo == "Candidato local"])))
