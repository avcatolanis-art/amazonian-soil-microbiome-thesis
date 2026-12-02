# ==============================================================================
# Analisis/Sensibilidad_adicional/01_sensibilidad_y_permutacion_global.R
# Script integral reproducible de verificaciones metodologicas, sensibilidades
# adicionales y prueba global exacta de candidatos (1.680 particiones).
# Guarda todas las tablas de respaldo en formato TSV auditable.
# ==============================================================================

if (dir.exists("Datos") && dir.exists("Analisis")) {
  raiz_datos <- normalizePath(".", winslash = "/")
} else if (dir.exists("../Tesis_final/Datos")) {
  raiz_datos <- normalizePath("../Tesis_final", winslash = "/")
} else if (dir.exists("../../Tesis_final/Datos")) {
  raiz_datos <- normalizePath("../../Tesis_final", winslash = "/")
} else {
  stop("No se encontro la carpeta raiz con Datos/ y Analisis/.")
}

dir_salida <- file.path(getwd(), "resultados_sensibilidad_adicional")
dir.create(dir_salida, recursive = TRUE, showWarnings = FALSE)

wd_orig <- getwd()
on.exit(setwd(wd_orig), add = TRUE)
setwd(raiz_datos)

source(file.path("Analisis", "00_comun", "setup.R"))
source(file.path("Analisis", "00_comun", "cargar.R"))
source(file.path("Analisis", "Objetivo_3", "R", "00_funciones.R"))
suppressPackageStartupMessages(library(vegan))

# ------------------------------------------------------------------------------
# BLOQUE 1: Verificacion directa de cebadores 27F/534R y longitudes de ASV 16S
# ------------------------------------------------------------------------------
fasta_lines <- readLines(file.path("Datos", "02_16S", "ASV_seqs_tesis.fasta"))
seqs_16s <- fasta_lines[!startsWith(fasta_lines, ">")]
lens_16s <- nchar(seqs_16s)

hit_27f  <- sum(grepl("AGAGTTTGATC[AC]TGGCTCAG", seqs_16s, fixed = FALSE))
hit_534r <- sum(grepl("CCAGCAGCCGCGGTAAT", seqs_16s, fixed = TRUE))
solap_280_240 <- 520L - lens_16s

tb_b1 <- data.table::data.table(
  Marcador = "16S",
  n_ASV = length(seqs_16s),
  coincidencias_27F = hit_27f,
  coincidencias_534R_rc = hit_534r,
  longitud_min_pb = min(lens_16s),
  longitud_mediana_pb = as.numeric(median(lens_16s)),
  longitud_media_pb = round(mean(lens_16s), 2),
  longitud_p95_pb = as.numeric(quantile(lens_16s, 0.95)),
  longitud_max_pb = max(lens_16s),
  solapamiento_mediano_pb = as.numeric(median(solap_280_240)),
  solapamiento_p05_pb = as.numeric(quantile(solap_280_240, 0.05)),
  solapamiento_min_pb = min(solap_280_240)
)
data.table::fwrite(tb_b1, file.path(dir_salida, "S_B1_verificacion_cebadores_solapamiento_16S.tsv"), sep = "\t")

# ------------------------------------------------------------------------------
# BLOQUE 2: Prueba global exacta por permutacion del flujo de candidatos LOPO
#           (todas las 1.680 asignaciones posibles de 9 parcelas a 3 grupos de 3)
# ------------------------------------------------------------------------------
base_o3 <- readRDS(file.path("Analisis", "Objetivo_3", "resultados", "objetos", "O3_base_matrices.rds"))
iv_guardado <- readRDS(file.path("Analisis", "Objetivo_3", "resultados", "objetos", "O3_indval_estabilidad.rds"))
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
  cand_loo9  <- integer(n_perm)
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
    cand_loo9[r]  <- sum(conc == 9L)
  }

  fila_obs <- which(apply(asignaciones, 1, function(z) all(z == as.character(grupo_obs))))
  list(fila_obs = fila_obs, cand_local = cand_local, cand_loo9 = cand_loo9,
       obs_local = cand_local[fila_obs], obs_loo9 = cand_loo9[fila_obs])
}

res_its <- evaluar_global_bloque(x_its, asignaciones, niveles, grupo_obs)
res_16s <- evaluar_global_bloque(x_16s, asignaciones, niveles, grupo_obs)
tot_local <- res_its$cand_local + res_16s$cand_local
f_obs <- res_its$fila_obs

armar_fila_global <- function(vec, obs, conjunto, n_eval) {
  data.table::data.table(
    Conjunto = conjunto,
    Generos_evaluados = n_eval,
    Candidatos_observados = obs,
    Media_nula = round(mean(vec), 4),
    Mediana_nula = as.numeric(median(vec)),
    P95_nulo = as.numeric(quantile(vec, 0.95)),
    Maximo_nulo = max(vec),
    Asignaciones_ge_obs = sum(vec >= obs),
    Total_asignaciones = length(vec),
    p_global_exacto = round(mean(vec >= obs), 6)
  )
}

tb_b2 <- data.table::rbindlist(list(
  armar_fila_global(res_its$cand_local, res_its$obs_local, "ITS2 (LOO >= 7/9)", ncol(x_its)),
  armar_fila_global(res_16s$cand_local, res_16s$obs_local, "16S (LOO >= 7/9)", ncol(x_16s)),
  armar_fila_global(tot_local, tot_local[f_obs], "Combinado ITS2 + 16S (LOO >= 7/9)", ncol(x_its) + ncol(x_16s))
))
data.table::fwrite(tb_b2, file.path(dir_salida, "S_B2_prueba_global_exacta_candidatos.tsv"), sep = "\t")

# ------------------------------------------------------------------------------
# BLOQUE 3: Sensibilidad PERMANOVA sin rarefaccion (Hellinger, CLR, rCLR, sin BBP02)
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
h_beta <- readRDS(file.path("Analisis", "Objetivo_1", "resultados", "objetos", "O1_beta_resultados_Hellinger.rds"))

fila_adonis <- function(d, g, pm, marcador, tratamiento) {
  ad <- adonis2(d ~ g, permutations = pm)
  r2 <- ad$R2[1]
  r2aj <- RsquareAdj(r2, length(g), length(unique(g)) - 1)
  data.table::data.table(
    Marcador = marcador,
    Tratamiento = tratamiento,
    n_parcelas = length(g),
    n_permutaciones = nrow(pm),
    pseudo_F = round(ad$F[1], 4),
    R2 = round(r2, 4),
    R2_ajustado = round(r2aj, 4),
    p_exacto = round(ad$`Pr(>F)`[1], 4)
  )
}

k8 <- p16$mp$ParcelaUID != "BBP02"
pm8 <- perms_exact(p16$mp$Cobertura[k8])

tb_b3 <- data.table::rbindlist(list(
  fila_adonis(h_beta$principal$ITS2$dist, pi$mp$Cobertura, pm9, "ITS2", "Hellinger principal (1.000 rarefacciones a 7.185)"),
  fila_adonis(h_beta$principal[["16S"]]$dist, p16$mp$Cobertura, pm9, "16S", "Hellinger principal (1.000 rarefacciones a 1.726)"),
  fila_adonis(dist(sqrt(pi$perf)),  pi$mp$Cobertura,  pm9, "ITS2", "Hellinger sin rarefaccion (media de submuestras)"),
  fila_adonis(dist(sqrt(p16$perf)), p16$mp$Cobertura, pm9, "16S",  "Hellinger sin rarefaccion (media de submuestras)"),
  fila_adonis(dist(decostand(pi$suma, "hellinger")),  pi$mp$Cobertura,  pm9, "ITS2", "Hellinger sin rarefaccion (suma por parcela)"),
  fila_adonis(dist(decostand(p16$suma, "hellinger")), p16$mp$Cobertura, pm9, "16S",  "Hellinger sin rarefaccion (suma por parcela)"),
  fila_adonis(vegdist(pi$perf, "aitchison", pseudocount = 1e-6),  pi$mp$Cobertura,  pm9, "ITS2", "CLR de Aitchison (media de submuestras, pseudoconteo 1e-6)"),
  fila_adonis(vegdist(p16$perf, "aitchison", pseudocount = 1e-6), p16$mp$Cobertura, pm9, "16S",  "CLR de Aitchison (media de submuestras, pseudoconteo 1e-6)"),
  fila_adonis(vegdist(pi$suma, "robust.aitchison"), pi$mp$Cobertura,  pm9, "ITS2", "rCLR sin completacion (vegan robust.aitchison, suma por parcela)"),
  fila_adonis(vegdist(p16$suma, "robust.aitchison"), p16$mp$Cobertura, pm9, "16S",  "rCLR sin completacion (vegan robust.aitchison, suma por parcela)"),
  fila_adonis(as.dist(as.matrix(h_beta$principal[["16S"]]$dist)[k8, k8]), droplevels(p16$mp$Cobertura[k8]), pm8, "16S", "Hellinger rarefaccionado sin BBP02 (n = 8)"),
  fila_adonis(as.dist(as.matrix(dist(sqrt(p16$perf)))[k8, k8]),          droplevels(p16$mp$Cobertura[k8]), pm8, "16S", "Hellinger sin rarefaccion sin BBP02 (n = 8)")
))
data.table::fwrite(tb_b3, file.path(dir_salida, "S_B3_sensibilidad_PERMANOVA_sin_rarefaccion_CLR_BBP02.tsv"), sep = "\t")

# ------------------------------------------------------------------------------
# BLOQUE 4: Efecto secuencial del numero medio de corridas por parcela (n_runs)
# ------------------------------------------------------------------------------
meta_full <- data.table::fread(file.path("Datos", "00_metadata", "metadata_tesis.tsv"))
runs_its <- meta_full[tiene_ITS2 == "si", .(mean_runs = mean(n_runs_ITS2)), by = ParcelaUID][match(pi$mp$ParcelaUID, ParcelaUID)]
runs_16s <- meta_full[tiene_16S == "si",  .(mean_runs = mean(n_runs_16S)),  by = ParcelaUID][match(p16$mp$ParcelaUID, ParcelaUID)]

set.seed(2026)
ad_runs_its <- adonis2(dist(sqrt(pi$perf)) ~ runs_its$mean_runs + pi$mp$Cobertura, permutations = 9999, by = "terms")
ad_runs_16s <- adonis2(dist(sqrt(p16$perf)) ~ runs_16s$mean_runs + p16$mp$Cobertura, permutations = 9999, by = "terms")

tb_b4 <- data.table::data.table(
  Marcador = c("ITS2", "ITS2", "16S", "16S"),
  Termino_secuencial = c("Numero_medio_corridas", "Cobertura | corridas", "Numero_medio_corridas", "Cobertura | corridas"),
  gl = c(ad_runs_its$Df[1], ad_runs_its$Df[2], ad_runs_16s$Df[1], ad_runs_16s$Df[2]),
  pseudo_F = round(c(ad_runs_its$F[1], ad_runs_its$F[2], ad_runs_16s$F[1], ad_runs_16s$F[2]), 4),
  R2 = round(c(ad_runs_its$R2[1], ad_runs_its$R2[2], ad_runs_16s$R2[1], ad_runs_16s$R2[2]), 4),
  p_permutacional = round(c(ad_runs_its$`Pr(>F)`[1], ad_runs_its$`Pr(>F)`[2], ad_runs_16s$`Pr(>F)`[1], ad_runs_16s$`Pr(>F)`[2]), 4)
)
data.table::fwrite(tb_b4, file.path(dir_salida, "S_B4_efecto_secuencial_corridas_PERMANOVA.tsv"), sep = "\t")

# ------------------------------------------------------------------------------
# BLOQUE 5: Sensibilidad con Arena (%) en dbRDA y pruebas de Mantel
# ------------------------------------------------------------------------------
su <- data.table::fread(file.path("Datos", "00_metadata", "fisicoquimicos_parcela.tsv"))
su <- su[match(attr(h_beta$principal$ITS2$dist, "Labels"), `Parcela UID`)]
env <- data.frame(
  pH = su$`pH (1:1)`,
  BT = su$`BT (cmol(+)/kg)`,
  Arena = su$`Arena (%)`,
  Acidez = su$`Al (cmol(+)/kg)`
)

set.seed(2026)
filas_dbrda <- list()
filas_mantel <- list()
for (m in c("ITS2", "16S")) {
  dm <- h_beta$principal[[m]]$dist
  m0 <- dbrda(dm ~ pH + BT, data = env, add = "lingoes")
  m1 <- dbrda(dm ~ pH + BT + Arena, data = env, add = "lingoes")
  m2 <- dbrda(dm ~ pH + BT + Condition(Arena), data = env, add = "lingoes")
  a0 <- anova(m0, permutations = 9999)
  a1 <- anova(m1, permutations = 9999)
  a2 <- anova(m2, permutations = 9999)
  vif_ar <- as.numeric(vif.cca(m1)["Arena"])

  filas_dbrda[[length(filas_dbrda) + 1L]] <- data.table::data.table(
    Marcador = m, Modelo = c("pH + BT (principal)", "pH + BT + Arena", "pH + BT | Condition(Arena)"),
    gl = c(a0$Df[1], a1$Df[1], a2$Df[1]),
    F_stat = round(c(a0$F[1], a1$F[1], a2$F[1]), 4),
    R2_ajustado = round(c(RsquareAdj(m0)$adj.r.squared, RsquareAdj(m1)$adj.r.squared, RsquareAdj(m2)$adj.r.squared), 4),
    p_permutacional = round(c(a0$`Pr(>F)`[1], a1$`Pr(>F)`[1], a2$`Pr(>F)`[1]), 4),
    VIF_Arena = c(NA_real_, round(vif_ar, 3), round(vif_ar, 3))
  )

  mt_ar <- mantel(dm, dist(scale(env$Arena)), method = "spearman", permutations = 9999)
  mt_ph <- mantel.partial(dm, dist(scale(env$pH)), dist(scale(env$Arena)), method = "spearman", permutations = 9999)
  mt_ac <- mantel.partial(dm, dist(scale(env$Acidez)), dist(scale(env$Arena)), method = "spearman", permutations = 9999)
  mt_bt <- mantel.partial(dm, dist(scale(env$BT)), dist(scale(env$Arena)), method = "spearman", permutations = 9999)

  filas_mantel[[length(filas_mantel) + 1L]] <- data.table::data.table(
    Marcador = m,
    Contraste = c("Mantel simple: Arena (%)", "Mantel parcial: pH | Arena", "Mantel parcial: Acidez | Arena", "Mantel parcial: BT | Arena"),
    rho_Spearman = round(c(mt_ar$statistic, mt_ph$statistic, mt_ac$statistic, mt_bt$statistic), 4),
    p_unilateral = round(c(mt_ar$signif, mt_ph$signif, mt_ac$signif, mt_bt$signif), 4)
  )
}
data.table::fwrite(data.table::rbindlist(filas_dbrda), file.path(dir_salida, "S_B5a_sensibilidad_dbRDA_Arena.tsv"), sep = "\t")
data.table::fwrite(data.table::rbindlist(filas_mantel), file.path(dir_salida, "S_B5b_sensibilidad_Mantel_Arena.tsv"), sep = "\t")

# ------------------------------------------------------------------------------
# BLOQUE 6: Sensibilidad de candidatos fungicos a umbral UNITE bootstrap >= 80
# ------------------------------------------------------------------------------
tax_u <- data.table::fread(file.path("Datos", "01_ITS2", "ASV_tax_tesis_UNITE.tsv"))
tax_u80 <- data.table::copy(tax_u)
conf_val <- suppressWarnings(as.numeric(tax_u80$confidence_origen_min))
tax_u80[is.na(conf_val) | conf_val < 0.80, Genus := ""]
gen_its80 <- agregar_genero(conteos_ITS2, tax_u80, meta_ITS2, "ITS2_80")
iv_its80 <- analizar_bloque_indval(gen_its80$parcela, grupo_obs, "ITS2_80", "Taxonomico")$resumen
cand21 <- iv_guardado$tabla[Bloque == "ITS2_genero" & Respaldo == "Candidato local", Variable]

tb_b6 <- merge(
  iv_guardado$tabla[Bloque == "ITS2_genero" & Variable %in% cand21,
                    .(Genero = Variable, Cobertura_b50 = Cobertura_asociada,
                      IndVal_b50 = round(IndVal, 4), p_b50 = round(p_exacto, 4), LOO_b50 = LOO_concordantes)],
  iv_its80[, .(Genero = Variable, Cobertura_b80 = Cobertura_asociada,
               IndVal_b80 = round(IndVal, 4), p_b80 = round(p_exacto, 4), LOO_b80 = LOO_concordantes, Respaldo_b80 = Respaldo)],
  by = "Genero", all.x = TRUE
)[order(Cobertura_b50, -IndVal_b50)]
data.table::fwrite(tb_b6, file.path(dir_salida, "S_B6_sensibilidad_UNITE_bootstrap80_candidatos.tsv"), sep = "\t")

# ------------------------------------------------------------------------------
# BLOQUE 7: Verificacion de PERMANOVA y PERMDISP multivariada quimica del suelo
# ------------------------------------------------------------------------------
tb_suel_perm <- data.table::fread(file.path("Analisis", "Objetivo_1", "resultados", "tablas", "O1_suelos_PERMANOVA_global.tsv"))
tb_suel_disp <- data.table::fread(file.path("Analisis", "Objetivo_1", "resultados", "tablas", "O1_suelos_dispersion_global.tsv"))
tb_b7 <- data.table::data.table(
  Contraste = c("PERMANOVA 6 variables quimicas estandarizadas", "PERMDISP 6 variables quimicas estandarizadas"),
  Estadistico_F = round(c(tb_suel_perm$pseudo_F[1], tb_suel_disp$F[1]), 4),
  R2 = c(round(tb_suel_perm$R2[1], 4), NA_real_),
  R2_ajustado = c(round(RsquareAdj(tb_suel_perm$R2[1], 9, 2), 4), NA_real_),
  p_exacto = round(c(tb_suel_perm$p_exacto[1], tb_suel_disp$p_exacto[1]), 4),
  n_asignaciones = c(tb_suel_perm$n_asignaciones[1], tb_suel_disp$n_asignaciones[1])
)
data.table::fwrite(tb_b7, file.path(dir_salida, "S_B7_PERMANOVA_PERMDISP_quimica_suelo.tsv"), sep = "\t")
