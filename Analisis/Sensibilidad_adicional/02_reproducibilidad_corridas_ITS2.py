#!/usr/bin/env python3
"""
02_reproducibilidad_corridas_ITS2.py
Reproducibilidad técnica entre corridas de secuenciación ITS2 y contraste de
coberturas dentro de una misma corrida.

Insumos (solo lectura):
  1. Tabla ASV de nf-core/ampliseq ITS2 v3 por biblioteca y corrida
     (columnas Cobertura_Pn_Rk_Corrida, p. ej. Bosque_P1_R2_Abr22).
  2. Datos/03_control_calidad/correspondencia_ITS2.tsv
     (ASV de origen -> unidad ITS2 final retenida en la tesis).
  3. Datos/01_ITS2/ASV_table_tesis.tsv (para verificar que la suma
     por corridas reproduce la matriz de la tesis).

Salidas (resultados_sensibilidad_adicional/):
  S_B8a_replicas_tecnicas_ITS2.tsv
  S_B8b_particion_submuestra_corrida_ITS2.tsv
  S_B8c_PERMANOVA_cobertura_dentro_de_corrida_ITS2.tsv
  S_B8d_variantes_por_biblioteca_y_corrida_ITS2.tsv

Uso:
  python3 Analisis/Sensibilidad_adicional/02_reproducibilidad_corridas_ITS2.py RUTA_ASV_TABLE_POR_CORRIDA .
"""
import csv
import itertools
import random
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

tabla_corridas = Path(sys.argv[1])
raiz = Path(sys.argv[2])
salida = Path(__file__).resolve().parent / "resultados_sensibilidad_adicional"
salida.mkdir(exist_ok=True)
MIN_LECTURAS = 1000
SEMILLA = 2026

# 1. Matriz por biblioteca restringida a las unidades ITS2 retenidas en la tesis
mapa = {r["ASV_ID_origen"]: r["ASV_ID_final"] for r in csv.DictReader(
    open(raiz / "Datos/03_control_calidad/correspondencia_ITS2.tsv", encoding="utf-8"), delimiter="\t")}
finales = sorted(set(mapa.values()))
fi = {f: i for i, f in enumerate(finales)}
with open(tabla_corridas, encoding="utf-8") as fh:
    cols = fh.readline().rstrip("\n").split("\t")[1:]
    M = np.zeros((len(finales), len(cols)))
    for linea in fh:
        p = linea.rstrip("\n").split("\t")
        if p[0] in mapa:
            M[fi[mapa[p[0]]]] += np.array(p[1:], dtype=float)
info = [re.match(r"(\w+?)_P(\d)_R(\d)_(\w+)", c).groups() for c in cols]
sel = [i for i, x in enumerate(info) if x[0] != "Pastura"]
M, info, cols = M[:, sel], [info[i] for i in sel], [cols[i] for i in sel]

# Verificación: la suma por corridas reproduce la matriz de la tesis
tot_tesis = Counter()
with open(raiz / "Datos/01_ITS2/ASV_table_tesis.tsv", encoding="utf-8") as fh:
    h = fh.readline().rstrip("\n").split("\t")[1:]
    for linea in fh:
        for c, v in zip(h, linea.rstrip("\n").split("\t")[1:]):
            tot_tesis[c] += float(v)
suma = Counter()
for x, l in zip(info, M.sum(0)):
    suma[f"{x[0]}_P{x[1]}_R{x[2]}"] += l
discrepancias = [k for k in tot_tesis if abs(suma[k] - tot_tesis[k]) > 0]
print(f"Submuestras de la tesis: {len(tot_tesis)}; discrepancias con la suma por corridas: {len(discrepancias)}")

ok = M.sum(0) >= MIN_LECTURAS
M, info, cols = M[:, ok], [x for x, o in zip(info, ok) if o], [c for c, o in zip(cols, ok) if o]
H = np.sqrt(M / M.sum(0)).T                          # Hellinger por biblioteca
D = np.sqrt(((H[:, None, :] - H[None, :, :]) ** 2).sum(-1))
n = len(info)

# S_B8d: variantes detectadas por biblioteca según corrida
grupos = defaultdict(list)
for j, x in enumerate(info):
    grupos[(x[0], x[3])].append(((M[:, j] > 0).sum(), M[:, j].sum()))
with open(salida / "S_B8d_variantes_por_biblioteca_y_corrida_ITS2.tsv", "w", encoding="utf-8") as f:
    f.write("Cobertura\tCorrida\tBibliotecas\tVariantes_mediana\tVariantes_min\tVariantes_max\tLecturas_mediana\n")
    for (cob, run), v in sorted(grupos.items()):
        a = np.array(v)
        f.write(f"{cob}\t{run}\t{len(a)}\t{np.median(a[:,0]):.0f}\t{a[:,0].min():.0f}\t{a[:,0].max():.0f}\t{np.median(a[:,1]):.0f}\n")

# S_B8a: réplicas técnicas (misma submuestra en dos corridas)
with open(salida / "S_B8a_replicas_tecnicas_ITS2.tsv", "w", encoding="utf-8") as f:
    f.write("Submuestra\tCorrida_1\tCorrida_2\tHellinger_entre_corridas\tHellinger_min_a_otra_submuestra_misma_corrida\n")
    for i, j in itertools.combinations(range(n), 2):
        a, b = info[i], info[j]
        if a[:3] == b[:3] and a[3] != b[3]:
            otros = [D[i, k] for k in range(n) if info[k][3] == a[3] and info[k][:3] != a[:3]]
            f.write(f"{a[0]}_P{a[1]}_R{a[2]}\t{a[3]}\t{b[3]}\t{D[i,j]:.4f}\t{min(otros):.4f}\n")
pares_dist = defaultdict(list)
for i, j in itertools.combinations(range(n), 2):
    a, b = info[i], info[j]
    if a[:3] == b[:3] and a[3] != b[3]:
        pares_dist["Misma submuestra, otra corrida"].append(D[i, j])
    elif a[:2] == b[:2] and a[3] == b[3]:
        pares_dist["Otra submuestra, misma parcela, misma corrida"].append(D[i, j])
    elif a[0] != b[0] and a[3] == b[3]:
        pares_dist["Otra cobertura, misma corrida"].append(D[i, j])


def sumas_cuadrados(X, etiquetas):
    total = ((X - X.mean(0)) ** 2).sum()
    dentro = 0.0
    for g in set(etiquetas):
        m = [k for k, e in enumerate(etiquetas) if e == g]
        dentro += ((X[m] - X[m].mean(0)) ** 2).sum()
    return total, total - dentro


# S_B8b: partición submuestra frente a corrida (abril-junio, bosque)
pares = [(i, j) for i, j in itertools.combinations(range(n), 2)
         if info[i][:3] == info[j][:3] and {info[i][3], info[j][3]} == {"Abr22", "Jun22"}]
idx = sorted({k for p in pares for k in p})
X = H[idx]
tot, ss_sub = sumas_cuadrados(X, [info[k][:3] for k in idx])
_, ss_run = sumas_cuadrados(X, [info[k][3] for k in idx])
cuenta = total_perm = 0
for giros in itertools.product([0, 1], repeat=len(pares)):
    et = {}
    for (i, j), g in zip(pares, giros):
        et[i], et[j] = (info[i][3], info[j][3]) if not g else (info[j][3], info[i][3])
    _, s = sumas_cuadrados(X, [et[k] for k in idx])
    cuenta += s >= ss_run - 1e-12
    total_perm += 1
with open(salida / "S_B8b_particion_submuestra_corrida_ITS2.tsv", "w", encoding="utf-8") as f:
    f.write("Conjunto\tSubmuestras\tFraccion_varianza_submuestra\tFraccion_varianza_corrida\tp_exacto_corrida\tPermutaciones\n")
    f.write(f"Bosque abril-junio\t{len(pares)}\t{ss_sub/tot:.4f}\t{ss_run/tot:.4f}\t{cuenta/total_perm:.4f}\t{total_perm}\n")
    for k, v in pares_dist.items():
        v = np.array(v)
        f.write(f"# Distancia Hellinger media | {k}\t{len(v)}\t{v.mean():.4f}\t{np.median(v):.4f}\t\t\n")


# S_B8c: PERMANOVA de cobertura dentro de cada corrida (nivel de submuestra, descriptivo)
def permanova(Hs, etiquetas, nperm, semilla):
    D2 = ((Hs[:, None, :] - Hs[None, :, :]) ** 2).sum(-1)
    m = len(etiquetas)

    def estad(e):
        st = D2.sum() / (2 * m)
        sw = 0.0
        for g in set(e):
            q = [i for i, x in enumerate(e) if x == g]
            sw += D2[np.ix_(q, q)].sum() / (2 * len(q))
        k = len(set(e))
        return ((st - sw) / (k - 1)) / (sw / (m - k)), (st - sw) / st

    f0, r2 = estad(etiquetas)
    rng = random.Random(semilla)
    c = 1
    for _ in range(nperm):
        e = etiquetas[:]
        rng.shuffle(e)
        c += estad(e)[0] >= f0
    return f0, r2, c / (nperm + 1)


with open(salida / "S_B8c_PERMANOVA_cobertura_dentro_de_corrida_ITS2.tsv", "w", encoding="utf-8") as f:
    f.write("Corrida\tContraste\tSubmuestras\tParcelas\tpseudo_F\tR2\tp_permutacional\tPermutaciones\n")
    for run in ["Abr22", "Oct22"]:
        s = [i for i, x in enumerate(info) if x[3] == run]
        et = [info[i][0] for i in s]
        parcelas = ",".join(sorted({f"{info[i][0]}_P{info[i][1]}" for i in s}))
        F, r2, p = permanova(H[s], et, 9999, SEMILLA)
        f.write(f"{run}\tGlobal\t{len(s)}\t{parcelas}\t{F:.4f}\t{r2:.4f}\t{p:.4f}\t9999\n")
        for a, b in itertools.combinations(sorted(set(et)), 2):
            q = [k for k, e in enumerate(et) if e in (a, b)]
            F, r2, p = permanova(H[s][q], [et[k] for k in q], 9999, SEMILLA)
            f.write(f"{run}\t{a} vs {b}\t{len(q)}\t\t{F:.4f}\t{r2:.4f}\t{p:.4f}\t9999\n")

print("Salidas S_B8a–S_B8d guardadas en", salida)
