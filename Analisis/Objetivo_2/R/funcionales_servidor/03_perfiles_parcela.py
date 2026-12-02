#!/usr/bin/env python3
"""
Perfiles funcionales listos para RDA/dbRDA: normalizados dentro de submuestra
(abundancia relativa) y promediados dentro de parcela.

Hongos (FungalTraits, primary_lifestyle):
  perfil_FT_parcela_TODAS.tsv      fraccion de cada lifestyle sobre TODAS las lecturas,
                                   con no_asignada y ambigua como columnas explicitas
  perfil_FT_parcela_ANOTADAS.tsv   composicion dentro del subconjunto anotado (suma 1)
  (idem FG_gremio y FG_trofico)

Bacterias (PICRUSt2, rutas MetaCyc) — solo si ya existe la salida:
  perfil_MetaCyc_parcela.tsv       abundancia relativa de rutas promediada por parcela
  perfil_KO_parcela.tsv            idem KO
  qc_picrust2_submuestra.tsv       NSTI ponderado y lecturas retenidas por submuestra
  qc_picrust2_parcela.tsv / qc_picrust2_cobertura.tsv

Sin rarefaccion: las abundancias funcionales predichas no se rarefactan.
La transformacion Hellinger se aplica en R: vegan::decostand(x, "hellinger").
"""
import collections
import gzip
import sys
from pathlib import Path

P = Path(__file__).resolve().parents[1]
# Raiz del proyecto: se busca hacia arriba el marcador Datos/README.md
BASE = next(a for a in Path(__file__).resolve().parents if (a / "Datos" / "README.md").exists())
META = BASE / "Datos/00_metadata/metadata_tesis.tsv"
HONGOS = P / "hongos_traits"
BACT = P / "bacterias_picrust2/picrust2_out"
OUT = P / "perfiles_parcela"


def leer_meta():
    with open(META) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        ix = {k: h.index(k) for k in h}
        m = {}
        for l in fh:
            p = l.rstrip("\n").split("\t")
            m[p[0]] = (p[ix["ParcelaUID"]], p[ix["Cobertura"]])
    return m


def leer_matriz(ruta, gz=False):
    """Devuelve (muestras, {fila: [valores]})."""
    op = gzip.open if gz else open
    with op(ruta, "rt") as fh:
        muestras = fh.readline().rstrip("\n").split("\t")[1:]
        d = {}
        for l in fh:
            p = l.rstrip("\n").split("\t")
            d[p[0]] = [float(x) for x in p[1:]]
    return muestras, d


def relativa(muestras, d, excluir=()):
    """Abundancia relativa por submuestra, opcionalmente excluyendo filas."""
    filas = [k for k in d if k not in excluir]
    tot = [sum(d[k][i] for k in filas) for i in range(len(muestras))]
    return {k: [d[k][i] / tot[i] if tot[i] else 0.0 for i in range(len(muestras))]
            for k in filas}


def promedio_parcela(muestras, rel, meta):
    grupos = collections.defaultdict(list)
    for i, m in enumerate(muestras):
        if m in meta:
            grupos[meta[m][0]].append(i)
    parcelas = sorted(grupos)
    out = {k: [sum(v[i] for i in grupos[pc]) / len(grupos[pc]) for pc in parcelas]
           for k, v in rel.items()}
    return parcelas, out


def escribir(destino, parcelas, d, meta_parcela, transponer=True):
    """Parcelas en filas, categorias en columnas (formato vegan)."""
    cats = sorted(d, key=lambda c: -sum(d[c]))
    with open(destino, "w") as fo:
        fo.write("ParcelaUID\tCobertura\t" + "\t".join(cats) + "\n")
        for j, pc in enumerate(parcelas):
            fo.write(f"{pc}\t{meta_parcela[pc]}\t" +
                     "\t".join(f"{d[c][j]:.6g}" for c in cats) + "\n")


def hongos(meta, meta_parcela):
    for nombre in ("FT_lifestyle", "FT_trofico", "FG_gremio", "FG_trofico"):
        f = HONGOS / f"perfil_{nombre}_submuestra.tsv"
        if not f.exists():
            continue
        muestras, d = leer_matriz(f)
        # (a) sobre todas las lecturas: no_asignada y ambigua explicitas
        parcelas, todas = promedio_parcela(muestras, relativa(muestras, d), meta)
        escribir(OUT / f"perfil_{nombre}_parcela_TODAS.tsv", parcelas, todas, meta_parcela)
        # (b) solo dentro del subconjunto anotado
        parcelas, anot = promedio_parcela(
            muestras, relativa(muestras, d, excluir=("no_asignada", "ambigua")), meta)
        escribir(OUT / f"perfil_{nombre}_parcela_ANOTADAS.tsv", parcelas, anot, meta_parcela)
        print(f"[hongos] {nombre}: {len(d)} categorias, {len(parcelas)} parcelas")


def bacterias(meta, meta_parcela):
    rutas = BACT / "pathways_out/path_abun_unstrat.tsv.gz"
    ko = BACT / "KO_metagenome_out/pred_metagenome_unstrat.tsv.gz"
    nsti = BACT / "KO_metagenome_out/weighted_nsti.tsv.gz"
    if not rutas.exists():
        print("[bacterias] PICRUSt2 aun no ha terminado; se omite.")
        return
    for f, nombre in ((rutas, "MetaCyc"), (ko, "KO")):
        muestras, d = leer_matriz(f, gz=True)
        parcelas, prom = promedio_parcela(muestras, relativa(muestras, d), meta)
        escribir(OUT / f"perfil_{nombre}_parcela.tsv", parcelas, prom, meta_parcela)
        print(f"[bacterias] {nombre}: {len(d)} categorias, {len(parcelas)} parcelas")

    # QC: NSTI ponderado por submuestra y lecturas retenidas
    if nsti.exists():
        with gzip.open(nsti, "rt") as fh:
            fh.readline()
            w = {}
            for l in fh:
                p = l.rstrip("\n").split("\t")
                w[p[0]] = float(p[1])
        # lecturas de entrada vs retenidas tras filtro NSTI
        tabla = BASE / "Datos/02_16S/ASV_table_tesis.tsv"
        muestras, d = leer_matriz(tabla)
        entrada = {m: sum(d[k][i] for k in d) for i, m in enumerate(muestras)}
        pred = BACT / "marker_predicted_and_nsti.tsv.gz"
        retenidos = set()
        with gzip.open(pred, "rt") as fh:
            h = fh.readline().rstrip("\n").split("\t")
            in_ = h.index("metadata_NSTI")
            for l in fh:
                p = l.rstrip("\n").split("\t")
                if float(p[in_]) <= 2.0:
                    retenidos.add(p[0])
        ret = {m: sum(d[k][i] for k in d if k in retenidos) for i, m in enumerate(muestras)}
        filas = []
        for m in muestras:
            if m not in meta:
                continue
            filas.append({"SampleID": m, "ParcelaUID": meta[m][0], "Cobertura": meta[m][1],
                          "NSTI_ponderado": w.get(m, float("nan")),
                          "lecturas_entrada": int(entrada[m]),
                          "lecturas_retenidas": int(ret[m]),
                          "pct_retenidas": 100 * ret[m] / entrada[m] if entrada[m] else 0})
        cols = list(filas[0])
        with open(OUT / "qc_picrust2_submuestra.tsv", "w") as fo:
            fo.write("\t".join(cols) + "\n")
            for r in filas:
                fo.write("\t".join(f"{r[c]:.3f}" if isinstance(r[c], float) else str(r[c])
                                   for c in cols) + "\n")
        for clave, nombre in (("ParcelaUID", "parcela"), ("Cobertura", "cobertura")):
            g = collections.defaultdict(list)
            for r in filas:
                g[r[clave]].append(r)
            with open(OUT / f"qc_picrust2_{nombre}.tsv", "w") as fo:
                fo.write(f"{clave}\tn\tNSTI_media\tNSTI_min\tNSTI_max\tpct_retenidas_media\n")
                for k in sorted(g):
                    ns = [r["NSTI_ponderado"] for r in g[k]]
                    pr = [r["pct_retenidas"] for r in g[k]]
                    fo.write(f"{k}\t{len(ns)}\t{sum(ns)/len(ns):.3f}\t{min(ns):.3f}\t"
                             f"{max(ns):.3f}\t{sum(pr)/len(pr):.2f}\n")
        n_asv_ret = len(retenidos)
        print(f"[bacterias] QC: {n_asv_ret} ASVs retenidos (NSTI <= 2); "
              f"NSTI ponderado medio {sum(w.values())/len(w):.3f}")


def main():
    OUT.mkdir(exist_ok=True)
    meta = leer_meta()
    meta_parcela = {v[0]: v[1] for v in meta.values()}
    hongos(meta, meta_parcela)
    bacterias(meta, meta_parcela)
    print(f"salidas en {OUT}")


if __name__ == "__main__":
    sys.exit(main())
