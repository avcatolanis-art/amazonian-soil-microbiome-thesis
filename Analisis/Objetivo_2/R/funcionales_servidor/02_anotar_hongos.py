#!/usr/bin/env python3
"""
Anotacion funcional de ASVs ITS2 con FungalTraits (principal) y FUNGuild (contraste).

Reglas:
  - FungalTraits (Polme et al. 2020) asigna a nivel de GENERO. Solo se considera
    genero valido el que no es un placeholder de UNITE (Incertae_sedis, GSxx, sp, etc.).
  - FUNGuild busca jerarquicamente: especie > genero > familia > orden > clase > filo.
    Se registra el rango que sustento la asignacion y su confianza.
  - Cada ASV recibe UNA sola categoria por base. Los gremios compuestos de FUNGuild
    ("A-B-C") se conservan como una categoria unica, no se reparten.
  - Las categorias de confianza de FUNGuild NO se trasladan a FungalTraits.
  - "no_asignada" es una categoria explicita en los perfiles: los desconocidos
    no son ausencias de funcion.

Salidas (en funcionales/hongos_traits/):
  anotacion_por_ASV.tsv              una fila por ASV, ambas bases, categorias
  perfil_FT_lifestyle_submuestra.tsv lecturas por primary_lifestyle x submuestra
  perfil_FG_gremio_submuestra.tsv    lecturas por gremio FUNGuild x submuestra
  perfil_FG_trofico_submuestra.tsv   lecturas por modo trofico x submuestra
  qc_anotacion_submuestra.tsv        % ASVs y % lecturas anotadas por submuestra
  qc_anotacion_parcela.tsv           idem por parcela
  qc_anotacion_cobertura.tsv         idem por cobertura
  concordancia_FT_FG.tsv             cruce de categorias entre bases
  version_bases.txt                  procedencia, fecha y checksums
"""
import collections
import hashlib
import json
import re
import sys
from datetime import date
from pathlib import Path

import openpyxl

P = Path(__file__).resolve().parents[1]
# Raiz del proyecto: se busca hacia arriba el marcador Datos/README.md
BASE = next(a for a in Path(__file__).resolve().parents if (a / "Datos" / "README.md").exists())
D = BASE / "Datos"
OUT = P / "hongos_traits"
BASES = OUT / "bases"

TAX = D / "01_ITS2/ASV_tax_tesis_UNITE.tsv"
TABLA = D / "01_ITS2/ASV_table_tesis.tsv"
META = D / "00_metadata/metadata_tesis.tsv"

# --------------------------------------------------------------------------
# utilidades
# --------------------------------------------------------------------------
RE_PREFIJO = re.compile(r"^[a-z]__")
# placeholders de UNITE que NO son taxones reales
RE_PLACEHOLDER = re.compile(
    r"(incertae_sedis|unidentified|unclassified|^gs\d+|_sp$|_sp\.|^sp$|"
    r"^fungi$|^none$|^na$|^nan$)", re.I)


def limpiar(v):
    if v is None:
        return ""
    v = RE_PREFIJO.sub("", str(v).strip())
    return "" if RE_PLACEHOLDER.search(v) else v


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()[:16]


# --------------------------------------------------------------------------
# cargar bases
# --------------------------------------------------------------------------
def cargar_fungaltraits():
    wb = openpyxl.load_workbook(BASES / "FungalTraits_MOESM4.xlsx", read_only=True)
    ws = wb["data"]
    filas = ws.iter_rows(values_only=True)
    h = [str(c) for c in next(filas)]
    ix = {k: h.index(k) for k in h}
    ft = {}
    for r in filas:
        g = r[ix["GENUS"]]
        if not g:
            continue
        ft[str(g).strip().lower()] = {
            "FT_genero": str(g).strip(),
            "FT_filo": r[ix["Phylum"]], "FT_clase": r[ix["Class"]],
            "FT_orden": r[ix["Order"]], "FT_familia": r[ix["Family"]],
            "FT_primary_lifestyle": r[ix["primary_lifestyle"]],
            "FT_secondary_lifestyle": r[ix["Secondary_lifestyle"]],
            "FT_ectomycorrhiza_lineage": r[ix["Ectomycorrhiza_lineage_template"]],
            "FT_decay_type": r[ix["Decay_type_template"]],
            "FT_growth_form": r[ix["Growth_form_template"]],
            "FT_plant_pathogenic_capacity": r[ix["Plant_pathogenic_capacity_template"]],
        }
    wb.close()
    return ft


def cargar_funguild():
    t = (BASES / "funguild_db.json").read_text()
    j = json.loads(t[t.index("["):t.rindex("]") + 1])
    # taxonomicLevel: 3 filo? 7 orden, 9 familia, 13 genero, 20 especie, 21-24 infraesp.
    fg = collections.defaultdict(list)
    for x in j:
        fg[x["taxon"].strip().lower()].append(x)
    return fg


NIVEL_FG = {"20": "especie", "13": "genero", "9": "familia", "7": "orden",
            "3": "filo", "21": "subespecie", "22": "variedad", "24": "forma"}

# --------------------------------------------------------------------------
# categorias
# --------------------------------------------------------------------------
NO_INFO_FT = {"", "none", "unspecified", "unspecified_saprotroph", "nan"}


def categoria_ft(reg):
    if reg is None:
        return "no_asignada"
    pl = str(reg["FT_primary_lifestyle"] or "").strip().lower()
    return "ambigua" if pl in NO_INFO_FT else "informativa"


def categoria_fg(reg):
    if reg is None:
        return "no_asignada"
    conf = str(reg.get("confidenceRanking", "")).strip().lower()
    tm = str(reg.get("trophicMode", "")).strip()
    if conf in ("highly probable", "probable") and "-" not in tm:
        return "informativa"
    return "ambigua"


# --------------------------------------------------------------------------
# anotar
# --------------------------------------------------------------------------
def anotar():
    ft = cargar_fungaltraits()
    fg = cargar_funguild()

    with open(TAX) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        ix = {k: h.index(k) for k in h}
        anot = {}
        for l in fh:
            p = l.rstrip("\n").split("\t")
            asv = p[0]
            tax = {r: limpiar(p[ix[r]]) if len(p) > ix[r] else ""
                   for r in ("Phylum", "Class", "Order", "Family", "Genus", "Species")}
            fila = {"ASV_ID": asv, **{f"UNITE_{k.lower()}": v for k, v in tax.items()},
                    "UNITE_confianza": p[ix["confidence"]] if len(p) > ix["confidence"] else ""}

            # ---- FungalTraits: solo genero valido
            reg = ft.get(tax["Genus"].lower()) if tax["Genus"] else None
            fila["FT_rango_soporte"] = "genero" if reg else ""
            fila["FT_categoria"] = categoria_ft(reg)
            if reg:
                fila.update(reg)
                # correspondencia taxonomica UNITE vs FungalTraits (familia y orden)
                fam_ok = (not tax["Family"] or not reg["FT_familia"] or
                          tax["Family"].lower() == str(reg["FT_familia"]).lower())
                ord_ok = (not tax["Order"] or not reg["FT_orden"] or
                          tax["Order"].lower() == str(reg["FT_orden"]).lower())
                fila["FT_concordancia_UNITE"] = ("familia+orden" if fam_ok and ord_ok else
                                                 "solo_orden" if ord_ok else
                                                 "solo_familia" if fam_ok else "discrepante")
            else:
                for k in ("FT_genero", "FT_filo", "FT_clase", "FT_orden", "FT_familia",
                          "FT_primary_lifestyle", "FT_secondary_lifestyle",
                          "FT_ectomycorrhiza_lineage", "FT_decay_type", "FT_growth_form",
                          "FT_plant_pathogenic_capacity"):
                    fila[k] = ""
                fila["FT_concordancia_UNITE"] = ""

            # ---- FUNGuild: jerarquico, del rango mas fino al mas grueso
            regfg, rango = None, ""
            candidatos = []
            if tax["Species"] and tax["Genus"]:
                sp = tax["Species"].replace("_", " ")
                candidatos.append((sp, "especie"))
                candidatos.append((f"{tax['Genus']} {sp.split()[-1]}", "especie"))
            for r, nombre in (("Genus", "genero"), ("Family", "familia"),
                              ("Order", "orden"), ("Class", "clase"), ("Phylum", "filo")):
                if tax[r]:
                    candidatos.append((tax[r], nombre))
            for nombre, rg in candidatos:
                hits = fg.get(nombre.lower())
                if hits:
                    regfg, rango = hits[0], rg
                    break
            fila["FG_rango_soporte"] = rango
            fila["FG_categoria"] = categoria_fg(regfg)
            fila["FG_taxon"] = regfg["taxon"] if regfg else ""
            fila["FG_trophicMode"] = regfg["trophicMode"] if regfg else ""
            fila["FG_guild"] = regfg["guild"] if regfg else ""
            fila["FG_confidenceRanking"] = regfg["confidenceRanking"] if regfg else ""
            fila["FG_growthForm"] = regfg["growthForm"] if regfg else ""
            anot[asv] = fila
    return anot, ft, fg


# --------------------------------------------------------------------------
# perfiles y QC
# --------------------------------------------------------------------------
def leer_tabla():
    with open(TABLA) as fh:
        muestras = fh.readline().rstrip("\n").split("\t")[1:]
        conteos = {}
        for l in fh:
            p = l.rstrip("\n").split("\t")
            conteos[p[0]] = [int(x) for x in p[1:]]
    return muestras, conteos


def leer_meta():
    with open(META) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        ix = {k: h.index(k) for k in h}
        m = {}
        for l in fh:
            p = l.rstrip("\n").split("\t")
            m[p[0]] = {"Cobertura": p[ix["Cobertura"]], "ParcelaUID": p[ix["ParcelaUID"]]}
    return m


def perfil(muestras, conteos, anot, campo, categoria_campo, etiqueta_na="no_asignada"):
    """Lecturas por categoria x submuestra. no_asignada incluye ambiguas y sin match."""
    acc = collections.defaultdict(lambda: [0] * len(muestras))
    for asv, v in conteos.items():
        a = anot.get(asv)
        if a is None or a[categoria_campo] != "informativa" or not a[campo]:
            cat = etiqueta_na if (a is None or a[categoria_campo] == "no_asignada") else "ambigua"
        else:
            cat = str(a[campo]).strip()
        fila = acc[cat]
        for i, x in enumerate(v):
            fila[i] += x
    return acc


def escribir_perfil(destino, muestras, acc):
    with open(destino, "w") as fo:
        fo.write("Categoria\t" + "\t".join(muestras) + "\n")
        for cat in sorted(acc, key=lambda c: -sum(acc[c])):
            fo.write(cat + "\t" + "\t".join(map(str, acc[c])) + "\n")


def qc(muestras, conteos, anot, meta):
    """% ASVs y % lecturas anotadas (informativas) por submuestra/parcela/cobertura."""
    por_muestra = []
    for i, m in enumerate(muestras):
        n_asv = n_ft = n_fg = 0
        r_tot = r_ft = r_fg = 0
        n_gen = r_gen = 0
        for asv, v in conteos.items():
            x = v[i]
            if x == 0:
                continue
            a = anot[asv]
            n_asv += 1; r_tot += x
            if a["UNITE_genus"]:
                n_gen += 1; r_gen += x
            if a["FT_categoria"] == "informativa":
                n_ft += 1; r_ft += x
            if a["FG_categoria"] == "informativa":
                n_fg += 1; r_fg += x
        por_muestra.append({
            "SampleID": m, **meta.get(m, {"Cobertura": "", "ParcelaUID": ""}),
            "n_ASV": n_asv, "lecturas": r_tot,
            "pct_ASV_con_genero": 100 * n_gen / n_asv if n_asv else 0,
            "pct_lecturas_con_genero": 100 * r_gen / r_tot if r_tot else 0,
            "pct_ASV_FT_informativa": 100 * n_ft / n_asv if n_asv else 0,
            "pct_lecturas_FT_informativa": 100 * r_ft / r_tot if r_tot else 0,
            "pct_ASV_FG_informativa": 100 * n_fg / n_asv if n_asv else 0,
            "pct_lecturas_FG_informativa": 100 * r_fg / r_tot if r_tot else 0,
        })
    return por_muestra


def agregar(por_muestra, clave):
    grupos = collections.defaultdict(list)
    for r in por_muestra:
        grupos[r[clave]].append(r)
    out = []
    campos = [k for k in por_muestra[0] if k.startswith("pct_")]
    for g, rows in sorted(grupos.items()):
        fila = {clave: g, "n_submuestras": len(rows),
                "lecturas": sum(r["lecturas"] for r in rows)}
        for c in campos:
            vals = sorted(r[c] for r in rows)
            fila[c + "_media"] = sum(vals) / len(vals)
            fila[c + "_min"] = vals[0]
            fila[c + "_max"] = vals[-1]
        out.append(fila)
    return out


def escribir_tsv(destino, filas):
    if not filas:
        return
    cols = list(filas[0].keys())
    with open(destino, "w") as fo:
        fo.write("\t".join(cols) + "\n")
        for r in filas:
            fo.write("\t".join(f"{r[c]:.2f}" if isinstance(r[c], float) else str(r[c] if r[c] is not None else "")
                               for c in cols) + "\n")


def main():
    OUT.mkdir(exist_ok=True)
    anot, ft, fg = anotar()
    muestras, conteos = leer_tabla()
    meta = leer_meta()

    # tabla por ASV
    cols = list(next(iter(anot.values())).keys())
    with open(OUT / "anotacion_por_ASV.tsv", "w") as fo:
        fo.write("\t".join(cols) + "\n")
        for a in anot.values():
            fo.write("\t".join(str(a[c] if a[c] is not None else "") for c in cols) + "\n")

    # perfiles (una categoria por ASV; ambigua y no_asignada explicitas)
    escribir_perfil(OUT / "perfil_FT_lifestyle_submuestra.tsv", muestras,
                    perfil(muestras, conteos, anot, "FT_primary_lifestyle", "FT_categoria"))
    escribir_perfil(OUT / "perfil_FG_gremio_submuestra.tsv", muestras,
                    perfil(muestras, conteos, anot, "FG_guild", "FG_categoria"))
    escribir_perfil(OUT / "perfil_FG_trofico_submuestra.tsv", muestras,
                    perfil(muestras, conteos, anot, "FG_trophicMode", "FG_categoria"))

    # QC
    pm = qc(muestras, conteos, anot, meta)
    escribir_tsv(OUT / "qc_anotacion_submuestra.tsv", pm)
    escribir_tsv(OUT / "qc_anotacion_parcela.tsv", agregar(pm, "ParcelaUID"))
    escribir_tsv(OUT / "qc_anotacion_cobertura.tsv", agregar(pm, "Cobertura"))

    # concordancia entre bases
    cruce = collections.Counter((a["FT_categoria"], a["FG_categoria"]) for a in anot.values())
    with open(OUT / "concordancia_FT_FG.tsv", "w") as fo:
        fo.write("FT_categoria\tFG_categoria\tn_ASV\n")
        for (a, b), n in sorted(cruce.items()):
            fo.write(f"{a}\t{b}\t{n}\n")

    # resumen global
    tot = len(anot)
    cft = collections.Counter(a["FT_categoria"] for a in anot.values())
    cfg = collections.Counter(a["FG_categoria"] for a in anot.values())
    rfg = collections.Counter(a["FG_rango_soporte"] for a in anot.values() if a["FG_rango_soporte"])
    R = sum(sum(v) for v in conteos.values())
    r_ft = sum(sum(v) for asv, v in conteos.items() if anot[asv]["FT_categoria"] == "informativa")
    r_fg = sum(sum(v) for asv, v in conteos.items() if anot[asv]["FG_categoria"] == "informativa")

    with open(OUT / "version_bases.txt", "w") as fo:
        fo.write(f"fecha anotacion: {date.today()}\n\n")
        fo.write("FungalTraits (Polme et al. 2020, Fungal Diversity 105:1-16)\n")
        fo.write("  archivo: FungalTraits_MOESM4.xlsx (suplemento oficial, Springer)\n")
        fo.write(f"  generos en base: {len(ft)}\n  sha256: {sha(BASES / 'FungalTraits_MOESM4.xlsx')}\n")
        fo.write("  rango de asignacion: GENERO (unico rango que ofrece la base)\n\n")
        fo.write("FUNGuild (Nguyen et al. 2016, Fungal Ecology 20:241-248)\n")
        fo.write("  base: funguild_db_2.php (stbates.org), descargada en esta fecha\n")
        fo.write(f"  registros: {sum(len(v) for v in fg.values())}\n  sha256: {sha(BASES / 'funguild_db.json')}\n")
        fo.write("  rango de asignacion: jerarquico (especie > genero > familia > orden > clase > filo)\n\n")
        fo.write(f"taxonomia de entrada: UNITE (SINTAX conf 0.8), {tot} ASVs\n\n")
        fo.write("RESUMEN\n")
        fo.write(f"  FungalTraits  informativa {cft['informativa']} ({100*cft['informativa']/tot:.1f}% ASVs, "
                 f"{100*r_ft/R:.1f}% lecturas)  ambigua {cft['ambigua']}  no_asignada {cft['no_asignada']}\n")
        fo.write(f"  FUNGuild      informativa {cfg['informativa']} ({100*cfg['informativa']/tot:.1f}% ASVs, "
                 f"{100*r_fg/R:.1f}% lecturas)  ambigua {cfg['ambigua']}  no_asignada {cfg['no_asignada']}\n")
        fo.write(f"  FUNGuild rango de soporte: {dict(rfg)}\n")

    print((OUT / "version_bases.txt").read_text())


if __name__ == "__main__":
    sys.exit(main())
