#!/usr/bin/env python3
"""
Construye las tablas de la tesis a partir de los procesados originales.

Tesis: variacion del microbioma del suelo tras la conversion de bosque
secundario a cacao y caucho (piedemonte amazonico, Caqueta).
Solo tres coberturas: Bosque secundario, Cacao, Caucho.

Orden de operaciones (importa):
  1. filtrar muestras a las tres coberturas de la tesis
  2. colapsar re-secuenciaciones sumando los runs de una misma muestra biologica
  3. eliminar los ASVs que quedan en cero tras el filtrado
  4. subsetear taxonomia y secuencias a los ASVs que sobreviven

Fuentes:
  ITS2 -> 4.Procesado_ITS2_v3_ASV/           (nf-core/ampliseq, UNITE)
  16S  -> viejo/Organizado/2.renombrados_16S/Procesado/  (ampliseq, SILVA 138.2, LULU)

Uso:  python3 01_construir_tablas_tesis.py [its2|16s|metadata|all]
"""

import re
import sys
from collections import defaultdict, OrderedDict
from pathlib import Path

BASE = Path(__file__).resolve().parents[2]
OUT = BASE / "tesis"

COBERTURAS = ("Bosque", "Cacao", "Caucho")

ITS2_DIR = BASE / "4.Procesado_ITS2_v3_ASV"
S16_DIR = BASE / "viejo/Organizado/2.renombrados_16S/Procesado"


# --------------------------------------------------------------------------
# normalizacion de identificadores
# --------------------------------------------------------------------------
# Los dos marcadores nombran distinto la misma muestra de suelo:
#   ITS2  Bosque_P1_R2_Abr22
#   16S   CAQ01_bosque_p01_rep2_202204_16S
# Ambos se reducen al mismo ID biologico: Bosque_P1_R2
# El sufijo (Abr22 / 202204) es la CORRIDA de secuenciacion, no una fecha de
# muestreo: la misma muestra se re-secuencio en varias corridas.

RE_ITS2 = re.compile(r"^([A-Za-z]+)_P(\d+)_R(\d+)_\w+$")
RE_16S = re.compile(r"^CAQ01_([a-z]+)_p(\d+)_rep(\d+)_")


def id_biologico(nombre, marcador):
    m = (RE_ITS2 if marcador == "its2" else RE_16S).match(nombre)
    if not m:
        return None
    return f"{m.group(1).capitalize()}_P{int(m.group(2))}_R{int(m.group(3))}"


def es_de_tesis(bio_id):
    return bio_id is not None and bio_id.split("_")[0] in COBERTURAS


# --------------------------------------------------------------------------
# nucleo: filtrar + colapsar
# --------------------------------------------------------------------------
def plan_columnas(cabecera, marcador):
    """Devuelve (indices_a_leer, ids_biologicos_ordenados, runs_por_muestra)."""
    grupos = defaultdict(list)
    for i, col in enumerate(cabecera[1:], start=1):
        bio = id_biologico(col, marcador)
        if es_de_tesis(bio):
            grupos[bio].append(i)
    ids = sorted(grupos, key=lambda x: (COBERTURAS.index(x.split("_")[0]), x))
    return grupos, ids


def colapsar_tsv(ruta_tabla, marcador):
    """Lee una ASV table TSV, filtra a coberturas de tesis y colapsa runs."""
    with open(ruta_tabla) as fh:
        cabecera = fh.readline().rstrip("\n").split("\t")
        grupos, ids = plan_columnas(cabecera, marcador)
        filas = OrderedDict()
        for linea in fh:
            campos = linea.rstrip("\n").split("\t")
            asv = campos[0]
            vals = [sum(int(float(campos[i])) for i in grupos[b]) for b in ids]
            if sum(vals):  # descarta ASVs que quedan en cero
                filas[asv] = vals
    return ids, filas, grupos


def colapsar_xlsx(ruta_xlsx, marcador):
    """Igual que colapsar_tsv pero leyendo un .xlsx en streaming (16S/LULU)."""
    import openpyxl

    wb = openpyxl.load_workbook(ruta_xlsx, read_only=True)
    ws = wb.active
    it = ws.iter_rows(values_only=True)
    cabecera = [str(c) for c in next(it)]
    grupos, ids = plan_columnas(cabecera, marcador)
    filas = OrderedDict()
    for fila in it:
        if fila[0] is None:
            continue
        asv = str(fila[0])
        vals = [sum(int(float(fila[i] or 0)) for i in grupos[b]) for b in ids]
        if sum(vals):
            filas[asv] = vals
    wb.close()
    return ids, filas, grupos


def escribir_tabla(destino, ids, filas):
    with open(destino, "w") as fh:
        fh.write("ASV_ID\t" + "\t".join(ids) + "\n")
        for asv, vals in filas.items():
            fh.write(asv + "\t" + "\t".join(map(str, vals)) + "\n")


def subset_taxonomia(origen, destino, asvs):
    n = 0
    with open(origen) as fi, open(destino, "w") as fo:
        fo.write(fi.readline())
        for linea in fi:
            if linea.split("\t", 1)[0] in asvs:
                fo.write(linea)
                n += 1
    return n


def subset_fasta(origen, destino, asvs):
    n = 0
    with open(origen) as fi, open(destino, "w") as fo:
        guardar = False
        for linea in fi:
            if linea.startswith(">"):
                guardar = linea[1:].split()[0] in asvs
                n += guardar
            if guardar:
                fo.write(linea)
    return n


# --------------------------------------------------------------------------
# marcadores
# --------------------------------------------------------------------------
def construir_its2():
    print("[ITS2] leyendo tabla de ASVs ...")
    ids, filas, grupos = colapsar_tsv(ITS2_DIR / "dada2/ASV_table.tsv", "its2")
    d = OUT / "01_ITS2"
    escribir_tabla(d / "ASV_table_tesis.tsv", ids, filas)
    asvs = set(filas)
    n_tax = subset_taxonomia(
        ITS2_DIR / "sintax_vsearch_conf08/ASV_tax_sintax_conf08.tsv",
        d / "ASV_tax_tesis_SINTAX.tsv", asvs)
    n_alt = subset_taxonomia(
        ITS2_DIR / "dada2/ASV_ITS_tax.user.tsv",
        d / "ASV_tax_tesis_ALTERNATIVA_dada2_unite.tsv", asvs)
    n_fa = subset_fasta(ITS2_DIR / "dada2/ASV_seqs.fasta",
                        d / "ASV_seqs_tesis.fasta", asvs)
    print(f"[ITS2] {len(ids)} muestras | {len(filas)} ASVs | "
          f"tax SINTAX {n_tax} | tax alt {n_alt} | fasta {n_fa}")
    return ids, grupos, filas


def construir_16s():
    print("[16S] leyendo tabla LULU (xlsx, puede tardar varios minutos) ...")
    ids, filas, grupos = colapsar_xlsx(
        S16_DIR / "dada2/ASV_table_LULU_curated.xlsx", "16s")
    d = OUT / "02_16S"
    escribir_tabla(d / "ASV_table_tesis.tsv", ids, filas)
    asvs = set(filas)
    n_tax = subset_taxonomia(S16_DIR / "dada2/ASV_tax_species.silva_138_2.tsv",
                             d / "ASV_tax_tesis_SILVA.tsv", asvs)
    n_fa = subset_fasta(S16_DIR / "dada2/ASV_seqs.fasta",
                        d / "ASV_seqs_tesis.fasta", asvs)
    print(f"[16S] {len(ids)} muestras | {len(filas)} ASVs | "
          f"tax {n_tax} | fasta {n_fa}")
    return ids, grupos, filas


# --------------------------------------------------------------------------
# metadatos
# --------------------------------------------------------------------------
# codigo de parcela usado en el archivo de fisicoquimicos
PREFIJO_FQ = {"Bosque": "BB", "Cacao": "CC", "Caucho": "CH"}


def construir_metadata(ids_its2, grupos_its2, ids_16s, grupos_16s):
    fq = {}
    ruta_fq = BASE / "metadata_fisicoquimicos_parcela.tsv"
    with open(ruta_fq) as fh:
        cab = fh.readline().rstrip("\n").split("\t")
        # se conservan las variables edaficas, no las columnas de identificacion
        cols = [c for c in cab if c not in
                ("Parcela UID", "Cobertura", "Origen", "Codigo cobertura",
                 "Parcela ID", "Parcela")]
        idx = [cab.index(c) for c in cols]
        for linea in fh:
            campos = linea.rstrip("\n").split("\t")
            fq[campos[0]] = [campos[i] for i in idx]

    todos = sorted(set(ids_its2) | set(ids_16s),
                   key=lambda x: (COBERTURAS.index(x.split("_")[0]), x))
    destino = OUT / "00_metadata/metadata_tesis.tsv"
    with open(destino, "w") as fo:
        fo.write("\t".join(
            ["SampleID", "Cobertura", "Parcela", "Replica", "ParcelaUID",
             "tiene_ITS2", "tiene_16S", "en_ambos",
             "n_runs_ITS2", "n_runs_16S"] + cols) + "\n")
        for s in todos:
            cob, p, r = s.split("_")
            uid = f"{PREFIJO_FQ[cob]}P0{p[1:]}"
            t_its = s in grupos_its2
            t_16 = s in grupos_16s
            fo.write("\t".join([
                s, cob, p, r, uid,
                "si" if t_its else "no",
                "si" if t_16 else "no",
                "si" if (t_its and t_16) else "no",
                str(len(grupos_its2.get(s, []))),
                str(len(grupos_16s.get(s, []))),
            ] + fq[uid]) + "\n")
    print(f"[META] {len(todos)} muestras -> {destino.name}")

    # copia de los fisicoquimicos tal cual, a nivel parcela
    origen_fq = OUT / "00_metadata/fisicoquimicos_parcela.tsv"
    with open(ruta_fq) as fi, open(origen_fq, "w") as fo:
        cab = fi.readline()
        fo.write(cab)
        for linea in fi:
            if linea.split("\t")[0][:2] in PREFIJO_FQ.values():
                fo.write(linea)
    print(f"[META] fisicoquimicos de las 9 parcelas de tesis -> {origen_fq.name}")


if __name__ == "__main__":
    raise SystemExit("Importador histórico desactivado: las tablas de Datos ya fueron depuradas. Use 03_validar_tablas.py para comprobar el conjunto final. Este importador requiere salidas originales externas y produciría un conjunto previo a la depuración.")
    que = sys.argv[1] if len(sys.argv) > 1 else "all"
    i_ids = i_gr = s_ids = s_gr = None
    if que in ("its2", "all"):
        i_ids, i_gr, _ = construir_its2()
    if que in ("16s", "all"):
        s_ids, s_gr, _ = construir_16s()
    if que == "all":
        construir_metadata(i_ids, i_gr, s_ids, s_gr)
