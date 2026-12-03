"""Lee los árboles consenso de MrBayes (.con.tre), resume la ubicación de cada variante de la
tesis y dibuja cada árbol en PNG con las variantes resaltadas.
Para cada variante informa:
  - el clado más pequeño que la une con al menos una secuencia tipo (géneros que contiene y PP);
  - el clado más pequeño que la une con el género asignado en la tesis (PP y géneros intrusos).
Uso: python 06_resumir_arboles.py"""
import glob
import os
import re

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from Bio import Phylo

BASE = os.path.dirname(os.path.abspath(__file__))
OBJETIVO = {'F1_Knufia': ['Knufia'], 'F2_Lasiodiplodia': ['Lasiodiplodia'], 'F3_Ochroconis': ['Scolecobasidium'],
            'B1_Aquisphaera': ['Aquisphaera'], 'B2_Terracidiphilus': ['Occallatibacter'],
            'B3_Acetobacteraceae': ['Acidisphaera', 'Rhodovastum']}


def genero(nombre):
    return nombre.split('_')[0]


def pp(clado):
    c = clado.confidence
    if c is None and clado.comment:
        m = re.search(r'prob=([0-9.eE+-]+)', clado.comment)
        c = float(m.group(1)) if m else None
    return c


def leer_contre(ruta):
    """Convierte el .con.tre de MrBayes (con anotaciones [&...]) a Newick con la PP como etiqueta."""
    from io import StringIO
    txt = open(ruta, encoding='utf-8').read()
    trad = dict(re.findall(r'^\s*(\d+)\s+([^,;\s]+)[,;]?\s*$', txt.split('translate', 1)[1].split(';', 1)[0], re.M))
    arbol = re.search(r'tree\s+\S+\s*=\s*(?:\[&[UR]\]\s*)?(.+?);', txt, re.S).group(1)
    arbol = re.sub(r'\)\[&prob=([0-9.eE+-]+)[^\]]*\]', r')\1', arbol)
    arbol = re.sub(r'\[&[^\]]*\]', '', arbol)
    arbol = re.sub(r'(?<=[(,])(\d+)(?=[:,)])', lambda m: trad.get(m.group(1), m.group(1)), arbol)
    return Phylo.read(StringIO(arbol + ';'), 'newick')


filas = []
for d in sorted(glob.glob(f'{BASE}/[FB][0-9]_*')):
    if not os.path.isdir(d):
        continue
    g = os.path.basename(d)
    archivos = glob.glob(f'{d}/*.con.tre')
    if not archivos:
        filas.append((g, '—', 'sin árbol', '', '', '', ''))
        continue
    arbol = leer_contre(archivos[0])
    hojas = arbol.get_terminals()
    for q in [h for h in hojas if h.name.startswith('TESIS')]:
        camino = arbol.get_path(q)[::-1]
        cercano = None
        for clado in camino[1:]:
            refs = [h.name for h in clado.get_terminals() if not h.name.startswith('TESIS')]
            if refs:
                cercano = (sorted({genero(r) for r in refs}), pp(clado), len(refs))
                break
        con_objetivo = None
        for clado in camino[1:]:
            refs = [h.name for h in clado.get_terminals() if not h.name.startswith('TESIS')]
            if any(genero(r) in OBJETIVO[g] for r in refs):
                otros = sorted({genero(r) for r in refs} - set(OBJETIVO[g]))
                con_objetivo = (pp(clado), otros, len(refs))
                break
        filas.append((g, q.name,
                      ', '.join(cercano[0]) if cercano else '—',
                      f'{cercano[1]:.2f}' if cercano and cercano[1] is not None else '—',
                      f'{con_objetivo[0]:.2f}' if con_objetivo and con_objetivo[0] is not None else '—',
                      ', '.join(con_objetivo[1]) if con_objetivo and con_objetivo[1] else 'ninguno',
                      str(con_objetivo[2]) if con_objetivo else '—'))
    n = len(hojas)
    fig = plt.figure(figsize=(11, max(6, 0.26 * n)))
    ax = fig.add_subplot(1, 1, 1)
    for c in arbol.find_clades():
        if c.confidence is None:
            c.confidence = pp(c)
    Phylo.draw(arbol, axes=ax, do_show=False,
               label_colors=lambda nm: 'red' if nm.startswith('TESIS') else 'black',
               branch_labels=lambda c: (f'{c.confidence:.2f}' if c.confidence and not c.is_terminal() and c.confidence >= 0.5 else ''))
    ax.set_title(f'{g} — consenso bayesiano (PP ≥ 0,50 en las ramas); en rojo, variantes de la tesis', fontsize=10)
    for t in ax.texts:
        t.set_fontsize(7)
    fig.tight_layout()
    fig.savefig(f'{BASE}/{g}_arbol.png', dpi=130)
    plt.close(fig)

with open(f'{BASE}/resumen_filogenias.tsv', 'w', encoding='utf-8') as f:
    f.write('Grupo\tVariante_tesis\tGeneros_del_clado_mas_cercano\tPP_clado_cercano'
            '\tPP_clado_con_genero_tesis\tOtros_generos_en_ese_clado\tReferencias_en_ese_clado\n')
    for r in filas:
        f.write('\t'.join(r) + '\n')
for r in filas:
    print(' | '.join(r))
