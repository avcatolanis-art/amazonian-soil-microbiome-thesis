"""Figuras S18–S20 de la tesis: árboles consenso de MrBayes enraizados con el grupo externo,
nombres de especie en cursiva, variantes de la tesis en rojo y PP >= 0,70 en los nodos.
Uso: python 07_figuras_tesis.py"""
import os
import re
import importlib.util

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BASE = os.path.dirname(os.path.abspath(__file__))
SAL = f'{BASE}/figuras_tesis'
os.makedirs(SAL, exist_ok=True)

src = open(f'{BASE}/06_resumir_arboles.py', encoding='utf-8').read()
ns = {'__file__': f'{BASE}/06_resumir_arboles.py'}
exec(src.split('filas = []')[0], ns)
leer_contre = ns['leer_contre']

EXT = {'F1_Knufia': ['Exophiala'], 'F2_Lasiodiplodia': ['Phyllosticta'], 'F3_Ochroconis': ['Verruconis_gallopava', 'Verruconis_calidifluminalis'],
       'B1_Aquisphaera': ['Gemmata'], 'B2_Terracidiphilus': ['Bryobacter'], 'B3_Acetobacteraceae': ['Rhodospirillum']}
plt.rcParams.update({'font.family': 'DejaVu Sans', 'mathtext.fontset': 'dejavusans', 'font.size': 6.5})


def etiqueta(nombre):
    if nombre.startswith('TESIS'):
        m = re.match(r'TESIS_(.+?)_([0-9a-f]{6})_(\d+)_(\d)pct', nombre)
        gen, asv, a, b = m.groups()
        g = gen.replace('_', r'\ ')
        return 'ASV ' + asv + ' — $\\it{' + g + '}$ (' + a + ',' + b + ' %)', True
    partes = nombre.split('_')
    acc = '_'.join(partes[-3:-1]) if partes[-1].isdigit() else partes[-1]
    sp = ' '.join(partes[:2])
    sp_math = sp.replace(' ', r'\ ')
    return '$\\it{' + sp_math + '}$  ' + acc, False


def coordenadas(arbol):
    hojas = arbol.get_terminals()
    y = {h: i for i, h in enumerate(hojas)}
    x = arbol.depths()
    if not max(x.values()):
        x = arbol.depths(unit_branch_lengths=True)

    def ypos(c):
        if c in y:
            return y[c]
        v = [ypos(h) for h in c.clades]
        y[c] = (min(v) + max(v)) / 2
        return y[c]
    ypos(arbol.root)
    return x, y


def dibujar(ax, grupo, titulo):
    import glob
    arbol = leer_contre(glob.glob(f'{BASE}/{grupo}/*.con.tre')[0])
    ext = [h for h in arbol.get_terminals() if any(h.name.startswith(e) for e in EXT[grupo])]
    try:
        arbol.root_with_outgroup(ext if len(ext) > 1 else ext[0])
    except Exception:
        arbol.root_with_outgroup(ext[0])
    arbol.ladderize(reverse=True)
    x, y = coordenadas(arbol)
    xmax = max(x.values())
    for c in arbol.find_clades():
        for h in c.clades:
            ax.plot([x[c], x[c]], [y[c], y[h]], color='black', lw=0.6)
            ax.plot([x[c], x[h]], [y[h], y[h]], color='black', lw=0.6)
    puestos = []
    internos = [c for c in arbol.find_clades() if not c.is_terminal() and c is not arbol.root
                and c.confidence is not None and c.confidence >= 0.70]
    for c in sorted(internos, key=lambda k: -k.confidence):
        if any(abs(y[c] - yy) < 0.9 and abs(x[c] - xx) < xmax * 0.08 for xx, yy in puestos):
            continue
        puestos.append((x[c], y[c]))
        ax.text(x[c] - xmax * 0.004, y[c] - 0.35, f'{c.confidence:.2f}'.replace('.', ','), ha='right', va='bottom', fontsize=5, color='#444444')
    for h in arbol.get_terminals():
        txt, tesis = etiqueta(h.name)
        ax.text(x[h] + xmax * 0.01, y[h], txt, va='center', fontsize=6.2,
                color='#C00000' if tesis else 'black', fontweight='bold' if tesis else 'normal')
    n = len(arbol.get_terminals())
    esc = 0.05 if xmax < 0.5 else (0.1 if xmax < 1.5 else 0.5)
    ax.plot([0, esc], [n + 0.3, n + 0.3], color='black', lw=0.8)
    ax.text(esc / 2, n + 0.9, f'{esc:g}'.replace('.', ','), ha='center', va='top', fontsize=5.5)
    ax.set_xlim(-xmax * 0.02, xmax * 1.75)
    ax.set_ylim(n + 1.6, -1.2)
    ax.axis('off')
    ax.set_title(titulo, loc='left', fontsize=7.5)
    return n


def figura(paneles, archivo, ancho=5.8):
    tam = []
    import glob
    for g, _ in paneles:
        tam.append(len(leer_contre(glob.glob(f'{BASE}/{g}/*.con.tre')[0]).get_terminals()) + 3)
    alto = 0.105 * sum(tam) + 0.25 * len(paneles)
    fig, axs = plt.subplots(len(paneles), 1, figsize=(ancho, alto), gridspec_kw={'height_ratios': tam})
    if len(paneles) == 1:
        axs = [axs]
    for ax, (g, t) in zip(axs, paneles):
        dibujar(ax, g, t)
    fig.tight_layout(h_pad=0.6)
    fig.savefig(f'{SAL}/{archivo}', dpi=300)
    plt.close(fig)
    print(archivo, f'{ancho:.1f} x {alto:.1f} in')


figura([('F1_Knufia', r'A. $\it{Knufia}$ (cacao), ITS2'), ('F3_Ochroconis', r'B. «$\it{Ochroconis}$» (caucho), ITS2')], 'Figura_S18_filogenias_hongos.png')
figura([('F2_Lasiodiplodia', r'$\it{Lasiodiplodia}$ (cacao), ITS2')], 'Figura_S19_filogenia_Lasiodiplodia.png')
figura([('B1_Aquisphaera', r'A. $\it{Aquisphaera}$ (cacao), 16S rRNA'), ('B2_Terracidiphilus', r'B. $\it{Terracidiphilus}$ (bosque), 16S rRNA'),
        ('B3_Acetobacteraceae', r'C. $\it{Acidisphaera}$ y $\it{Rhodovastum}$ (cacao), 16S rRNA')], 'Figura_S20_filogenias_bacterias.png')
