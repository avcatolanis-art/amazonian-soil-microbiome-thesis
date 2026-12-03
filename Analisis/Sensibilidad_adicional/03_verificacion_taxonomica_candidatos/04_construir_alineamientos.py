"""Construye un alineamiento por grupo: variantes de la tesis + secuencias tipo del género,
géneros vecinos y grupo externo (bases NCBI de material tipo). Alinea con MAFFT, añade las
variantes como fragmentos y recorta a la región cubierta por ellas."""
import subprocess, re, os, sys, shutil
from collections import defaultdict
BL = os.environ.get('BLASTDBCMD') or shutil.which('blastdbcmd') or 'blastdbcmd'
BASE = os.path.dirname(os.path.abspath(__file__)); Q = os.path.dirname(BASE)
GRUPOS = {
 'F1_Knufia': ('ITS', ['Knufia'], {'Knufia': 99, 'Bradymyces': 3, 'Incumbomyces': 2, 'Neostrelitziana': 1, 'Trichomerium': 3, 'Arthrocladium': 2}, {'Exophiala': 2}),
 'F2_Lasiodiplodia': ('ITS', ['Lasiodiplodia'], {'Lasiodiplodia': 99, 'Diplodia': 99, 'Botryosphaeria': 4, 'Dothiorella': 3, 'Neofusicoccum': 3}, {'Phyllosticta': 2}),
 'F3_Ochroconis': ('ITS', ['Ochroconis'], {'Scolecobasidium': 99, 'Verruconis': 99, 'Sympoventuria': 4}, {'Venturia': 2}),
 'B1_Aquisphaera': ('16S', ['Aquisphaera'], {'Aquisphaera': 9, 'Paludisphaera': 9, 'Singulisphaera': 9, 'Tundrisphaera': 9, 'Isosphaera': 9, 'Tautonia': 2, 'Telmatocola': 2}, {'Gemmata': 2}),
 'B2_Terracidiphilus': ('16S', ['Terracidiphilus'], {'Occallatibacter': 9, 'Alloacidobacterium': 9, 'Bryocella': 9, 'Paracidobacterium': 9, 'Terriglobus': 3, 'Edaphobacter': 3, 'Granulicella': 3, 'Acidobacterium': 2, 'Acidicapsa': 2, 'Silvibacterium': 2, 'Acidipila': 2, 'Telmatobacter': 2}, {'Bryobacter': 1}),
 'B3_Acetobacteraceae': ('16S', ['Acidisphaera', 'Rhodovastum'], {'Acidisphaera': 9, 'Rhodovastum': 9, 'Acidibrevibacterium': 9, 'Granulibacter': 2, 'Acetobacter': 3, 'Roseomonas': 3, 'Rhodopila': 2, 'Acidiphilium': 3, 'Acidocella': 3, 'Acidicaldus': 2}, {'Rhodospirillum': 2}),
}
def leer_fasta(t):
    d = {}; k = None
    for l in t.splitlines():
        if l.startswith('>'): k = l[1:].strip(); d[k] = ''
        elif k: d[k] += l.strip().upper()
    return d
def nombre(s): return re.sub(r'[^A-Za-z0-9]+', '_', s).strip('_')[:60]
for g, (db, objetivo, vecinos, externo) in GRUPOS.items():
    dbn = 'ITS_RefSeq_Fungi' if db == 'ITS' else '16S_ribosomal_RNA'
    tit = [l.rstrip('\n').split('\t', 1) for l in open(f'{BASE}/titulos_{db}.tsv', encoding='utf-8')]
    usar = []; cont = defaultdict(int)
    for acc, t in tit:
        gen = t.split()[0]
        for dic in (vecinos, externo):
            if gen in dic and cont[gen] < dic[gen]:
                cont[gen] += 1; usar.append((acc, t))
    seqs = {}
    for acc, t in usar:
        s = subprocess.run([BL, '-db', dbn, '-entry', acc, '-outfmt', '%s'], capture_output=True, text=True).stdout.strip()
        sp = ' '.join(t.split()[:2]); seqs[nombre(f'{sp}_{acc}')] = s
    q = leer_fasta(open(f'{Q}/consulta_{"ITS2" if db=="ITS" else "16S"}.fasta', encoding='utf-8').read())
    qs = {}
    for k, s in q.items():
        m, gen, asv, pct = k.split('|')
        if gen.split()[-1] in objetivo or gen in objetivo:
            qs[nombre(f'TESIS_{gen}_{asv[:6]}_{pct}pct')] = s
    d = f'{BASE}/{g}'; os.makedirs(d, exist_ok=True)
    open(f'{d}/ref.fasta', 'w', encoding='utf-8').write(''.join(f'>{k}\n{v}\n' for k, v in seqs.items()))
    open(f'{d}/tesis.fasta', 'w', encoding='utf-8').write(''.join(f'>{k}\n{v}\n' for k, v in qs.items()))
    ref_aln = subprocess.run(['mafft', '--auto', '--quiet', f'{d}/ref.fasta'], capture_output=True, text=True).stdout
    open(f'{d}/ref.aln', 'w', encoding='utf-8').write(ref_aln)
    full = subprocess.run(['mafft', '--quiet', '--addfragments', f'{d}/tesis.fasta', '--keeplength', f'{d}/ref.aln'], capture_output=True, text=True).stdout
    aln = leer_fasta(full)
    cols = [i for i in range(len(next(iter(aln.values())))) if any(aln[k][i] not in '-N' for k in qs)]
    ini, fin = min(cols), max(cols)
    rec = {k: v[ini:fin + 1] for k, v in aln.items()}
    keep = [i for i in range(fin - ini + 1) if any(v[i] != '-' for v in rec.values())]
    rec = {k: ''.join(v[i] for i in keep) for k, v in rec.items()}
    rec = {k: v for k, v in rec.items() if sum(c != '-' for c in v) >= 0.5 * len(keep)}
    open(f'{d}/alineamiento.fasta', 'w', encoding='utf-8').write(''.join(f'>{k}\n{v}\n' for k, v in rec.items()))
    print(f'{g}: {len(rec)} taxa ({len([k for k in rec if k.startswith("TESIS")])} de la tesis), {len(keep)} posiciones; refs por género: {dict(cont)}')
