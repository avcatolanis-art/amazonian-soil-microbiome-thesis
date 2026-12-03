"""Convierte cada alineamiento a NEXUS con un bloque MrBayes (GTR+I+G, 2 x 4 cadenas, 2.000.000 generaciones)."""
import os, glob
BASE = os.path.dirname(os.path.abspath(__file__))
EXT = {'F1_Knufia': 'Exophiala', 'F2_Lasiodiplodia': 'Phyllosticta', 'F3_Ochroconis': 'Verruconis',
       'B1_Aquisphaera': 'Gemmata', 'B2_Terracidiphilus': 'Bryobacter', 'B3_Acetobacteraceae': 'Rhodospirillum'}
for d in sorted(glob.glob(f'{BASE}/[FB][0-9]_*')):
    if not os.path.isdir(d): continue
    g = os.path.basename(d); seqs = {}; k = None
    for l in open(f'{d}/alineamiento.fasta', encoding='utf-8'):
        l = l.strip()
        if l.startswith('>'): k = l[1:]; seqs[k] = ''
        else: seqs[k] += l
    n = len(next(iter(seqs.values())))
    out = next(t for t in seqs if t.startswith(EXT[g]))
    ngen, sfreq = (10000000, 5000) if g == 'B2_Terracidiphilus' else (2000000, 1000)
    with open(f'{d}/{g}.nex', 'w', encoding='utf-8') as f:
        f.write(f'#NEXUS\nbegin data;\n dimensions ntax={len(seqs)} nchar={n};\n format datatype=dna missing=? gap=-;\n matrix\n')
        for t, s in seqs.items(): f.write(f'  {t} {s}\n')
        f.write(' ;\nend;\n\n')
        f.write('begin mrbayes;\n set autoclose=yes nowarn=yes seed=2026 swapseed=2026;\n'
                f' outgroup {out};\n lset nst=6 rates=invgamma;\n'
                f' mcmc ngen={ngen} samplefreq={sfreq} printfreq=100000 nruns=2 nchains=4 diagnfreq=10000;\n'
                ' sump burninfrac=0.25;\n sumt burninfrac=0.25 contype=allcompat;\nend;\n')
    print(g, len(seqs), 'taxa', n, 'pb; grupo externo', out)
