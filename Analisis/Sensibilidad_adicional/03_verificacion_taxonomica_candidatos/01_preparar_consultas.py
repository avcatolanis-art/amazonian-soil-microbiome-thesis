"""Selecciona las variantes dominantes de cada género candidato (Tabla S27) en su
cobertura asociada (las que suman >= 80 % de sus lecturas allí, máximo 3) y
escribe las consultas FASTA para BLAST. Uso: python3 01_preparar_consultas.py RUTA_Datos"""
import sys, csv, collections
D = sys.argv[1]
cand = {'ITS2': {'Leucocoprinus':'Bosque','Starmerella':'Bosque','Peroneutypa':'Bosque','Malassezia':'Bosque','Montagnula':'Cacao','Pseudocoleophoma':'Cacao','Pseudopithomyces':'Cacao','Agaricus':'Cacao','Arachnion':'Cacao','Robillarda':'Cacao','Curvularia':'Cacao','Pyrenochaetopsis':'Cacao','Knufia':'Cacao','Nigrospora':'Cacao','Lasiodiplodia':'Cacao','Polyporus':'Cacao','Kazachstania':'Caucho','Apiotrichum':'Caucho','Ochroconis':'Caucho','Chloridium':'Caucho','Virgaria':'Caucho'},
        '16S': {'Terracidiphilus':'Bosque','Rhodovastum':'Cacao','Acidisphaera':'Cacao','Aquisphaera':'Cacao','Candidatus Nitrotoga':'Caucho','Dolosigranulum':'Caucho','Noviherbaspirillum':'Caucho','Nocardioides':'Caucho'}}
files = {'ITS2': ('01_ITS2/ASV_tax_tesis_UNITE.tsv', '01_ITS2/ASV_table_tesis.tsv'), '16S': ('02_16S/ASV_tax_tesis_SILVA.tsv', '02_16S/ASV_table_tesis.tsv')}
with open('seleccion_variantes.tsv', 'w', encoding='utf-8') as res:
    res.write('Marcador\tGenero\tCobertura\tVariantes_del_genero\tVariantes_consultadas\tPct_lecturas_cubiertas\n')
    for m, (tx, tb) in files.items():
        gen, seq = {}, {}
        for r in csv.DictReader(open(f'{D}/{tx}', encoding='utf-8'), delimiter='\t'):
            g = r['Genus'].replace('g__', '').strip()
            if g in cand[m]: gen[r['ASV_ID']] = g; seq[r['ASV_ID']] = r['sequence']
        reads = collections.defaultdict(collections.Counter)
        with open(f'{D}/{tb}', encoding='utf-8') as fh:
            cols = fh.readline().rstrip('\n').split('\t')[1:]
            for line in fh:
                p = line.rstrip('\n').split('\t')
                if p[0] not in gen: continue
                g = gen[p[0]]
                reads[g][p[0]] += sum(float(v) for c, v in zip(cols, p[1:]) if c.startswith(cand[m][g]))
        with open(f'consulta_{m}.fasta', 'w', encoding='utf-8') as fa:
            for g in cand[m]:
                c = reads[g]; T = sum(c.values()); acc = 0; k = 0
                for a, v in c.most_common():
                    if k >= 3 or (acc >= 0.8 * T and k > 0): break
                    k += 1; acc += v
                    fa.write(f'>{m}|{g}|{a[:10]}|{100*v/T:.1f}\n{seq[a]}\n')
                res.write(f'{m}\t{g}\t{cand[m][g]}\t{len(c)}\t{k}\t{100*acc/T:.1f}\n')
