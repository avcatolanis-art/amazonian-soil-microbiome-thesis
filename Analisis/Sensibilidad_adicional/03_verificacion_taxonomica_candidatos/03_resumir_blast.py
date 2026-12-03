"""Resume el XML de BLAST: mejor hit por variante, % de identidad, cobertura de la consulta
y si el género asignado en la tesis coincide con el de las secuencias de referencia.
Umbrales de género: ITS 94,3 % (Vu et al., 2019); 16S 94,5 % (Yarza et al., 2014).
Uso: python3 03_resumir_blast.py res_ITS2.xml res_16S.xml > resultados_blast.tsv"""
import re
import sys
import xml.etree.ElementTree as ET

UMBRAL = {'ITS2': 94.3, '16S': 94.5}
CORTE = r' (ITS region|internal transcribed|strain|culture|isolate|voucher|CBS|NBRC|DSM|JCM|ATCC|16S|small subunit|genes? for|clone)'


def especie(defl):
    d = re.sub(r'^(Uncultured |uncultured )', '', defl)
    return re.split(CORTE, d)[0].strip()


print('Marcador\tGenero_tesis\tVariante\tPct_lecturas_genero\tMejor_hit\tIdentidad_%\tCobertura_%'
      '\tGeneros_empatados_en_el_mejor_hit\tGenero_coincide\tDiagnostico')
for xmlf in sys.argv[1:]:
    root = ET.parse(xmlf).getroot()
    for it in root.iter('Iteration'):
        q = it.findtext('Iteration_query-def')
        qlen = int(it.findtext('Iteration_query-len'))
        m, g, asv, pct = q.split('|')
        hits = []
        for h in it.iter('Hit'):
            hsp = h.find('Hit_hsps/Hsp')
            ident = int(hsp.findtext('Hsp_identity'))
            alen = int(hsp.findtext('Hsp_align-len'))
            qf, qt = int(hsp.findtext('Hsp_query-from')), int(hsp.findtext('Hsp_query-to'))
            hits.append((100 * ident / alen, 100 * (abs(qt - qf) + 1) / qlen, especie(h.findtext('Hit_def'))))
        if not hits:
            print(f'{m}\t{g}\t{asv}\t{pct}\t—\t\t\t\tNO\tsin referencias similares')
            continue
        buenos = [x for x in hits if x[1] >= 80] or hits
        top = max(buenos, key=lambda x: x[0])
        empate = sorted({x[2].split()[0].strip('[]') for x in buenos if top[0] - x[0] < 0.5})
        objetivo = g.split()[-1] if g.startswith('Candidatus') else g
        coincide = any(objetivo.lower() == e.lower() for e in empate)
        solo = coincide and len(empate) == 1
        if coincide and top[0] >= UMBRAL[m] and top[1] >= 80:
            diag = 'confirmado' if solo else 'compatible (empata con otros géneros)'
        elif coincide:
            diag = 'coincide con identidad baja'
        else:
            diag = 'NO coincide'
        print(f'{m}\t{g}\t{asv}\t{pct}\t{top[2]}\t{top[0]:.1f}\t{top[1]:.0f}\t{", ".join(empate)}\t'
              f'{"SÍ" if coincide else "NO"}\t{diag}')
