"""Depuración final autorizada. --aplicar escribe una sola versión; sin argumento solo diagnostica.
No conserva tablas previas ni secuencias descartadas. El registro contiene IDs, razones y cantidades.
"""
from pathlib import Path
import pandas as pd
import numpy as np
import hashlib,json,sys,re
from datetime import datetime

ROOT=Path(__file__).resolve().parents[1]
LOG=ROOT/'03_control_calidad'
RANKS=['Kingdom','Phylum','Class','Order','Family','Genus','Species']
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def fasta(p):
 out={};name=None
 for line in p.read_text(encoding='utf8').splitlines():
  if line.startswith('>'):
   name=line[1:].split()[0]
   assert name not in out,('FASTA_ID_duplicado',name)
   out[name]=''
  elif line.strip():out[name]+=line.strip().upper()
 return out
def tsv(p):return pd.read_csv(p,sep='\t',index_col=0,keep_default_na=False)
def mdtable(df):
 rows=[list(df.columns)]+df.astype(str).values.tolist()
 return '\n'.join(['| '+' | '.join(rows[0])+' |','| '+' | '.join(['---']*len(rows[0]))+' |']+['| '+' | '.join(r)+' |' for r in rows[1:]])

if (LOG/'registro_depuracion.json').exists():
 print('La depuración ya se ejecutó. Para verificar utilice 03_validar_tablas.py; no se repite sobre datos depurados.')
 sys.exit(0)
files=[f for f in ROOT.rglob('*') if f.is_file() and f.suffix in ('.tsv','.fasta')]
before={str(f.relative_to(ROOT)):sha(f) for f in files}
meta=tsv(ROOT/'00_metadata/metadata_tesis.tsv');soil=tsv(ROOT/'00_metadata/fisicoquimicos_parcela.tsv')
assert len(meta)==45 and meta.ParcelaUID.nunique()==9 and len(soil)==9
results={};events=[];samples=[];steps=[];maps=[];conflicts=[]
for marker,folder,taxname in [('ITS2','01_ITS2','ASV_tax_tesis_ALTERNATIVA_dada2_unite.tsv'),('16S','02_16S','ASV_tax_tesis_SILVA.tsv')]:
 d=ROOT/folder;tab=tsv(d/'ASV_table_tesis.tsv');tax=tsv(d/taxname);seq=fasta(d/'ASV_seqs_tesis.fasta')
 assert not tab.index.duplicated().any() and not tax.index.duplicated().any()
 assert set(tab.index)==set(seq) and set(tab.columns)<=set(meta.index)
 assert (tab.values>=0).all() and np.equal(tab.values,np.floor(tab.values)).all()
 rawcounts=tab.sum();rawrich=(tab>0).sum();work=tab.copy()
 def step(label,old,new):
  steps.append({'marcador':marker,'etapa':label,'filas_antes':len(old),'filas_despues':len(new),'muestras_antes':old.shape[1],'muestras_despues':new.shape[1],'lecturas_antes':int(old.to_numpy().sum()),'lecturas_despues':int(new.to_numpy().sum())})
 def remove_rows(ids,reason):
  global work
  ids=sorted(set(ids)&set(work.index))
  for i in ids:events.append({'marcador':marker,'ASV_ID_origen':i,'motivo':reason,'lecturas_retiradas_en_etapa':int(work.loc[i].sum())})
  nxt=work.drop(index=ids);step(reason,work,nxt);work=nxt
 if marker=='16S':
  remove_rows([i for i in work.index if not 400<=len(seq[i])<=550],'longitud_fuera_400_550_pb')
  ft=tax.reindex(work.index).fillna('');org=ft[RANKS].apply(lambda c:c.str.contains('chloroplast|mitochond',case=False,regex=True)).any(axis=1)
  remove_rows(ft.index[org],'organelos')
  ft=tax.reindex(work.index).fillna('')
  remove_rows(ft.index[~ft.Kingdom.eq('Bacteria')],'sin_asignacion_confirmada_Bacteria')
 else:
  remove_rows(set(work.index)-set(tax.index),'sin_region_ITS2_y_taxonomia_UNITE_disponibles')
  remove_rows(tax.index[~tax.Kingdom.eq('k__Fungi')],'sin_asignacion_confirmada_Fungi')
  assert all(tax.loc[i,'sequence'].upper() in seq[i] for i in work.index)
 counts_after_asv=work.sum();excluded=list(counts_after_asv[counts_after_asv<1000].index)
 nxt=work.drop(columns=excluded);step('muestras_menos_1000_lecturas_validas',work,nxt);work=nxt
 remove_rows(work.index[work.sum(axis=1)==0],'sin_lecturas_tras_excluir_muestras')
 tax=tax.loc[work.index].copy()
 if marker=='ITS2':
  # Secuencias de ITSx ya presentes en la taxonomía. Identidad exacta, sin alineamiento ni LULU.
  tax['sequence']=tax.sequence.str.upper();groups=tax.groupby('sequence',sort=True).groups
  target={old:hashlib.md5(s.encode('ascii')).hexdigest() for s,ids in groups.items() for old in ids}
  nxt=work.groupby(pd.Index([target[i] for i in work.index],name='ASV_ID'),sort=True).sum()
  assert (nxt.sum()==work.sum()).all()
  records=[];finalseq={}
  for s,ids in groups.items():
   new=target[ids[0]];g=tax.loc[list(ids)];row={'ASV_ID':new};agrees=True
   for rank in RANKS:
    values=set(g[rank]);agrees=agrees and len(values)==1 and '' not in values
    row[rank]=next(iter(values)) if agrees else ''
   same=all(g[c].nunique()==1 for c in RANKS)
   # No inventar un bootstrap para la clasificación consensuada.
   row['confidence']=float(g.confidence.iloc[0]) if len(g)==1 else ''
   row['confidence_origen_min']=float(pd.to_numeric(g.confidence).min())
   row['n_ASV_origen']=len(g);row['taxonomia_reconciliada']='no' if same else 'si';row['sequence']=s
   records.append(row);finalseq[new]=s
   for old in ids:
    maps.append({'ASV_ID_origen':old,'ASV_ID_final':new,'longitud_amplicon_origen':len(seq[old]),'longitud_ITS2_final':len(s),'lecturas_conservadas':int(work.loc[old].sum()),'tamano_grupo_identico':len(ids)})
   if not same:conflicts.append({'ASV_ID_final':new,'n_ASV_origen':len(ids),'linaje_final':';'.join(row[c] for c in RANKS),'IDs_origen':';'.join(ids)})
  tax=pd.DataFrame(records).set_index('ASV_ID').loc[nxt.index]
  step('consolidar_identidad_ITS2_100_por_ciento',work,nxt);work=nxt;seq=finalseq
 else:seq={i:seq[i] for i in work.index};tax=tax.loc[work.index]
 work.index.name=tax.index.name='ASV_ID'
 assert list(work.index)==list(tax.index) and set(work.index)==set(seq)
 assert all(tax.loc[i,'sequence'].upper()==seq[i] for i in work.index)
 assert len(set(seq.values()))==len(seq)
 assert (work.sum(axis=1)>0).all() and (work.sum()>=1000).all()
 assert meta.loc[work.columns].ParcelaUID.nunique()==9
 for s in tab.columns:
  valid=s in work.columns
  samples.append({'marcador':marker,'SampleID':s,'Cobertura':meta.loc[s,'Cobertura'],'ParcelaUID':meta.loc[s,'ParcelaUID'],'lecturas_entrada':int(rawcounts[s]),'lecturas_tras_filtros_ASV':int(counts_after_asv[s]),'lecturas_finales':int(work[s].sum()) if valid else 0,'ASV_entrada':int(rawrich[s]),'unidades_finales':int((work[s]>0).sum()) if valid else 0,'estado':'conservada' if valid else 'excluida','motivo':'menos_1000_lecturas_validas' if not valid else '','alerta':'baja_profundidad_y_dominancia_sensibilidad' if s=='Bosque_P3_R4' and marker=='16S' else ''})
 results[marker]={'table':work,'tax':tax,'seq':seq,'dir':d,'excluded':excluded,'reads_input':int(tab.to_numpy().sum())}

its=set(results['ITS2']['table'].columns);bac=set(results['16S']['table'].columns);paired=its&bac
newmeta=meta.loc[[s for s in meta.index if s in its|bac]].copy()
for marker,ss in [('ITS2',its),('16S',bac)]:
 newmeta['tiene_'+marker]=['si' if s in ss else 'no' for s in newmeta.index]
 newmeta['lecturas_'+marker]=[int(results[marker]['table'][s].sum()) if s in ss else 0 for s in newmeta.index]
 newmeta['alerta_'+marker]=['baja_profundidad_y_dominancia_sensibilidad' if marker=='16S' and s=='Bosque_P3_R4' else '' for s in newmeta.index]
newmeta['en_ambos']=['si' if s in paired else 'no' for s in newmeta.index]
design=[]
for uid,g in meta.groupby('ParcelaUID',sort=True):
 ss=set(g.index);design.append({'ParcelaUID':uid,'Cobertura':g.Cobertura.iloc[0],'submuestras_diseno':5,'ITS2_final':len(ss&its),'16S_final':len(ss&bac),'pares_final':len(ss&paired)})
design=pd.DataFrame(design);assert (design[['ITS2_final','16S_final','pares_final']]>0).all().all()
assert design.groupby('Cobertura').size().eq(3).all()
summary={m:{'unidades':len(r['table']),'muestras':r['table'].shape[1],'lecturas':int(r['table'].to_numpy().sum()),'lecturas_min':int(r['table'].sum().min()),'lecturas_max':int(r['table'].sum().max()),'muestras_excluidas':r['excluded']} for m,r in results.items()}
summary.update(metadata_filas=len(newmeta),pares=len(paired),parcelas=9,grupos_ITS2_identicos=sum(len(ids)>1 for ids in groups.values()),grupos_taxonomia_reconciliada=len(conflicts))
print(json.dumps(summary,indent=2,ensure_ascii=False));print(design.to_string(index=False));print(pd.DataFrame(steps).to_string(index=False))
if '--aplicar' not in sys.argv:sys.exit(0)

# Todas las validaciones anteriores se realizan en memoria antes de reemplazar archivos.
LOG.mkdir(exist_ok=True)
for marker,r in results.items():
 r['table'].to_csv(r['dir']/'ASV_table_tesis.tsv',sep='\t')
 r['tax'].to_csv(r['dir']/('ASV_tax_tesis_UNITE.tsv' if marker=='ITS2' else 'ASV_tax_tesis_SILVA.tsv'),sep='\t')
 (r['dir']/'ASV_seqs_tesis.fasta').write_text(''.join('>'+i+'\n'+r['seq'][i]+'\n' for i in r['table'].index),encoding='ascii')
newmeta.to_csv(ROOT/'00_metadata/metadata_tesis.tsv',sep='\t')
pd.DataFrame(samples).to_csv(LOG/'muestras_depuracion.tsv',sep='\t',index=False)
pd.DataFrame(events).to_csv(LOG/'ASV_excluidas.tsv',sep='\t',index=False)
pd.DataFrame(maps).to_csv(LOG/'correspondencia_ITS2.tsv',sep='\t',index=False)
pd.DataFrame(conflicts).to_csv(LOG/'taxonomia_ITS2_reconciliada.tsv',sep='\t',index=False)
pd.DataFrame(steps).to_csv(LOG/'balance_depuracion.tsv',sep='\t',index=False)
design.to_csv(LOG/'diseno_final.tsv',sep='\t',index=False)
# Eliminar únicamente las dos taxonomías ITS2 sustituidas, en el directorio autorizado.
for name in ['ASV_tax_tesis_ALTERNATIVA_dada2_unite.tsv','ASV_tax_tesis_SINTAX.tsv']:
 path=(ROOT/'01_ITS2'/name).resolve();assert path.parent==(ROOT/'01_ITS2').resolve();path.unlink()
outputs=[f for dd in ['00_metadata','01_ITS2','02_16S'] for f in (ROOT/dd).iterdir() if f.is_file()]
record={'fecha':datetime.now().isoformat(),'criterios':{'min_lecturas_validas':1000,'16S_longitud_pb':[400,550],'ITS2':'region extraida disponible y Fungi; consolidacion exacta de secuencia','LULU_ITS2':False,'LULU_16S':'heredado de tabla fuente; sin segunda curacion; parametros historicos no disponibles','rarefaccion_ejecutada':False},'resumen':summary,'sha256_entrada':before,'sha256_final':{str(f.relative_to(ROOT)):sha(f) for f in outputs}}
(LOG/'registro_depuracion.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf8')
print('DEPURACION APLICADA sin respaldos ni matrices alternativas.')
