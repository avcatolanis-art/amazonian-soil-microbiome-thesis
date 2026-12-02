"""Validación de los archivos finales; lectura solamente salvo informe de control."""
from pathlib import Path
import pandas as pd,numpy as np,json,hashlib
ROOT=Path(__file__).resolve().parents[1];LOG=ROOT/'03_control_calidad'
reg=json.loads((LOG/'registro_depuracion.json').read_text(encoding='utf8'))
def fasta(p):
 r={};i=None
 for line in p.read_text().splitlines():
  if line.startswith('>'):
   i=line[1:];assert i not in r;r[i]=''
  else:r[i]+=line
 return r
meta=pd.read_csv(ROOT/'00_metadata/metadata_tesis.tsv',sep='\t',index_col=0,keep_default_na=False)
soil=pd.read_csv(ROOT/'00_metadata/fisicoquimicos_parcela.tsv',sep='\t',index_col=0)
sm=pd.read_csv(LOG/'muestras_depuracion.tsv',sep='\t',keep_default_na=False)
ds=pd.read_csv(LOG/'diseno_final.tsv',sep='\t')
assert len(meta)==44 and len(soil)==9 and not meta.index.duplicated().any()
tables={};checks=[]
for marker,folder,tn in [('ITS2','01_ITS2','ASV_tax_tesis_UNITE.tsv'),('16S','02_16S','ASV_tax_tesis_SILVA.tsv')]:
 d=ROOT/folder;t=pd.read_csv(d/'ASV_table_tesis.tsv',sep='\t',index_col=0)
 tx=pd.read_csv(d/tn,sep='\t',index_col=0,keep_default_na=False);s=fasta(d/'ASV_seqs_tesis.fasta')
 assert list(t.index)==list(tx.index)==list(s)
 assert t.index.is_unique and t.columns.is_unique and len(set(s.values()))==len(s)
 assert all(tx.loc[i,'sequence']==s[i] and set(s[i])<=set('ACGT') for i in t.index)
 assert np.isfinite(t.values).all() and (t.values>=0).all() and np.equal(t.values,np.floor(t.values)).all()
 assert (t.sum(axis=1)>0).all() and (t.sum()>=1000).all()
 assert set(t.columns)==set(meta.index[meta['tiene_'+marker]=='si'])
 assert np.equal(meta.loc[t.columns,'lecturas_'+marker].to_numpy(),t.sum().to_numpy()).all()
 actual=meta.loc[t.columns].groupby('ParcelaUID').size()
 assert len(actual)==9 and actual.to_dict()==ds.set_index('ParcelaUID')[marker+'_final'].to_dict()
 assert len(t)==reg['resumen'][marker]['unidades'] and int(t.values.sum())==reg['resumen'][marker]['lecturas']
 assert tx.Kingdom.eq('k__Fungi' if marker=='ITS2' else 'Bacteria').all()
 if marker=='16S':
  assert all(400<=len(v)<=550 for v in s.values())
  assert not tx[['Kingdom','Phylum','Class','Order','Family','Genus','Species']].astype(str).apply(lambda c:c.str.contains('chloroplast|mitochond',case=False)).any().any()
 else:
  assert all(hashlib.md5(v.encode()).hexdigest()==i for i,v in s.items())
  mapping=pd.read_csv(LOG/'correspondencia_ITS2.tsv',sep='\t')
  assert set(mapping.ASV_ID_final)==set(t.index)
  assert np.equal(mapping.groupby('ASV_ID_final').lecturas_conservadas.sum().reindex(t.index).to_numpy(),t.sum(axis=1).to_numpy()).all()
  assert mapping.ASV_ID_origen.is_unique and len(mapping)==9695
 tables[marker]=t
 checks.append(marker+': conteos, IDs, FASTA, taxonomia, metadata, filtros y balance correctos')
its=set(tables['ITS2'].columns);bac=set(tables['16S'].columns)
assert set(meta.index)==its|bac and set(meta.index[meta.en_ambos=='si'])==its&bac and len(its&bac)==38
for uid,g in meta.groupby('ParcelaUID'):
 for col in soil.columns[5:]:
  assert np.allclose(pd.to_numeric(g[col]),float(soil.loc[uid,col])),(uid,col)
for marker,g in sm.groupby('marcador'):
 assert set(g.loc[g.estado=='conservada','SampleID'])==set(tables[marker].columns)
 assert g.loc[g.estado=='excluida','lecturas_tras_filtros_ASV'].lt(1000).all()
 assert int(g.lecturas_finales.sum())==int(tables[marker].to_numpy().sum())
for rel,expected in reg['sha256_final'].items():assert hashlib.sha256((ROOT/rel).read_bytes()).hexdigest()==expected,rel
assert not (ROOT/'01_ITS2/ASV_tax_tesis_SINTAX.tsv').exists()
assert not (ROOT/'01_ITS2/ASV_tax_tesis_ALTERNATIVA_dada2_unite.tsv').exists()
checks+=['44 IDs en metadata; 38 pares; 9 parcelas y 3 parcelas por cobertura','Valores fisicoquimicos preservados y correspondencia por parcela correcta','Huellas SHA256 y registro de exclusiones coinciden con los archivos finales','Un solo conjunto de conteos por marcador, sin rarefaccion ni transformacion']
result={'estado':'VALIDACION_ESTRUCTURAL_CORRECTA','controles':checks,'limites':['No constituye validacion de contaminacion ni reejecucion del pipeline FASTQ.','Bosque_P3_R4 se conserva con alerta de sensibilidad.','LULU de 16S es heredado; no se reconstruyeron sus parametros historicos.']}
(LOG/'validacion_final.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf8')
print(json.dumps(result,ensure_ascii=False,indent=2))
