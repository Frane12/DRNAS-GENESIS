"""Read exact source catalog entries and construct NHC dimensional tasks.
Seed metadata is provenance, not certified physical truth.
"""
import argparse,csv,io,json,zipfile
from pathlib import Path
from ym_research import ARCH,sha
from nhc import ROOT
from ym_dimension import inputs
NAME='DRNAS_YM127_univerzalna_jezgra.zip'
def catalog():
 p=ARCH/NAME;pin=json.loads((ROOT/'ym_archive_pins.json').read_text())[NAME]
 if sha(p)!=pin:raise ValueError('archive digest mismatch')
 with zipfile.ZipFile(p) as z:
  def table(n):return list(csv.DictReader(io.StringIO(z.read(n).decode()),delimiter='\t'))
  objects=table('objects.tsv');relations=table('relations.tsv')
  definitions=table('definitions.tsv')+table('derived.tsv')
 return {'source_archive':NAME,'sha256':pin,'status':'UNVERIFIED_SEEDS','objects':objects,'relations':relations,'definitions':definitions}
def task_for(identifier):
 c=catalog();matches=[x for x in c['definitions'] if x['id']==identifier]
 if len(matches)!=1:raise ValueError('unknown or ambiguous definition id')
 r=matches[0];fs=[[x.split('^')[0],int(x.split('^')[1])] for x in r['formula'].split('*')]
 dims={r['id']:[int(r[k]) for k in 'MLTIKNJ'] for r in c['objects']}
 task={'dimensions':{k:dims[k] for k,e in fs},'factors':fs,'expected':list(map(int,r['dimension'].split(',')))};inputs(task);return task
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--definition');p.add_argument('--list',action='store_true');a=p.parse_args()
 if bool(a.definition)==a.list:p.error('choose --definition ID or --list')
 if a.definition:print(json.dumps(task_for(a.definition),indent=2))
 else:
  c=catalog();print(json.dumps({k:v for k,v in c.items() if k!='definitions'},indent=2))
