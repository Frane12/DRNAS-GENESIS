"""Exact geometrical census; no conclusion concerning exterior coercivity."""
import json,collections,hashlib
from fractions import Fraction as Q
from pathlib import Path
p=Path('/tmp/ab2/manifest');assert hashlib.sha256(p.read_bytes()).hexdigest()=='3f7a335b84b6c7631742cacc5343dfcd11cf72f5221ff79b2b9268790b4b22c5';C=Path('/tmp/ab2/raw/count/cells.json');assert hashlib.sha256(C.read_bytes()).hexdigest()=='31f9dc02545b547f96c6ea08de80512b2c217e0990369d340adc0c70c711aafa';D=json.loads(C.read_text())['cells'];ids={tuple(x['id']):x for x in D};R=Q(165)**2;region={}
for k,c in ids.items():
 a,b,d,e=map(lambda x:Q(float.fromhex(x)),c['box']);region[k]='interior' if b*b+e*e<R else 'exterior' if a*a+d*d>R else 'boundary'
counts=collections.Counter();cs=collections.defaultdict(set);folders=set();hc=collections.Counter();paths=[]
for l in p.read_text().splitlines():
 name=l.split('  ',1)[1];paths.append(name);parts=name.split('/')
 if parts[:2]==['count','ports']:
  k=tuple(map(int,parts[-1][:-4].split('_')));assert k in region;counts[region[k]]+=1;cs[region[k]].add(k);folders.add(parts[2])
 elif parts[:2]==['count','holds']:
  k=tuple(map(int,parts[-1][:-4].split('_')));assert k in region;hc[region[k]]+=1
assert len(paths)==len(set(paths));out={'cells':dict(collections.Counter(region.values())),'ports':dict(counts),'cells_with_ports':{k:len(v)for k,v in cs.items()},'folders':len(folders),'holds':dict(hc),'manifest_files':len(paths),'generated_elimination_outputs_named':[n for n in paths if '/DONE' in n or 'global_leaf' in n or 'schur' in n.lower() or 'negative_pivots' in n or (n.startswith('count/') and n.endswith('index.json'))],'status':'exact geometric and manifest census, not B.29/B.30 or M3 coverage'}
Path('/tmp/ab2/port_census.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
