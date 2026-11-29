"""Additional source-free tests whose local S crosses a luminal surface."""
from pathlib import Path
import json
from self_wave import simulate
runs=[]
for s,a,r in ((.30,.07,.25),(.85,.03,.875)):
    d=simulate(3,a,.001,110,2e-9,128,1,s); d['root']=r
    d['crossing_samples']=sum(x['Smin']<r<x['Smax'] for x in d['curve'])
    runs.append(d); print({k:v for k,v in d.items() if k not in ('initial','final','curve')},flush=True)
    Path(__file__).with_name('root_results.json').write_text(json.dumps({'status':'SOURCE_FREE_ROOT_CROSSINGS','runs':runs},indent=2))
