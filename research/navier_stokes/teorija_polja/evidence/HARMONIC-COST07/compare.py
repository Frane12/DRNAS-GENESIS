"""Convergence diagnostics; a different passage count remains visible."""
import json
from pathlib import Path
import sys

def compare(root,base,space,step):
    refs=[json.loads((root/key/'summary.json').read_text()) for key in (base,space,step)]
    a,b,c=refs
    assert a['dt']==b['dt']==2*c['dt'] and a['grid']==c['grid']<b['grid']
    assert len({(r['nu'],r['a'],r['eps']) for r in refs})==1
    assert len({r['hash'] for r in refs})==3
    report={'cases':[base,space,step],'counts':[len(r['levels']) for r in refs],
            'note':'Absolute differences on matching levels only. No continuum certification.'}
    for key,other in [('space',b),('step',c)]:
        report[key]=[]
        for x,y in zip(a['levels'],other['levels']):
            assert abs(x['L']-y['L'])<1.e-10
            report[key].append({k:abs(x['full'][k]-y['full'][k]) for k in
                ('end','loss','weighted_time','weighted_energy','Bp','stretch2','residual')})
    print(json.dumps(report,indent=2,allow_nan=False))
    (root/(base+'-comparison.json')).write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')

if __name__=='__main__':
    compare(Path(sys.argv[1]),*sys.argv[2:])
