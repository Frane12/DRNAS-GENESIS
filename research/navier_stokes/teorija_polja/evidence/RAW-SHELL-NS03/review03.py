"""Cross-run checks for downloaded NS03 archives. Call with the five DNS JSON files."""
import json,sys
from pathlib import Path
import numpy as np
from power03 import measure
def review(files):
    cases=[]
    cmp=[]
    by={}
    for file in files:
        d=json.loads(Path(file).read_text())
        name,n,count=d['case'],d['n'],d['steps']
        by[name,n]=d
        assert d['end']==2 and d['adv']<1e-8
        m=measure(d)
        case=dict(field=name,n=n,steps=count,dt=d['dt'],velocity=m['velocity'],vorticity=m['vorticity'],
              loss_error=m['loss_error'],E_end=m['E_end'],A=m['summary'][0]['A'],C=m['summary'][0]['C'],
              P=m['summary'][0]['P'],r8=m['summary'][0]['r'],r16=m['summary'][0]['s'],
              overlap=m['summary'][0]['overlap'],max_defect=max(x['max_defect'] for x in d['summary']),
              max_adv_error=m['adv'],flux=[])
        for f in m['flux']:
            k=f['K']
            rr=d['series'][str(min(k,16))]
            assert len(rr)==count+1
            j=np.array([r['J' if k<32 else 'J_hi'] for r in rr])
            v=np.array([r['visc' if k<32 else 'visc_hi'] for r in rr])
            t=np.array([r['t'] for r in rr])
            assert max(abs(t-np.arange(count+1)*d['dt']))<1e-14
            assert np.all(np.diff([r['E'] for r in rr])<0)
            for x in rr:
                assert abs(x['r']*x['s']-x['P'])<1e-13
                assert abs(x['dp']-x['gain']+x['gap']+x['damping'])<1e-10
            neg=np.flatnonzero(j< -1e-10)
            windows=[[float(t[z[0]]),float(t[z[-1]])] for z in np.split(neg,np.flatnonzero(np.diff(neg)>1)+1) if len(z)]
            case['flux'].append(dict(K=k,t_peak=f['t_peak'],half=f['t_half'],net=f['from_peak']['J'],
                loss=f['from_peak']['visc'],change=f['from_peak']['dA'],defect=f['from_peak']['defect'],
                positive=f['all']['forward'],negative=f['all']['reverse'],negative_samples=windows,min_J=float(min(j))))
        cases.append(case)
    for field in ('reverse','overlap'):
        if (field,96) not in by or (field,128) not in by:continue
        for k in ('8','16'):
            a=by[field,96]['series'][k][::2]
            b=by[field,128]['series'][k]
            assert [r['t'] for r in a]==[r['t'] for r in b]
            cmp.append(dict(field=field,K=int(k),note='dt and grid both change',
                   max_abs={key:max(abs(x[key]-y[key]) for x,y in zip(a,b)) for key in ('r','s','P','J','J_hi','A','C')}))
    return dict(scope='sampled T3 only, N=96 dt=.005 versus N=128 dt=.01 changes both parameters',cases=cases,comparison=cmp)
if __name__=='__main__':
    out=review(sys.argv[1:])
    Path('review03.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    for c in out['cases']:
        print(c['field'],c['n'],'times',c['A']['t'],c['C']['t'],'pair',c['P']['value'],'velocity',c['velocity']['weighted'],'vorticity',c['vorticity']['weighted'])
        print([(f['K'],f['negative_samples'],f['net'],f['loss']) for f in c['flux']])
