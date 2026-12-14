"""Recompute the simultaneous peaks of the three frozen NS02 runs."""
import json, hashlib, zipfile, argparse
from pathlib import Path
import numpy as np
EXPECTED={
 '128-200':'dab9cb2a4a0a15138e1acb90878f2e345b4b4d77757b3ed07f96660784223124',
 '128-400':'46db6c3f64936989d93995de0c1a00a7091f493a6a2f5a43de0c4cf1106352ee',
 '160-200':'20a4f1825ce642ef43b254826c919b20a538fd826df24643fb9e7eca461b031e'}
def audit(root):
    reports={}
    curves={}
    for tag,sha in EXPECTED.items():
        path=root/(tag+'.zip')
        assert hashlib.sha256(path.read_bytes()).hexdigest()==sha
        with zipfile.ZipFile(path) as a:
            assert a.testzip() is None
            raw=json.loads(a.read('nested-'+tag+'.json'))
        n,steps=map(int,tag.split('-'))
        prev=None
        summary=[]
        pairs=[]
        for m in raw['report']:
            k=m['K']
            rows=raw['series'][str(k)]
            assert len(rows)==steps+1 and all(r['K']==k and r['n']==n and r['steps']==steps for r in rows)
            a={key:np.array([r[key] for r in rows]) for key in ('t','r','rdot','E','A','B','margin','cost','rate')}
            curves[tag,k]=a
            t,r,E,A=a['t'],a['r'],a['E'],a['A']
            assert np.max(abs(t-np.arange(steps+1)*(2/steps)))<1e-14
            assert np.max(abs(r-A/(a['B']+.01**2/(16*k))))<1e-14
            assert np.all(np.diff(E)<0) and np.min(a['margin'])>=-1e-10
            assert np.max(abs(a['cost']-a['rate']*r-a['rdot']-a['margin']))<1e-13
            assert r.max()==m['max_r'] and t[r.argmax()]==m['t_max'] and r[-1]==m['last_r']
            summary.append(dict(K=k,r_max=float(r.max()),t_r=float(t[r.argmax()]),r_end=float(r[-1]),
                             A_max=float(A.max()),t_A=float(t[A.argmax()]),A_end=float(A[-1])))
            if prev is not None:
                assert np.array_equal(a['B'],prev['A'])
                p=prev['r']*r
                dp=prev['rdot']*r+prev['r']*a['rdot']
                u=prev['r'].max()*r.max()
                pairs.append(dict(K=k//2,product_of_peaks=float(u),synchronous_peak=float(max(p)),
                     t_product=float(t[p.argmax()]),fraction=float(p.max()/u),
                     t_r_difference=float(t[r.argmax()]-t[prev['r'].argmax()]),
                     balance_error=float(max(abs(np.diff(p)-np.diff(t)*(dp[1:]+dp[:-1])/2)))))
            prev=a
        reports[tag]=dict(digest=sha,energy_loss=float(1-E[-1]/E[0]),summary=summary,pairs=pairs)
    pairs=[]
    for k in (8,16,32):
        r=curves['128-200',k]['r']
        s=curves['160-200',k]['r']
        f=curves['128-400',k]['r']
        pairs.append(dict(K=k,max_time_abs=float(max(abs(r-f[::2]))),max_space_abs=float(max(abs(r-s))),
                          relative_space_peak_change=float(s.max()/r.max()-1)))
    return dict(run=49370531745,status='success',global_R3='OPEN',scope='sampled T3 maxima only',reports=reports,paired=pairs)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--root',type=Path,default=Path('ns02'))
    d=audit(p.parse_args().root)
    Path('audit02.json').write_text(json.dumps(d,indent=2,allow_nan=False)+'\n')
    print('NS02_AUDIT',d['reports']['160-200']['pairs'])
