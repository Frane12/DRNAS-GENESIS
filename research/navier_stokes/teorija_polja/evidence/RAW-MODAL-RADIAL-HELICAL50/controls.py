import json, numpy as np
from modal_audit import Grid,diag,ip,init
from pathlib import Path
root=Path(__file__).parent
p=Grid(32)
rows=[]
for eps in [1,-1]:
    a=np.zeros((p.n,p.n,p.n,3),complex)
    for k,v in [((2,1,0),(-1,2,1)),((2,-1,0),(1,2,eps)),((1,0,2),(0,.25,0)),((1,0,-2),(0,.25,0))]:
        a[tuple(np.array(k)%p.n)]=np.array(v)/(2j);a[tuple(-np.array(k)%p.n)]=np.array(v)/(-2j)
    r=diag(p,a,.02);r['case']='PDF47 A' if eps==1 else 'PDF47 B';r['expected_Pprime']=(-2039 if eps==1 else 30217)/336
    rows.append(r);print(r['case'],r['P'],r['Fprime'],r['parts'],'expected',r['expected_Pprime'])
# Dense random 3D spectral controls: independent of sparse panel; exact conjugate symmetry.
for seed in [49111,49112,49113]:
    rng=np.random.default_rng(seed);a=np.zeros((p.n,p.n,p.n,3),complex)
    for ix in np.argwhere((p.s>0)&(p.s<=36)):
        k=p.k[tuple(ix)];q=tuple(-k%p.n)
        if tuple(ix)>q:continue
        v=rng.normal(size=3)+1j*rng.normal(size=3);v-=k*np.dot(k,v)/np.dot(k,k);v*=np.exp(-np.dot(k,k)/12)
        a[tuple(ix)]=v;a[q]=v.conj()
    a/=np.sqrt(ip(a,a));r=diag(p,a,.005);r['case']='dense '+str(seed);r['t']=0;rows.append(r)
    for _ in range(8):a=p.rk(a,.005,.005)
    r=diag(p,a,.005);r['case']='dense '+str(seed);r['t']=.04;rows.append(r)
    print(r['case'],r['Fprime'],r['parts'],r['amplitude_capacity']/r['total_capacity'])
(root/'controls.json').write_text(json.dumps(rows,indent=2,allow_nan=False))
