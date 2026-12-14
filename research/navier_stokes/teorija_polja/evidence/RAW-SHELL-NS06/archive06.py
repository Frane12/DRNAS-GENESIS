"""Replay 16 original FT31-J snapshots plus 8 common-mask fields; no DNS."""
import argparse,hashlib,io,json,zipfile,sys
from pathlib import Path
import numpy as np
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base/'RAW-SHELL-NS05'))
sys.path.insert(0,str(base/'SIGNED-WINDOW65'))
from local_band05 import Grid,row
from check65 import HASH,TIMES
from basis06 import basis,decompose
PAIRS=[(4,20),(6,30),(8,40),(8,48)]
def load(root,tag):
    path=root/f'ft31j-{tag}.zip'
    with path.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==HASH[tag]
    with zipfile.ZipFile(path) as z:
        names=sorted(s for s in z.namelist() if s.endswith('.npz') and any(f'{t:.5f}' in s for t in TIMES))
        assert len(names)==8
        for i,name in enumerate(names):
            with np.load(io.BytesIO(z.read(name)),allow_pickle=False) as dat:
                n=int(dat['n']);nu=float(dat['nu']);t=float(dat['t']);v=dat['V']/n**3
            assert n==(128 if tag=='n128fine' else 96) and abs(t-TIMES[i])<1e-8 and abs(nu-.003)<1e-12
            yield t,nu,v
def main():
    a=argparse.ArgumentParser();a.add_argument('--root',required=True,type=Path);a.add_argument('--out',required=True,type=Path);opt=a.parse_args()
    g=Grid(128);q=Grid(96);rows=[]
    for (t,nu,v),(tn,nun,vn) in zip(load(opt.root,'n128fine'),load(opt.root,'n96fine'),strict=True):
        assert abs(t-tn)<1e-10 and abs(nu-nun)<1e-12
        assert np.max(abs(v-g.proj(v)))<1e-10 and np.max(abs(vn-q.proj(vn)))<1e-10
        vc=v*(np.max(abs(g.k),axis=0)<32)
        for K,L in PAIRS:
            f,c,n=basis(g,v,K,L,nu),basis(g,vc,K,L,nu),basis(q,vn,K,L,nu)
            d=decompose(f,c,n)
            null=decompose(f,f,f);assert null['defect']==0 and null['total']==0
            rows.append(dict(t=t,K=K,Lambda=L,basis_defect=max(x['defect'] for x in (f,c,n)),**d))
        print('NS06_STATE',t,flush=True)
    assert len(rows)==32
    prior=json.loads((base/'RAW-SHELL-NS05'/'log_review05.json').read_text())
    groups=[]
    for K,L in PAIRS:
        rr=[r for r in rows if r['K']==K and r['Lambda']==L]
        flip=lambda x,y:sum(r[x]*r[y]<0 and min(abs(r[x]),abs(r[y]))>1e-12 for r in rr)
        m=max(abs(r['total']) for r in rr)
        old=next(x for x in prior['paired'] if x['kind']=='space' and x['K']==K and x['Lambda']==L)
        assert abs(m-old['max_abs'])<1e-10 and flip('fine','coarse')==old['sign_flips']
        keys=('missing_frozen','adapt_common','shared_frozen','adapt_coarse')
        groups.append(dict(K=K,Lambda=L,n=len(rr),original_sign_flips=flip('fine','coarse'),
          common_sign_flips=flip('common','coarse'),max_total=m,
          sum_abs_components={key:sum(abs(r[key]) for r in rr) for key in keys},
          max_abs_components={key:max(abs(r[key]) for r in rr) for key in keys}))
    out=dict(scope='periodic same-field common mask; not continuum convergence',
             rows=rows,groups=groups,max_defect=max(r['defect'] for r in rows),max_basis=max(r['basis_defect'] for r in rows),global_R3='OPEN')
    opt.out.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('NS06_FINAL',json.dumps({k:v for k,v in out.items() if k!='rows'}),flush=True)
if __name__=='__main__':main()
