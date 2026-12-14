"""Replay the three original FT31-J archives, no new time evolution."""
import argparse, hashlib, io, json, zipfile, sys
from pathlib import Path
import numpy as np
from local_band05 import Grid,row
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'SIGNED-WINDOW65'))
from check65 import HASH,TIMES

def main():
    a=argparse.ArgumentParser()
    a.add_argument('--root',required=True,type=Path);a.add_argument('--out',required=True,type=Path)
    opt=a.parse_args();rows=[];operator=[]
    for tag,digest in HASH.items():
        path=opt.root/f'ft31j-{tag}.zip'
        with path.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==digest
        with zipfile.ZipFile(path) as z:
            names=sorted(s for s in z.namelist() if s.endswith('.npz') and any(f'{t:.5f}' in s for t in TIMES))
            assert len(names)==8
            g=Grid(128 if tag=='n128fine' else 96)
            for i,name in enumerate(names):
                with np.load(io.BytesIO(z.read(name)),allow_pickle=False) as dat:
                    n=int(dat['n']);nu=float(dat['nu']);t=float(dat['t']);v=dat['V']/n**3
                assert n==g.n and abs(t-TIMES[i])<1e-8 and abs(nu-.003)<1e-12
                assert np.max(abs(v-g.proj(v)))<1e-10
                if i==3:
                    err=g.N(v)-g.adv(v);operator.append(float(np.sqrt(g.ip(err,err))))
                    assert operator[-1]<1e-8
                for K,L in [(4,20),(6,30),(8,40),(8,48)]:
                    rows.append(dict(tag=tag,t=t,**row(g,v,K,L,nu)))
                print('NS05_ARCHIVE',tag,t,flush=True)
    assert len(rows)==96
    groups=[]
    for tag in HASH:
        for K,L in [(4,20),(6,30),(8,40),(8,48)]:
            rr=[r for r in rows if r['tag']==tag and r['K']==K and r['Lambda']==L]
            groups.append(dict(tag=tag,K=K,Lambda=L,n=len(rr),max_abs_uv=max(abs(r['normalized_uv']) for r in rr),
                min_signed_uv=min(r['normalized_uv'] for r in rr),max_signed_uv=max(r['normalized_uv'] for r in rr),
                max_cap_ratio=max(r['cap_ratio'] for r in rr)))
    pairs=[]
    for kind,a,b in [('time','n96','n96fine'),('space','n96fine','n128fine')]:
        for K,L in [(4,20),(6,30),(8,40),(8,48)]:
            aa=[r for r in rows if r['tag']==a and r['K']==K and r['Lambda']==L];bb=[r for r in rows if r['tag']==b and r['K']==K and r['Lambda']==L]
            assert all(x['t']==y['t'] for x,y in zip(aa,bb)) and len(aa)==len(bb)==8
            pairs.append(dict(kind=kind,K=K,Lambda=L,max_abs=max(abs(x['normalized_uv']-y['normalized_uv']) for x,y in zip(aa,bb)),
                sign_flips=sum(x['normalized_uv']*y['normalized_uv']<0 and min(abs(x['normalized_uv']),abs(y['normalized_uv']))>1e-12 for x,y in zip(aa,bb))))
    out=dict(scope='96 same-field periodic work decompositions at 24 archived states; no new evolution or R3 inference',
             rows=rows,groups=groups,paired=pairs,max_defect=max(r['defect'] for r in rows),
             max_operator=max(operator),global_R3='OPEN')
    opt.out.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('NS05_FINAL',json.dumps({k:v for k,v in out.items() if k!='rows'}),flush=True)
if __name__=='__main__':main()
