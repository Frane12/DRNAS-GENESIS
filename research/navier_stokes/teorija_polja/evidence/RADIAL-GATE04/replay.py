"""Frozen T3 states only: all occupied radii vs dyadic cap and RAW08 signed RHS."""
import hashlib,io,json,sys,zipfile
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'RAW-SHELL-NS01'))
from shell01 import Grid
CASES={'96-80':'3db5cfbb3ff8c3aa03af24964eaeee335bf26db0456df74b183db486b0e65060','96-160':'b7c3f79a8280985acc9ee9a9709696d8ad1b93b2fec8ca283a9d6bcf39cbc6df','128-80':'34c507117537debb92bd2caf628b3235b94a30ba756b05c62df2e617893ba98e'}
def main():
    root=Path(sys.argv[1]); rows=[]
    for tag,digest in CASES.items():
        p=root/(tag+'.zip')
        with p.open('rb') as f: assert hashlib.file_digest(f,'sha256').hexdigest()==digest
        with zipfile.ZipFile(p) as z:
            assert z.testzip() is None
            names=sorted(n for n in z.namelist() if n.endswith('.npz')); assert len(names)==3
            for name in names:
                with np.load(io.BytesIO(z.read(name)),allow_pickle=False) as dat:
                    u=dat['v']; n=int(dat['n']); nu=float(dat['nu']); t=float(dat['t']); dt=float(dat['dt'])
                g=Grid(n); assert u.shape==g.k.shape and np.max(abs(g.proj(u)-u))<1e-10
                N=g.nonlin(u); Na=g.adv(u); E=g.shell(u,u)/2; J=g.shell(u,N); x=np.arange(len(E),dtype=float)
                R=N-nu*g.x*u; op=float(np.sqrt(g.shell(N-Na,N-Na).sum())); assert op<1e-8
                assert abs(J.sum())<1e-8; tail=np.cumsum(E[::-1])[::-1]; rad=np.sqrt(x)
                for m in (2,4,8,16):
                    ids=np.flatnonzero((rad>=m)&(E>0)); assert len(ids)>0
                    i=int(ids[np.argmax(rad[ids]*tail[ids])]); allcap=float(rad[i]*tail[i]); dyadic=max(float(k*tail[k*k]) for k in (m*2**j for j in range(len(E).bit_length())) if k*k<len(E))
                    assert dyadic>0 and dyadic<=allcap*(1+1e-12) and allcap<=2*dyadic*(1+1e-12)
                    V=np.clip((x/i-1)/3,0,1)-(x>=i/4)/16; Z=float(V@E); P=float(V@(J-2*nu*x*E)+(31/32)*nu*i*Z)
                    Vg=np.clip((g.x/i-1)/3,0,1)-(g.x>=i/4)/16
                    direct=float(g.shell(Vg*u,R).sum()+(31/32)*nu*i*Z); defect=abs(P-direct); assert defect<1e-8
                    rows.append(dict(tag=tag,n=n,dt=dt,t=t,m=m,K=float(rad[i]),all_over_dyadic=allcap/dyadic,all_cap=allcap,dyadic_cap=dyadic,P_rho=P,balance_defect=defect,operator_defect=op))
    assert len(rows)==36
    result=dict(scope='9 frozen periodic fields; discrete radial comparison only',rows=rows,max_ratio=max(r['all_over_dyadic'] for r in rows),max_balance_defect=max(r['balance_defect'] for r in rows),max_operator_defect=max(r['operator_defect'] for r in rows),global_R3='OPEN')
    Path(__file__).with_name('replay.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print('RADIAL_GATE_REPLAY',json.dumps({k:v for k,v in result.items() if k!='rows'}))
if __name__=='__main__':main()
