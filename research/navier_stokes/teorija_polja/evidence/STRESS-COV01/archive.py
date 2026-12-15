"""Replay the three frozen NS09 panels; no new evolution."""
import argparse,hashlib,io,json,sys,zipfile
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'RAW-SHELL-NS01'))
from shell01 import Grid
cases={'96-80':'3db5cfbb3ff8c3aa03af24964eaeee335bf26db0456df74b183db486b0e65060','96-160':'b7c3f79a8280985acc9ee9a9709696d8ad1b93b2fec8ca283a9d6bcf39cbc6df','128-80':'34c507117537debb92bd2caf628b3235b94a30ab756b05c62df2e617893ba98e'}
def replay(g,v,Ks,tag,t,dt,old):
    u=g.inv(v);flat=u.reshape(3,-1);R=flat@flat.T/flat.shape[1];T=float(np.trace(R))
    assert abs(T-2*old['E'])<1e-8*max(1.,T)
    N=g.nonlin(v);Na=g.adv(v)
    op=float(np.sqrt(g.shell(N-Na,N-Na).sum()))
    assert op<1e-8*max(1.,np.sqrt(g.shell(N,N).sum()))
    force=np.sum(abs(N)**2,axis=0)
    a=np.einsum('i...,ij,j...->...',g.k,R,g.k)/g.safe
    cap=g.x*np.maximum(a,0)*np.maximum(T-a,0)
    violation=float(max(0.,np.max(force-cap)))
    assert violation<1e-9*max(1.,float(force.max()))
    cancel=float(g.shell(v,N).sum());assert abs(cancel)<1e-8*max(1.,T)
    rows=[]
    for K in Ks:
        W=np.clip((g.x/K**2-1)/3,0,1);B=g.x>=(K/2)**2;H=W-B/16.-15./16
        prod=(v.conj()*N).real.sum(axis=0)*g.wt
        J=float(np.sum(H*prod));orig=float(np.sum((W-B/16.)*prod))
        test=float(np.sqrt(np.sum(np.sum(abs(v)**2,axis=0)*g.wt*(g.x<(2*K)**2))))
        bound=float(test*np.sqrt(np.sum(H*H*cap*g.wt)));actual=float(test*np.sqrt(np.sum(H*H*force*g.wt)))
        prior=float(test*T*np.sqrt(np.sum(H*H*g.x*g.wt)))
        tol=1e-9*max(1.,bound)
        assert abs(J-orig)<tol and abs(J)<=actual+tol and actual<=bound+tol and bound<=prior+tol
        rows.append(dict(tag=tag,n=g.n,t=t,dt=dt,K=K,J=J,bound=bound,old=prior,cap_ratio=bound/prior if prior else 0.,work_ratio=abs(J)/bound if bound else 0.,operator_defect=op,cancel=abs(cancel),violation=violation,anisotropy=float(np.linalg.norm(R-np.eye(3)*T/3)**2/T**2) if T else 0.))
    return rows
def main():
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--out',type=Path,required=True);args=p.parse_args()
    rows=[]
    for tag,digest in cases.items():
        path=args.root/(tag+'.zip')
        with path.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==digest
        with zipfile.ZipFile(path) as z:
            assert z.testzip() is None
            name=[x for x in z.namelist() if x.endswith('spatial09.json')];assert len(name)==1
            old=json.loads(z.read(name[0]))
            names=sorted(x for x in z.namelist() if x.endswith('.npz'));assert len(names)==3
            for name in names:
                with np.load(io.BytesIO(z.read(name)),allow_pickle=False) as d:
                    v=d['v'];n=int(d['n']);t=float(d['t']);dt=float(d['dt']);nu=float(d['nu'])
                g=Grid(n);assert v.shape==g.k.shape and abs(nu-.003)<1e-12
                match=[r for r in old['rows'] if abs(r['t']-t)<1e-12];assert len(match)==1
                rows.extend(replay(g,v,[4,6,8],tag,t,dt,match[0]))
    assert len(rows)==27
    summary=dict(rows=len(rows),states=9,max_operator=max(r['operator_defect'] for r in rows),max_cancel=max(r['cancel'] for r in rows),max_violation=max(r['violation'] for r in rows),cap_ratio_range=[min(r['cap_ratio'] for r in rows),max(r['cap_ratio'] for r in rows)],max_work_ratio=max(r['work_ratio'] for r in rows),scope='archived T3 instantaneous operator replay; no new DNS, no continuous estimate',global_R3='OPEN')
    args.out.write_text(json.dumps(dict(summary=summary,rows=rows),indent=2)+'\n')
    print('STRESS_COV01_FINAL',json.dumps(summary),flush=True)
if __name__=='__main__':main()
