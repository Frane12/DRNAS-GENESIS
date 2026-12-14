"""NS09: reproduce only missing crossing fields; measured projected force costs on T3."""
import argparse,hashlib,json,sys,zipfile
from pathlib import Path
import numpy as np
base=Path(__file__).resolve().parents[1]
for name in ('RAW-SHELL-NS01','RAW-SHELL-NS03','RAW-SHELL-NS08'):
    sys.path.insert(0,str(base/name))
from shell01 import Grid,check
from pair03 import seed,diag
from temporal08 import CASES

def cost(d,j):
    d=np.asarray(d);j=np.asarray(j)
    return np.divide(j*j,4*d,out=np.zeros_like(d,dtype=float),where=d>0)

def diagnostic(g,u,N,E,T,K,nu):
    row=diag(E,T,nu,K)
    c=nu**2/(16*K);M=row['B']+c;w=row['A']/(row['A']+c/2);p=row['P'];d0=row['s']*(1-w)
    q=1. if p==0 else 1+3*p/d0 if p<=d0 else 4+12*(p-d0)/w
    U,W,H=[np.clip((g.x/z**2-1)/3,0.,1.) for z in (K/2,K,2*K)]
    G=w*H+d0*W-p*U;m=(g.x-q*K*K)*G
    assert m.min()>-1e-9;m=np.maximum(m,0.)
    lo=0
    while 64*(lo+1)**5<K**4:lo+=1
    b=u*(g.x>lo);Nb=g.nonlin(b)
    v=np.sqrt(nu*m/M)*b
    f=np.divide(G,np.sqrt(m),out=np.zeros_like(G),where=m>0)*Nb/(2*np.sqrt(nu*M))
    dd=g.shell(v,v);jj=2*g.shell(v,f);ss=g.shell(f,f)
    D=float(dd.sum());J=float(jj.sum());S=float(ss.sum())
    radial=float(cost(dd,jj).sum());point=float(cost(D,J))
    di=np.sum(abs(v)**2,axis=0)*g.wt
    ji=2*np.sum((v.conj()*f).real,axis=0)*g.wt
    mode=float(cost(di,ji).sum())
    l=row['damping'];e=row['gain']-J
    losses=[radial-point,mode-radial,S-mode]
    tol=1e-9*max(1.,S)
    assert min(losses)>=-tol,(S,losses)
    square=float(g.shell(v-f,v-f).sum())
    defect=max(check(D,row['gap'],1e-8),check(J-D-l+e,row['dp'],1e-8),check(S-square,J-D,1e-8),check(point+sum(losses),S,1e-8))
    return dict(P=p,D=D,J=J,S=S,L=l,remote=e,net=J-D-l,point=point,radial=losses[0],within_shell=losses[1],mode_residual=losses[2],square=square,defect=defect,E=float(E.sum()))

def main():
    a=argparse.ArgumentParser();a.add_argument('--n',type=int,required=True);a.add_argument('--steps',type=int,required=True);a.add_argument('--zip',type=Path,required=True);a.add_argument('--out',type=Path,required=True);a.add_argument('--checkpoints',type=Path,required=True);opt=a.parse_args()
    tag=f'{opt.n}-{opt.steps}'
    with opt.zip.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==CASES[tag]
    with zipfile.ZipFile(opt.zip) as z:
        assert z.testzip() is None
        names=[n for n in z.namelist() if n.endswith('stress04.json')];assert len(names)==1
        old=json.loads(z.read(names[0]))
    g=Grid(opt.n);u=seed(g,'overlap');nu=.003;dt=.8/opt.steps;end=.52;count=round(end/dt)
    assert old['n']==opt.n and abs(old['dt']-dt)<1e-12
    opt.checkpoints.mkdir(parents=True,exist_ok=True)
    rhs=lambda x:g.nonlin(x)-nu*g.x*x
    rows=[];old_errors=[];p_values=[];t_values=[]
    for i in range(count+1):
        t=i*dt;N=g.nonlin(u);E=g.shell(u,u)/2;T=g.shell(u,N)
        oldrow=old['rows'][i];assert abs(oldrow['t']-t)<1e-12
        z=diag(E,T,nu,8);p_values.append(z['P']);t_values.append(t)
        old_errors.append(check(z['P'],oldrow['P'],1e-8));old_errors.append(check(float(E.sum()),oldrow['E_total'],1e-8))
        if .35-1e-12<=t:
            r=diagnostic(g,u,N,E,T,8,nu)
            old_errors.extend([check(r['D'],oldrow['gap'],1e-8),check(r['L'],oldrow['damping'],1e-8),check(r['J'],oldrow['high_signed']+oldrow['diss'],1e-8),check(r['remote'],oldrow['remote'],1e-8)])
            rows.append(dict(t=t,**r))
        if any(abs(t-z)<1e-12 for z in (.40,.45,.50)):
            np.savez_compressed(opt.checkpoints/f'overlap-{tag}-t{t:.3f}.npz',v=u,n=opt.n,nu=nu,t=t,dt=dt,normalization='Fourier coefficients / n^3')
        if i%20==0:print('NS09_STATE',tag,t,z['P'],flush=True)
        if i==count:break
        k1=N-nu*g.x*u;k2=rhs(u+dt*k1/2);k3=rhs(u+dt*k2/2);k4=rhs(u+dt*k3)
        u+=dt*(k1+2*k2+2*k3+k4)/6
    cr=old['summary']['crossing'];start,end=cr['start'],cr['end']
    assert abs(np.interp(start,t_values,p_values)-.1)<1e-8 and abs(np.interp(end,t_values,p_values)-.2)<1e-8
    t=np.array([r['t'] for r in rows]);knots=np.array([start]+[x for x in t if start<x<end]+[end])
    def series(key):return np.interp(knots,t,[r[key] for r in rows])
    def integ(x):return float(np.trapezoid(x,knots))
    totals={k:integ(series(k)) for k in ('D','J','S','L','remote','net','radial','within_shell','mode_residual','square')}
    D,J,S=totals['D'],totals['J'],totals['S'];floor=J*J/(4*D)
    # Use the same trapezoid convention as NS08: recompute j²/(4d) at interpolated endpoints.
    # For exact sampled decomposition use interpolated point cost, and report endpoint quadrature difference separately.
    point_interp=integ(series('point'));point_recompute=integ(cost(series('D'),series('J')))
    temporal=point_interp-floor
    parts=[floor,temporal,totals['radial'],totals['within_shell'],totals['mode_residual']]
    assert temporal>=-1e-10
    check(S,sum(parts),1e-8)
    check(S-totals['square'],J-D,1e-8)
    out=dict(tag=tag,n=opt.n,dt=dt,start=start,end=end,knots=len(knots),**totals,minimal=floor,temporal_variance=temporal,spatial_residual=S-point_interp,point_interp=point_interp,point_recompute=point_recompute,endpoint_quadrature_difference=point_interp-point_recompute,decomp_defect=abs(S-sum(parts)),max_old_scalar_defect=max(old_errors),max_identity=max(r['defect'] for r in rows),balance_defect=abs(totals['net']+totals['remote']-.1),scope='T3 Galerkin sampled quadrature; no continuum certificate',global_R3='OPEN')
    opt.out.write_text(json.dumps(dict(summary=out,rows=rows),indent=2,allow_nan=False)+'\n')
    print('NS09_FINAL',json.dumps(out,allow_nan=False),flush=True)
if __name__=='__main__':main()
