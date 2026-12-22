"""GEOMETRIC-SUSTAINABILITY25: cubic positive alignment of true stored fields."""
import argparse, io, json, math, sys
from pathlib import Path
import numpy as np
from scipy.fft import rfftn, irfftn
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'GEOMETRIC-EFFICIENCY23'))
from replay import archive,pick
from pairs import pad
SLOTS=((0,0),(1,1),(2,2),(0,1),(0,2),(1,2))
def dot(p,q):
    return sum(a*b for a,b in zip(p,q))
def mv(S,p):
    return [S[0]*p[0]+S[3]*p[1]+S[4]*p[2],S[3]*p[0]+S[1]*p[1]+S[5]*p[2],S[4]*p[0]+S[5]*p[1]+S[2]*p[2]]
def measure(v,n,trace,M,nu):
    k1=np.rint(np.fft.fftfreq(n)*n)
    k=(k1[:,None,None],k1[None,:,None],np.arange(n//2+1)[None,None,:])
    k2=sum(p*p for p in k); one=np.where(k2>0,k2,1.)
    def inv(a):return irfftn(a,s=(n,n,n),axes=(-3,-2,-1),norm='forward',workers=2)
    def forward(a):return rfftn(a,axes=(-3,-2,-1),norm='forward',workers=2)
    wc=[1j*(k[i-2]*v[i-1]-k[i-1]*v[i-2]) for i in range(3)]
    Sc=[.5j*(k[j]*v[i]+k[i]*v[j]) for i,j in SLOTS]
    w=[inv(p) for p in wc]; r2=dot(w,w); r=np.sqrt(r2); live=r>0; invr=np.divide(1.,r,out=np.zeros_like(r),where=live)
    x=[p*invr for p in w]; S=[inv(p) for p in Sc]; sx=mv(S,x); a=dot(x,sx); ap=np.maximum(a,0)
    Z=float(r2.mean()/2); scale=r2*ap**2
    P=float(np.mean(r2*a)); W3=float(np.mean(scale*ap));W4=float(np.mean(scale*ap**2))
    assert math.isclose(Z,trace['G']/2,rel_tol=1e-10)
    assert math.isclose(P,trace['I'],rel_tol=1e-8,abs_tol=1e-9)
    turn=dot(sx,sx)-a*a
    turnI=float(np.mean(scale*turn))
    src=sum((1 if i<3 else 2)*s*s for i,s in enumerate(S))-.5*r2
    rhs=forward(src)/one;del src
    proj=np.zeros_like(r)
    for i,j in SLOTS:
        proj+=(1 if i==j else 2)*x[i]*x[j]*inv(-k[i]*k[j]*rhs)
    pressureI=float(np.mean(scale*proj)); del rhs,proj
    visc_hess=0.; D=0.
    for kj in k:
        dw=[inv(1j*kj*p) for p in wc]
        dS=[inv(1j*kj*p) for p in Sc]
        dx=mv(dS,x)
        q1=r*dot(x,dx)+2*dot(dw,sx);s1=2*dot(x,dw)
        q2=2*dot(dw,mv(S,dw))+4*r*dot(dw,dx)
        dw2=dot(dw,dw);D+=float(dw2.mean())
        Rh=6*ap*(q1-ap*s1)**2+3*ap**2*q2-4*ap**3*dw2
        visc_hess+=float(np.mean(Rh)); del dw,dS,dx,q1,s1,q2,Rh,dw2
    assert math.isclose(D,trace['P'],rel_tol=1e-9)
    # Independent joint diffusion via first derivative and Laplacian.
    lw=[inv(-k2*p) for p in wc]
    lap=float(np.mean(6*r*ap**2*dot(sx,lw)-4*r*ap**3*dot(x,lw)));del lw
    for i,j in SLOTS:
        idx=SLOTS.index((i,j))
        lap+=float(np.mean(3*scale*x[i]*x[j]*(1 if i==j else 2)*inv(-k2*Sc[idx])))
    assert W3>0
    K=(W3/2)**(1/3)/M**(4/3); F=(P-nu*D)/Z**2
    stock_loss=K*W4/(3*Z*W3); claim=max(F,0)**2*(Z/M)**(4/3)/12
    assert stock_loss+1e-12>=claim
    R=K*(3*(turnI-pressureI)-nu*visc_hess)/(3*Z*W3)
    return dict(n_readout=n,Z=Z,M_sampled=M,P=P,D=D,nu=nu,F=F,alpha_positive_volume=float(np.mean(a>0)),
      alpha_positive_enstrophy_fraction=float(r2[a>0].sum()/r2.sum()),W3=W3,W4=W4,
      turn_I=turnI,pressure_projection_I=pressureI,viscous_hessian=visc_hess,
      diffusion_laplacian_replay=lap,viscous_IBP_defect=lap+visc_hess,
      W3prime_full_frozen=-W4+3*(turnI-pressureI)-nu*visc_hess,
      Kstar_sampled_M=K,stock_loss_tau=stock_loss,weighted_Fplus2_over_12=claim,
      Rstar_full_frozen_sampled_M=R)
def run(z,pad_readout=True):
    tr=json.loads(pick(z,'trace.json')); n=int(tr['n']); nu=float(tr['nu']); out={}
    rows=tr['rows']
    for k,i in [('initial',0),('checkpoint',-1)]:
        with np.load(io.BytesIO(pick(z,k+'.npz')),allow_pickle=False) as dat:
            a=dat['v']; ns=int(dat['n'])
        ti=rows[i]; M=max(r['G']/2 for r in (rows if i==-1 else rows[:1]))
        levels=(n,256) if pad_readout and i==-1 else (n,)
        out[k]={'t':ti['t'],'estimates':[measure(pad(a,nn) if ns!=nn else a,nn,ti,M,nu) for nn in levels]}
    return out
def main():
    p=argparse.ArgumentParser();p.add_argument('--zip',action='append',default=[],required=True);p.add_argument('--native-only',action='store_true'); a=p.parse_args()
    o={}
    for opt in a.zip:
        k,f=opt.split('=',1)
        with archive(Path(f).read_bytes(),k) as z:o[k]=run(z,not a.native_only)
    print(json.dumps(o,indent=2,allow_nan=False))
if __name__=='__main__':main()
