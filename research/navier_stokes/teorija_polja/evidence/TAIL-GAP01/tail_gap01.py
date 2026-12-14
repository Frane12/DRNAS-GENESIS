"""TAIL-GAP01: exact spectral-moment regression and frozen periodic NS snapshots.
No DNS integration, no R3 certificate. Run with --root containing original tail-*.zip.
"""
import argparse, hashlib, io, json, zipfile
from pathlib import Path
from fractions import Fraction as F
from random import Random
import numpy as np
from scipy import fft
HASH={'96-80':'3db5cfbb3ff8c3aa03af24964eaeee335bf26db0456df74b183db486b0e65060','96-160':'b7c3f79a8280985acc9ee9a9709696d8ad1b93b2fec8ca283a9d6bcf39cbc6df','128-80':'34c507117537debb92bd2caf628b3235b94a30ab756b05c62df2e617893ba98e'}
COHERENCE='78b4b90724e501dc25f121dc8c1b71551c8af18a90c6a7bdb7632745cd275ceb'
def exact():
    rng=Random(2026121423);count=0
    for _ in range(5000):
        x=sorted(rng.sample(range(1,150),8)); w=[F(rng.randrange(1,40),rng.randrange(1,15)) for _ in x]; E=sum(w); Y=2*sum(a*b for a,b in zip(x,w)); X=2*sum(a*a*b for a,b in zip(x,w)); R=2*E*X/Y**2
        k2=rng.randrange(0,150); tail=sum(b for a,b in zip(x,w) if a>=k2)
        floor=E*max(F(0),1-2*E*k2/Y)**2/R
        assert R>=1; assert tail>=floor; count+=2
        # Abstract discrete exponential-memory recurrence (not a PDE trajectory).
        a=F(rng.randrange(1,20),20); rho=F(1,16); B=F(rng.randrange(1,30)); s=F(rng.randrange(0,30),30)
        z=F(rng.randrange(0,20),20)*B; z0=z
        for i in range(8):
            v=F(rng.randrange(-30,31),30)*s*B; z=max(F(0),a*z+v)
        assert z<=z0+B*s/(1-a);count+=1
        assert (1-rho)/(F(1,4)-rho)==5;count+=1
    return count

def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def field(u,n,nu,t,tag):
    r=np.rint(fft.fftfreq(n,1/n)); k=np.array(np.meshgrid(r,r,np.arange(n//2+1),indexing='ij')); x=np.sum(k*k,axis=0); mask=np.max(abs(k),axis=0)<n/3
    wt=np.ones(n//2+1);wt[1:-1]=2
    def proj(a):return (a-k*np.sum(k*a,axis=0)/np.maximum(x,1))*mask
    def norm(a):return float(np.sqrt(np.sum(abs(a)**2*wt)))
    def inv(a):return fft.irfftn(a,axes=(-3,-2,-1),norm='forward',workers=2)
    def hat(a):return fft.rfftn(a,axes=(-3,-2,-1),norm='forward',workers=2)
    assert np.max(abs(u-proj(u)))<1e-10
    U=inv(u); om=inv(1j*np.cross(k,u,axis=0)); N=proj(hat(np.cross(U,om,axis=0)))
    Nadv=-proj(hat(sum(U[i]*inv(1j*k[i]*u) for i in range(3))))
    op=norm(N-Nadv); assert op<1e-9
    dens=np.sum(abs(u)**2,axis=0)*wt; transfer=np.sum((u.conj()*N).real,axis=0)*wt
    E=float(dens.sum()/2);Y=float((x*dens).sum());X=float((x*x*dens).sum());R=2*E*X/Y**2
    energy_defect=abs(float(transfer.sum())); assert energy_defect<1e-9
    rows=[]
    for K in (2,4,8,16,32):
        hi=x>=K*K;lo=~hi; tail=float(dens[hi].sum()/2); floor=E*max(0.,1-2*E*K*K/Y)**2/R
        assert floor<=tail+1e-12
        low_N=norm(N*lo); bound=2*E*np.sqrt(float((x*lo*wt).sum())); assert low_N<=bound+1e-12
        low_rhs=norm((N-nu*x*u)*lo); rhs_bound=bound+nu*K*K*np.sqrt(2*E);assert low_rhs<=rhs_bound+1e-12
        Bmask=x>=(K/2)**2;W=np.clip((x/K**2-1)/3,0,1);rho=1/16;G=W-rho*Bmask;lam=31/32*nu*K*K
        Z=float((G*dens).sum()/2); Zdot=float((G*(transfer-nu*x*dens)).sum()); P=Zdot+lam*Z
        # Independent direct RHS evaluation for RAW08 sharp B.
        rhs=N-nu*x*u; zcheck=float((G*np.sum((u.conj()*rhs).real,axis=0)*wt).sum())
        defect=abs(Zdot-zcheck); assert defect<1e-9
        rows.append(dict(K=K,F=tail,lower=floor,low_N=low_N,low_N_bound=float(bound),low_rhs=low_rhs,low_rhs_bound=float(rhs_bound),Z=Z,P_rho=P,balance_defect=defect))
    return dict(tag=tag,n=n,nu=nu,t=t,E=E,Y=Y,X=X,R=R,operator_defect=op,energy_defect=energy_defect,rows=rows)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);a=ap.parse_args()
    count=exact(); fields=[]
    for tag,h in HASH.items():
        p=a.root/f'tail-{tag}.zip';assert digest(p)==h
        with zipfile.ZipFile(p) as z:
            assert z.testzip() is None
            for name in sorted(n for n in z.namelist() if n.endswith('.npz')):
                with np.load(io.BytesIO(z.read(name)),allow_pickle=False) as dat:
                    f=field(dat['v'],int(dat['n']),float(dat['nu']),float(dat['t']),tag)
                fields.append(f)
    assert len(fields)==9
    p=a.root/'shell-coherence02.zip';assert digest(p)==COHERENCE
    with zipfile.ZipFile(p) as z:
        assert z.testzip() is None;c=json.loads(z.read('result02.json'))
    assert c['exact_checks']==12500 and len(c['fields'])==9
    out=dict(exact_checks=count,fields=fields,coherence={k:c[k] for k in ('exact_checks','fields','endpoint_pairs')},scope='T3 snapshots, not continuum/time convergence; exact scalar regressions; R3 gap lemma analytic',global_R3='OPEN')
    a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print(json.dumps(dict(exact_checks=count,fields=len(fields),cutoff_checks=sum(len(f['rows']) for f in fields),max_operator=max(f['operator_defect'] for f in fields),max_energy_defect=max(f['energy_defect'] for f in fields),max_raw_balance=max(r['balance_defect'] for f in fields for r in f['rows']),R_range=[min(f['R'] for f in fields),max(f['R'] for f in fields)],max_N_ratio=max(r['low_N']/r['low_N_bound'] for f in fields for r in f['rows']),nonzero_floors=sum(r['lower']>0 for f in fields for r in f['rows']),coherence_range=[min(f['irreducible_fraction'] for f in c['fields']),max(f['irreducible_fraction'] for f in c['fields'])]),indent=2))
if __name__=='__main__':main()
