"""Independent trilinear flux audit on reconstructed SHARP27 inputs; no time integration."""
import sys, csv, json, hashlib
from pathlib import Path
import numpy as np
from scipy.fft import irfftn
from dns import DNS, random_modes, perturb_modes
OUT=Path(__file__).parent

def diagnostic(D,u,K,kind):
    p=D.pow(u); s=D.k2; W=np.clip((s/K**2-1)/3,0,1)
    U=(s>=K**2/4).astype(float) if kind=='sharp' else np.clip((4*s/K**2-1)/3,0,1)
    V=W-U/16; L=V-15/16
    v=u*(s<K**2/16); w=u-v
    def phys(a): return irfftn(a,s=(D.n,)*3,axes=(-3,-2,-1),norm='forward',workers=2)
    def grad(a): return np.stack([phys(1j*k*a) for k in D.k])
    def norm(a,p): return float(np.mean(np.sum(a*a,axis=tuple(range(a.ndim-3)))**(p/2))**(1/p))
    a,b=phys(v),phys(w); ga,gb=grad(v),grad(w); la,lb=grad(L*v),grad(L*w); lw=phys(L*w)
    # b(a,b,c)=mean(d_j L a_i b_j c_i)
    def term(g,b,c): return float(np.einsum('ji...,j...,i...->',g,b,c,optimize=True)/D.n**3)
    t=[term(la,a,a),term(lb,a,a),term(la,b,a),term(la,a,b),term(la,b,b),term(lb,a,b),term(lb,b,a),term(lb,b,b)]
    flux=float(np.sum(V*np.sum((u.conj()*D.nonlinear(u)).real,axis=0)*D.weights))
    cap=[norm(la,3)*norm(b,2)*norm(b,6),norm(lw,3)*norm(a,6)*norm(gb,2),norm(lw,3)*norm(b,6)*norm(ga,2),norm(lw,3)*norm(b,6)*norm(gb,2)]
    return dict(K=K,kind=kind,J=flux,zero_low=t[0],zero_one_high=sum(t[1:4]),quadratic=sum(t[4:7]),cubic=t[7],split=sum(t[4:]),split_error=abs(flux-sum(t[4:])),max_holder_violation=max(abs(x)-y for x,y in zip(t[4:],cap)),holder_cap=sum(cap),B=float(np.sum(U*p)/2),tail4=float(np.sum(D.pow(w))/2),D=float(np.sum(s*p)),D_tail=float(np.sum(s*D.pow(w))),Z=float(np.sum(V*p)/2),R=float(np.sum((s-19*K*K/16)*V*p)),P=float(flux-D.nu*np.sum((s-19*K*K/16)*V*p)),Zdot=float(flux-D.nu*np.sum(s*V*p)),nu=D.nu)

def main():
    rows=[]
    for i in range(24):
        kind=['iso','helical','aniso'][i%3]; d=DNS(48,.001); u=d.init(random_modes(2600+i,kind))
        for K in (4,8,16):
            for f in ('sharp','smooth'): rows.append(dict(seed=2600+i,N=d.n,**diagnostic(d,u,K,f)))
    # low-only and one-high-amplitude controls at K=16; same archived field, not new independent sample
    d=DNS(48,.001); u=d.init(random_modes(2600,'iso')); v=u*(d.k2<16); w=u-v
    for a in (0,.01,.1,1):
        for f in ('sharp','smooth'): rows.append(dict(seed='amp'+str(a),N=d.n,**diagnostic(d,v+a*w,16,f)))
    # Active high-scale contrast, with the low field fixed.
    d=DNS(48,1e-5); u=d.init(random_modes(2617,'aniso')); v=u*(d.k2<4); w=u-v
    for a in (0,.001,.01,.1,1):
        for f in ('sharp','smooth'): rows.append(dict(seed='active'+str(a),N=d.n,**diagnostic(d,v+a*w,8,f)))
    with (OUT/'checks.csv').open('w',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
    out=dict(count=len(rows),max_low=max(abs(r['zero_low']) for r in rows),max_one_high=max(abs(r['zero_one_high']) for r in rows),max_split_error=max(r['split_error'] for r in rows),max_holder_violation=max(r['max_holder_violation'] for r in rows),active=sum(r['Z']>0 for r in rows),max_ratio=max(abs(r['J'])/r['holder_cap'] for r in rows if r['holder_cap']>0))
    out['max_amplitude_error']=max(abs(r['J']-float(r['seed'].lstrip('ampactive'))**2*next(x['quadratic'] for x in rows if x['seed']==('amp1' if r['seed'].startswith('amp') else 'active1') and x['kind']==r['kind'])-float(r['seed'].lstrip('ampactive'))**3*next(x['cubic'] for x in rows if x['seed']==('amp1' if r['seed'].startswith('amp') else 'active1') and x['kind']==r['kind'])) for r in rows if isinstance(r['seed'],str))
    (OUT/'summary.json').write_text(json.dumps(out,indent=2)); print(out)
if __name__=='__main__':main()
