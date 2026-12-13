"""Independent periodic Galerkin DNS holdout; sampled diagnostics, not R3 proof."""
import argparse, json
from pathlib import Path
import numpy as np

def run(n,seed,nu,dt,T):
    k=np.stack(np.meshgrid(*([np.fft.fftfreq(n)*n]*3),indexing="ij"))
    k2=np.sum(k*k,axis=0); safe=np.where(k2==0,1,k2)
    mask=np.all(np.abs(k)<n/3,axis=0)&(k2>0)
    axes=(1,2,3)
    def fft(x): return np.fft.fftn(x,axes=axes,norm="forward")
    def phys(x): return np.fft.ifftn(x,axes=axes,norm="forward").real
    def proj(x): return (x-k*np.sum(k*x,axis=0)/safe)*mask
    def curl(x): return 1j*np.cross(k,x,axisa=0,axisb=0,axisc=0)
    def inner(x,y): return float(np.vdot(x,y).real)
    def nl(x): return proj(fft(np.cross(phys(x),phys(curl(x)),axisa=0,axisb=0,axisc=0)))
    def rhs(x): return nl(x)-nu*k2*x
    rng=np.random.default_rng(seed)
    u=proj(fft(rng.normal(size=(3,n,n,n)))*np.exp(-k2/25))
    u*=np.sqrt(2/inner(u,u))
    cuts=[2,4,6]
    rows=[]
    def diagnostic(t,u):
        N=nl(u); du=N-nu*k2*u; om=curl(u); dom=curl(du); E=inner(u,u)/2; Z=inner(om,om)/2
        # Independently compute physical vortex stretching.
        up=np.stack([phys(1j*k[j]*u) for j in range(3)])
        w=phys(om); stretch=float(np.mean(np.sum(w*np.einsum("jixyz,jxyz->ixyz",up,w),axis=0)))
        Q=inner(om,k2*om)
        d={"t":t,"E":E,"Z":Z,"energy_defect":inner(u,du)+2*nu*Z,"enstrophy_defect":inner(om,dom)-stretch+nu*Q,"divergence":float(np.max(np.abs(np.sum(k*u,axis=0)))),"cuts":[]}
        for K in cuts:
            H=k2>=K*K; wH=om*H; ZH=inner(wH,wH)/2
            NK=inner(wH,curl(N)); DK=nu*inner(wH,k2*wH)
            W=np.clip((k2/K**2-1)/3,0,1); q=inner(u,W*u)/(2*E)
            J=inner(W*u,N); D=nu*(inner(W*u,k2*u)-q*inner(u,k2*u))/E
            dq=(inner(W*u,du)-q*inner(u,du))/E
            d["cuts"].append({"K":K,"ZH":ZH,"N":NK,"D":DK,"R":NK-DK,"q":q,"qdot":dq,"q_balance_defect":dq-J/E+D,"viscous_q":D})
        return d
    steps=round(T/dt)
    for i in range(steps+1):
        rows.append(diagnostic(i*dt,u))
        if i==steps: break
        a=rhs(u); b=rhs(u+dt*a/2); c=rhs(u+dt*b/2); d=rhs(u+dt*c)
        u=proj(u+dt*(a+2*b+2*c+d)/6)
    result={"scope":"T3_GALERKIN_SAMPLED_ONLY","n":n,"seed":seed,"nu":nu,"dt":dt,"T":steps*dt,"max_energy_defect":max(abs(r["energy_defect"]) for r in rows),"max_enstrophy_defect":max(abs(r["enstrophy_defect"]) for r in rows),"max_divergence":max(r["divergence"] for r in rows),"cuts":[]}
    for j,K in enumerate(cuts):
        a=[r["cuts"][j] for r in rows]; R=np.array([r["R"] for r in a]); prefix=np.r_[0,np.cumsum(dt*(R[1:]+R[:-1])/2)]
        result["cuts"].append({"K":K,"max_signed_prefix":float(max(prefix)),"positive_budget":float(np.trapezoid(np.maximum(R,0),dx=dt)),"max_prefix_quadrature_defect":float(np.max(np.abs(prefix-(np.array([r["ZH"] for r in a])-a[0]["ZH"])))),"max_q_balance_defect":max(abs(r["q_balance_defect"]) for r in a),"min_viscous_q":min(r["viscous_q"] for r in a)})
    assert result["max_energy_defect"]<1e-9 and result["max_enstrophy_defect"]<1e-8 and result["max_divergence"]<1e-10
    assert all(c["max_q_balance_defect"]<1e-9 and c["min_viscous_q"]>=-1e-12 for c in result["cuts"])
    return result,rows

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k,t in [("n",int),("seed",int),("nu",float),("dt",float),("T",float)]: p.add_argument("--"+k,type=t,required=True)
    p.add_argument("--out",required=True); a=p.parse_args()
    result,rows=run(a.n,a.seed,a.nu,a.dt,a.T)
    out=Path(a.out); out.mkdir(parents=True,exist_ok=True)
    (out/"summary.json").write_text(json.dumps(result,indent=2))
    (out/"trace.json").write_text(json.dumps(rows,indent=2))
    print(json.dumps(result,indent=2))
