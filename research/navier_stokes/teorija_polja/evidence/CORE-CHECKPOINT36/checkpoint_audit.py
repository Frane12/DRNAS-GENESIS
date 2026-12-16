"""Targeted replay of SLOW-HIGH32 with full Fourier checkpoints.
Same finite Galerkin integrator, identical sample boundaries. Not a continuum certificate.
"""
import json, os, pathlib, hashlib
import numpy as np
source=pathlib.Path(__file__).parents[1]/"CORE-SLOW-HIGH32"/"slow_high_ledger.py"
src=source.read_text()
marker="def audit(t,uh):"
assert src.count(marker)==1
g={"__name__":"checkpoint_replay"}
exec(compile(src.split(marker)[0],str(source),"exec"),g)
N=g["N"]; u=g["u"].copy(); K=g["K"]; K2=g["K2"]; mask=g["mask"]
nu=g["nu"]; U=g["U"]; ell=g["ell"]; samples=g["samples"]
dt_scale=g["dt_scale"]; tau_end=g["tau_end"]; duration=tau_end*ell/U
rhs=g["rhs"]; proj=g["proj"]; inv=g["inv"]; peak=g["peak"]
b=int(np.max(np.abs(K[:,mask])))
assert N%2==0 and b<N/3
targets=[0,round(samples*6.833333333333333/12),round(samples*9.916666666666666/12),samples] if tau_end==12 else [0,samples]
targets=sorted(set(targets))
checkpoints={}; t=0.; steps=0
def save(j):
    checkpoints[f"u_{j}"]=u.copy()
save(0)
for j,target in enumerate(np.linspace(0,duration,samples+1)[1:],1):
    while t<target-1e-13:
        dt=min(dt_scale*min(.012,.35/(N*max(peak(inv(u)),1e-12)),.6/(nu*K2[mask].max())),target-t)
        a=rhs(u); bb=rhs(u+dt*a/2); c=rhs(u+dt*bb/2); d=rhs(u+dt*c)
        u=proj(u+dt*(a+2*bb+2*c+d)/6); t+=dt; steps+=1
    t=float(target)
    if j in targets: save(j)
assert len(checkpoints)==len(targets)
np.savez_compressed("fourier-checkpoints.npz",**checkpoints)
def padded(v,n):
    if n==N:return v.copy()
    assert n>N and n%2==0
    z=np.zeros((3,n,n,n),complex); d=(n-N)//2
    z[:,d:d+N,d:d+N,d:d+N]=np.fft.fftshift(v,axes=(1,2,3))
    return np.fft.ifftshift(z,axes=(1,2,3))
def measure(v,n,m,cutoff):
    k=np.fft.fftfreq(n)*n
    kk=np.array(np.meshgrid(k,k,k,indexing="ij"))
    k2=np.sum(kk*kk,axis=0); safe=np.where(k2>0,k2,1.)
    keep=np.max(np.abs(kk),axis=0)<=b
    hi=(np.sqrt(k2)>cutoff)
    vh=padded(v,n)
    ur=np.fft.ifftn(vh,axes=(1,2,3),norm="forward").real
    e=np.sum(ur*ur,axis=0)/2; speed=np.sqrt(2*e)
    phi=np.fft.fftn(e*ur,axes=(1,2,3),norm="forward")
    # Complementary Leray/longitudinal pairings for both clipped and polynomial stress.
    def dot(a,c):return float(np.real(np.vdot(a,c)))
    def work(weight):
        div=np.zeros_like(vh)
        for i in range(3):
            for j in range(i,3):
                f=np.fft.fftn(weight*ur[i]*ur[j],norm="forward")
                div[i]+=1j*kk[j]*f
                if i!=j:div[j]+=1j*kk[i]*f
        longitudinal=kk*(np.sum(kk*div,axis=0)/safe)
        trans=div-longitudinal
        return dict(contact_full=dot(phi,div),contact_mask=dot(phi,div*keep),
                    omitted_total=dot(phi,div*(~keep)),omitted_trans=dot(phi,trans*(~keep)),
                    omitted_long=dot(phi,longitudinal*(~keep)),
                    P_full=dot(phi,longitudinal),P_high_full=dot(phi,longitudinal*hi),
                    P_high_mask=dot(phi,longitudinal*hi*keep))
    q=float(np.mean(e*e)); w=np.maximum(1-m/np.maximum(speed,1e-300),0.)**2
    full=work(1.); clipped=work(w)
    return dict(n=n,Q=q,energy=float(e.mean()),U=full,F=clipped,
                omitted_slow_trans=full["omitted_trans"]-clipped["omitted_trans"])
rows=[]
for j in targets:
    v=checkpoints[f"u_{j}"]; Y=float(np.sum(K2*np.sum(abs(v)**2,axis=0)))
    # Q and cutoffs fixed across quadratures, using the original SLOW-HIGH32 definition.
    q_base=float(np.mean(g["energy"](inv(v))**2))
    m=g["m0"]*np.sqrt(1+Y/g["Y0"])
    cutoff=g["K0"]*(1+Y/g["Y0"])**.25*(1+q_base/g["Q0"])**.125
    grids=[N, 2*N, 5*N//2]
    assert grids[1]>6*b and grids[2]>6*b
    vals=[measure(v,n,m,cutoff) for n in grids]
    # Polynomial quantities must agree between sufficiently padded grids up to FP error.
    # This is not an interval guarantee for the nonpolynomial clipping.
    for key in ("contact_full","omitted_trans","P_full"):
        aa,bb=vals[1]["U"][key],vals[2]["U"][key]
        assert abs(aa-bb)<=1e-8*max(1.,abs(aa),abs(bb)),(j,key,aa,bb)
    for val in vals[1:]:
        assert abs(val["U"]["contact_full"])<=1e-8*max(1.,abs(val["U"]["P_full"]),abs(val["U"]["omitted_trans"]))
    rows.append(dict(index=j,tau=j*tau_end/samples,Y_ratio=Y/g["Y0"],
                     m=float(m),cutoff=float(cutoff),Q_base_ratio=q_base/g["Q0"],quadratures=vals))
meta=dict(N=N,b=b,steps=steps,dt_scale=dt_scale,family=g["family"],Re=g["Re"],nu=nu,
          tau_end=tau_end,samples=samples,E0=g["E0"],Q0=g["Q0"],Y0=g["Y0"],
          source_sha256=hashlib.sha256(src.encode()).hexdigest(),
          scope="same fixed periodic Galerkin states; padded polynomial pairing FP check; clipped quadrature differences not certified errors")
out=dict(meta=meta,rows=rows)
pathlib.Path("checkpoint-audit.json").write_text(json.dumps(out,indent=2,allow_nan=False))
print("CHECKPOINT36_FINAL",json.dumps(out,allow_nan=False))
