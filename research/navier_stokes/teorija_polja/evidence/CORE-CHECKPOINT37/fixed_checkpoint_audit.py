"""Targeted replay of SLOW-HIGH32 with full Fourier checkpoints.
Fixed 64-grid reference spectrum, same Galerkin integrator and physical sample times. Not a continuum certificate.
"""
import json, os, pathlib, hashlib
import numpy as np
source=pathlib.Path(__file__).parents[1]/"CORE-SLOW-HIGH32"/"slow_high_ledger.py"
src=source.read_text()
marker="def audit(t,uh):"
assert src.count(marker)==1
g={"__name__":"checkpoint_replay"}
exec(compile(src.split(marker)[0],str(source),"exec"),g)
N=g["N"]; K=g["K"]; K2=g["K2"]; mask=g["mask"]
# Canonical fixed analytic support on the 64-grid reference; do not independently
# peak-normalize each evolution grid. Smoke uses its own small reference.
refN=min(N,64)
os.environ["N"]=str(refN)
ref={"__name__":"fixed_reference"}
exec(compile(src.split(marker)[0],str(source),"exec"),ref)
os.environ["N"]=str(N)
refk=np.fft.fftfreq(refN)*refN
ref_u=ref["u"].copy()
ref_u*= (np.abs(refk[:,None,None])<=4)&(np.abs(refk[None,:,None])<=4)&(np.abs(refk[None,None,:])<=4)
canonical=np.ascontiguousarray(np.fft.fftshift(ref_u,axes=(1,2,3))[:,refN//2-4:refN//2+5,refN//2-4:refN//2+5,refN//2-4:refN//2+5])
input_sha256=hashlib.sha256(canonical.tobytes()).hexdigest()
u=np.zeros((3,N,N,N),complex)
u[:,N//2-4:N//2+5,N//2-4:N//2+5,N//2-4:N//2+5]=canonical
u=np.fft.ifftshift(u,axes=(1,2,3))
assert np.max(np.abs(u[:,~mask]))<1e-12
g.update(U=ref["U"],ell=ref["ell"],E0=ref["E0"],Q0=ref["Q0"],Y0=ref["Y0"],m0=ref["m0"],K0=ref["K0"],Re=ref["Re"])
assert abs(float(np.sum(abs(u)**2)/2)-g["E0"])<1e-10*max(1.,g["E0"])
assert abs(float(np.sum(K2*np.sum(abs(u)**2,axis=0)))-g["Y0"])<1e-10*max(1.,g["Y0"])
del ref,ref_u
nu=g["nu"]; U=g["U"]; ell=g["ell"]; samples=g["samples"]
dt_scale=g["dt_scale"]; tau_end=g["tau_end"]; duration=tau_end*ell/U
rhs=g["rhs"]; proj=g["proj"]; inv=g["inv"]; peak=g["peak"]
b=int(round(float(np.max(np.abs(K[:,mask])))))
assert b==(N-1)//3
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
    # Half-spectrum FFTs limit peak memory for 128^3 evolution + 272^3 audit.
    k=np.rint(np.fft.fftfreq(n)*n); kz=np.rint(np.fft.rfftfreq(n)*n)
    kk=(k[:,None,None],k[None,:,None],kz[None,None,:])
    k2=kk[0]**2+kk[1]**2+kk[2]**2; safe=np.where(k2>0,k2,1.)
    keep=(abs(kk[0])<=b)&(abs(kk[1])<=b)&(abs(kk[2])<=b)
    hi=(k2>cutoff**2)
    weights=np.full(n//2+1,2.); weights[0]=weights[-1]=1.
    vh=np.zeros((3,n,n,n//2+1),complex)
    d=(n-N)//2
    for i in range(3):
        vv=np.fft.fftshift(v[i,:,:,:N//2+1],axes=(0,1))
        vh[i,d:d+N,d:d+N,:N//2+1]=vv
    vh=np.fft.ifftshift(vh,axes=(1,2))
    def ir(a):return np.fft.irfftn(a,s=(n,n,n),axes=(-3,-2,-1),norm="forward")
    def rf(a):return np.fft.rfftn(a,axes=(-3,-2,-1),norm="forward")
    ur=ir(vh); e=np.sum(ur*ur,axis=0)/2; speed=np.sqrt(2*e)
    phi=rf(e*ur)
    phi_dot=sum(kk[i]*phi[i] for i in range(3))
    def sum_pair(a,selection=None):
        if selection is None:return float(np.sum(a*weights))
        return float(np.sum(a*selection*weights))
    def work(weight):
        div=np.zeros_like(vh)
        for i in range(3):
            for j in range(i,3):
                f=rf(weight*ur[i]*ur[j])
                div[i]+=1j*kk[j]*f
                if i!=j:div[j]+=1j*kk[i]*f
        div_dot=sum(kk[i]*div[i] for i in range(3))
        longitudinal=(phi_dot.conj()*div_dot/safe).real
        total=sum((phi[i].conj()*div[i]).real for i in range(3))
        omitted=sum_pair(total,~keep); long_omit=sum_pair(longitudinal,~keep)
        return dict(contact_full=sum_pair(total),contact_mask=sum_pair(total,keep),
                    omitted_total=omitted,omitted_trans=omitted-long_omit,
                    omitted_long=long_omit,P_full=sum_pair(longitudinal),
                    P_high_full=sum_pair(longitudinal,hi),
                    P_high_mask=sum_pair(longitudinal,hi&keep))
    q=float(np.mean(e*e)); w=np.maximum(1-m/np.maximum(speed,1e-300),0.)**2
    full=work(1.); clipped=work(w)
    # Exact polynomial integrands on padded grid (up to FP error).
    G=0.; W=0.
    for j in range(3):
        de=np.zeros_like(e)
        for i in range(3):
            derivative=ir(1j*kk[j]*vh[i])
            de+=ur[i]*derivative
            W+=float(np.mean(e*derivative**2))
        G+=float(np.mean(de**2))
    D=nu*(G+W); C=full["omitted_trans"]; P=full["P_full"]
    return dict(n=n,Q=q,energy=float(e.mean()),U=full,F=clipped,G=G,W=W,
                viscous=D,physical_Qdot=2*(P-D),galerkin_Qdot=2*(P-D+C),
                projection_ratio=C/max(abs(P),1e-300),
                omitted_slow_trans=full["omitted_trans"]-clipped["omitted_trans"])

rows=[]
for j in targets:
    v=checkpoints[f"u_{j}"]; Y=float(np.sum(K2*np.sum(abs(v)**2,axis=0)))
    # Q and cutoffs fixed across quadratures, using the original SLOW-HIGH32 definition.
    q_base=float(np.mean(g["energy"](inv(v))**2))
    m=g["m0"]*np.sqrt(1+Y/g["Y0"])
    cutoff=g["K0"]*(1+Y/g["Y0"])**.25*(1+q_base/g["Q0"])**.125
    grids=[N, 2*N, 2*N+16]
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
meta=dict(N=N,b=b,reference_grid=refN,input_sha256=input_sha256,steps=steps,dt_scale=dt_scale,family=g["family"],Re=g["Re"],nu=nu,
          tau_end=tau_end,samples=samples,E0=g["E0"],Q0=g["Q0"],Y0=g["Y0"],
          source_sha256=hashlib.sha256(src.encode()).hexdigest(),
          scope="same fixed periodic Galerkin states; padded polynomial pairing FP check; clipped quadrature differences not certified errors")
out=dict(meta=meta,rows=rows)
pathlib.Path("checkpoint-audit.json").write_text(json.dumps(out,indent=2,allow_nan=False))
print("CHECKPOINT37_FINAL",json.dumps(out,allow_nan=False))
