"""Fixed-input TG96/TG128 refinement of CHECKPOINT36; periodic Galerkin only.
Two padded quadratures of each saved state; no continuous-time P0 certificate.
"""
import hashlib, json, os, pathlib, gc
import numpy as np
source=pathlib.Path(__file__).parents[1]/"CORE-SLOW-HIGH32"/"slow_high_ledger.py"
src=source.read_text()
prefix,marker,_=src.partition("def audit(t,uh):")
assert marker and os.environ["FAMILY"]=="taylor-green"
N=int(os.environ["N"])
def initialize(n):
    os.environ["N"]=str(n)
    g={"__name__":"fixed_grid_replay"}
    exec(compile(prefix,str(source),"exec"),g)
    return g
# Reuse the TG64 normalization exactly, rather than a different sampled peak on each grid.
ref=initialize(64)
ks=np.arange(-4,5)
ix=ks%64
block=np.ascontiguousarray(ref["u"][:,ix[:,None,None],ix[None,:,None],ix[None,None,:]])
ref_norm=float(np.sum(abs(ref["u"])**2))
assert np.linalg.norm(ref["u"][:,np.max(abs(ref["K"]),axis=0)>4])<1e-12*np.sqrt(ref_norm)
U=float(ref["U"]); ell=float(ref["ell"]); E0=float(ref["E0"]); Q0=float(ref["Q0"]); Y0=float(ref["Y0"])
nu=float(ref["nu"]); m0=U/4
initial_hash=hashlib.sha256(block.tobytes()).hexdigest()
del ref
gc.collect()
g=initialize(N)
u=np.zeros_like(g["u"])
ix=ks%N
u[:,ix[:,None,None],ix[None,:,None],ix[None,None,:]]=block
K=g["K"]; K2=g["K2"]; mask=g["mask"]; b=int(round(float(np.max(abs(K[:,mask])))))
rhs=g["rhs"]; proj=g["proj"]; inv=g["inv"]; peak=g["peak"]
for key in ("u","w","X","Y","Z","radius","a2","spe","speed"):
    g.pop(key,None)
assert abs(np.sum(abs(u)**2)/2-E0)<1e-11*E0
assert abs(np.sum(K2*np.sum(abs(u)**2,axis=0))-Y0)<1e-11*Y0
tau_end=float(g["tau_end"]); samples=int(g["samples"]); dt_scale=float(g["dt_scale"])
duration=tau_end*ell/U
targets=sorted({0,samples,round(samples*164/288),round(samples*238/288)}) if tau_end==12 else [0,samples]
kcompact=np.arange(-b,b+1); ix=kcompact%N
def compact(v):
    return np.ascontiguousarray(v[:,ix[:,None,None],ix[None,:,None],ix[None,None,:]])
checkpoints={"u_0":compact(u)}
history=[]
def record(j):
    e=g["energy"](inv(u))
    history.append(dict(index=j,tau=j*tau_end/samples,E=float(e.mean()),Q=float(np.mean(e*e)),
                        Y=float(np.sum(K2*np.sum(abs(u)**2,axis=0)))))
record(0)
t=0.; steps=0; dtmin=float("inf"); dtmax=0.
k2max=float(K2[mask].max())
for j,target in enumerate(np.linspace(0,duration,samples+1)[1:],1):
    while t<target-1e-13:
        dt=min(dt_scale*min(.012,.35/(N*max(peak(inv(u)),1e-12)),.6/(nu*k2max)),target-t)
        a=rhs(u); bb=rhs(u+dt*a/2); c=rhs(u+dt*bb/2); d=rhs(u+dt*c)
        u=proj(u+dt*(a+2*bb+2*c+d)/6); t+=dt; steps+=1
        dtmin=min(dtmin,dt); dtmax=max(dtmax,dt)
    t=float(target)
    record(j)
    if j in targets:
        checkpoints[f"u_{j}"]=compact(u)
        print("CHECKPOINT37_SAVED",N,j,history[-1],flush=True)
assert len(checkpoints)==len(targets)
np.savez_compressed("fourier-checkpoints.npz",k=kcompact,**checkpoints)
del u,a,bb,c,d,K,K2,mask,g,rhs,proj,inv,peak
gc.collect()

# Half-spectrum FFTs avoid multi-GB full complex 3-vector temporaries on fine grids.
def measure(v,n,m,cutoff):
    assert n>6*b and n%2==0
    qidx=kcompact%n; zidx=np.arange(b+1)
    def ft(x):return np.fft.rfftn(x,norm="forward")
    def it(x):return np.fft.irfftn(x,s=(n,n,n),axes=(0,1,2),norm="forward")
    k=np.rint(np.fft.fftfreq(n)*n); kz=np.rint(np.fft.rfftfreq(n)*n)
    kx=k[:,None,None]; ky=k[None,:,None]; kz=kz[None,None,:]
    kv=(kx,ky,kz)
    k2=kx*kx+ky*ky+kz*kz
    safe=k2.copy(); safe[0,0,0]=1.
    keep=(abs(kx)<=b)&(abs(ky)<=b)&(abs(kz)<=b)
    hi=k2>cutoff*cutoff
    def spectral_component(i):
        h=np.zeros((n,n,n//2+1),complex)
        h[qidx[:,None,None],qidx[None,:,None],zidx[None,None,:]]=v[i,:,:,b:]
        return h
    ur=[it(spectral_component(i)) for i in range(3)]
    e=sum(x*x for x in ur)/2
    energy=float(e.mean()); Q=float(np.mean(e*e))
    G=0.; W=0.; Y=0.
    for j in range(3):
        ge=np.zeros_like(e)
        for i in range(3):
            du=it(1j*kv[j]*spectral_component(i))
            ge+=ur[i]*du
            Y+=float(np.mean(du*du))
            W+=float(np.mean(e*du*du))
        G+=float(np.mean(ge*ge))
    del ge,du
    phi=[ft(e*x) for x in ur]
    # Hermitian half-spectrum multiplicity; Nyquist and zero planes count once.
    for x in phi:x[:,:,1:-1]*=2
    def dot(i,z):return float(np.real(np.vdot(phi[i],z)))
    def sum_pair(vec,sel=None):
        return sum(dot(i,x if sel is None else x*sel) for i,x in enumerate(vec))
    def work(weight,polynomial=False):
        div=[np.zeros_like(phi[0]) for _ in range(3)]
        for i in range(3):
            for j in range(i,3):
                f=ft(weight*ur[i]*ur[j])
                div[i]+=1j*kv[j]*f
                if i!=j:div[j]+=1j*kv[i]*f
        del f
        q=sum(kv[i]*div[i] for i in range(3))/safe
        contact=sum_pair(div); omitted=sum_pair(div,~keep)
        P=0.; P_hi=0.; P_hi_mask=0.; P_omit=0.
        for i in range(3):
            z=kv[i]*q
            P+=dot(i,z)
            P_hi+=dot(i,z*hi)
            P_hi_mask+=dot(i,z*(hi&keep))
            P_omit+=dot(i,z*(~keep))
        del z,div
        B=None
        if polynomial:
            gauge=1j*q+(2/3)*ft(e); gauge[0,0,0]=0
            B=float(np.sum(abs(gauge[:,:,0])**2)+np.sum(abs(gauge[:,:,-1])**2)+2*np.sum(abs(gauge[:,:,1:-1])**2))
        return dict(contact_full=contact,omitted_total=omitted,omitted_long=P_omit,
                    omitted_trans=omitted-P_omit,P_full=P,P_high_full=P_hi,P_high_mask=P_hi_mask,B=B)
    full=work(1.,True)
    speed=np.sqrt(2*e)
    clip=np.maximum(1-m/np.maximum(speed,1e-300),0.)**2
    clipped=work(clip)
    R0=Q+Q0; D=nu*(G+W); P=full["P_full"]; C=full["omitted_trans"]; H=clipped["P_high_full"]
    return dict(n=n,E=energy,Q=Q,Y=Y,G=G,W=W,K_geo=max(P,0.)**2/(full["B"]*G) if full["B"]*G>0 else 0.,
                epsilon_rate=2*D/Q,epsilon_time=Q/(2*D) if D>0 else None,
                full=full,clipped=clipped,viscous=D,physical_A=2*(P-D)/R0,
                projection_A=2*C/R0,galerkin_A=2*(P-D+C)/R0,
                high_net=2*(H-D)/R0,slow=2*(P-H)/R0,
                signed_split_error=2*(P-D)/R0-2*(H-D)/R0-2*(P-H)/R0)
rows=[]
for j in targets:
    v=checkpoints[f"u_{j}"]; Y=history[j]["Y"]
    m=m0*np.sqrt(1+Y/Y0)
    cutoff=(1/ell)*(1+Y/Y0)**.25*(1+history[j]["Q"]/Q0)**.125
    grids=[2*N,2*N+16]
    vals=[measure(v,n,m,cutoff) for n in grids]
    for key in ("E","Q","Y","G","W","physical_A","projection_A"):
        a0,a1=(x[key] for x in vals)
        assert abs(a0-a1)<1e-8*max(1.,abs(a0),abs(a1)),(j,key,a0,a1)
    for val in vals:
        assert abs(val["full"]["contact_full"])<1e-8*max(1.,abs(val["full"]["P_full"]),abs(val["full"]["omitted_trans"]))
        assert val["G"]<=2*val["W"]+1e-8*max(1.,val["W"])
        assert abs(val["signed_split_error"])<1e-10*max(1.,abs(val["physical_A"]),abs(val["slow"]))
    rows.append(dict(index=j,tau=history[j]["tau"],m=float(m),cutoff=float(cutoff),
                     Y_ratio=Y/Y0,Q_ratio=vals[-1]["Q"]/Q0,quadratures=vals))
    print("CHECKPOINT37_DIAGNOSTIC",N,j,json.dumps(rows[-1],allow_nan=False),flush=True)
E=np.array([v["E"] for v in history]); Y=np.array([v["Y"] for v in history])
meta=dict(N=N,b=b,nu=nu,steps=steps,dt_min=dtmin,dt_max=dtmax,dt_scale=dt_scale,samples=samples,
          U=U,ell=ell,E0=E0,Q0=Q0,Y0=Y0,initial_hash=initial_hash,
          source_sha256=hashlib.sha256(src.encode()).hexdigest(),
          energy_residual=float((E[-1]-E0+nu*np.trapezoid(Y,dx=duration/samples))/E0),
          scope="same canonical TG64 initial polynomial (discard roundoff outside modes 4); periodic Galerkin; exact polynomial quadrature up to FP; clipped difference not certified; four snapshots not cumulative P0")
out=dict(meta=meta,rows=rows,history=history)
pathlib.Path("checkpoint37.json").write_text(json.dumps(out,indent=2,allow_nan=False))
print("CHECKPOINT37_FINAL",json.dumps(dict(meta=meta,rows=rows),allow_nan=False))
