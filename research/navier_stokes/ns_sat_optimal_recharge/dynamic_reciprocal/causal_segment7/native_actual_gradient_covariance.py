"""Actual centered gradient nonlinear correlation on full filtered fields; no replay, no continuum certification."""
import argparse,json,math,hashlib
from pathlib import Path
import numpy as np
from scipy import fft
import native_signed_W_dynamics as W

def hsh(a):return hashlib.sha256(a.tobytes()).hexdigest()
def moments(raw):
    n=raw.shape[1];ff=np.rint(fft.fftfreq(n)*n).astype(np.int32);ks=ff[:,None,None]**2+ff[None,:,None]**2+ff[None,None,:]**2
    v2=np.sum(abs(raw)**2,axis=0)
    return dict(E=.5*float(v2.sum()),Z=float(np.sum(ks*v2)),A=float(np.sum(ks**2*v2)),B=float(np.sum(ks.astype(float)**3*v2)))

def full_nonlinear(k,v,K,cut):
    M=fft.next_fast_len(4*K+2,real=True)
    while M%2:M=fft.next_fast_len(M+1,real=True)
    assert M>4*K
    ff=np.rint(fft.fftfreq(M)*M).astype(np.int32);zz=np.arange(M//2+1,dtype=np.int32);kk=[ff[:,None,None],ff[None,:,None],zz[None,None,:]]
    half=k[:,2]>=0;idx=tuple(k[half,j]%M for j in range(3));U=np.empty((3,M,M,M))
    for j in range(3):
        F=np.zeros((M,M,M//2+1),complex);F[idx]=v[j,half];U[j]=W.invr(F,M);del F
    N=np.zeros((3,M,M,M//2+1),complex)
    for i in range(3):
        for j in range(i,3):
            F=W.fwdr(U[i]*U[j]);N[i]+=-1j*kk[j]*F
            if i!=j:N[j]+=-1j*kk[i]*F
            del F
    del U
    ks=sum(a*a for a in kk);dot=sum(kk[j]*N[j] for j in range(3));np.divide(dot,ks,out=dot,where=ks>0);dot[0,0,0]=0
    for j in range(3):N[j]-=kk[j]*dot
    del dot
    mask=ks<=(2*K)**2
    leak=max(float(np.max(abs(N[j][~mask]))) for j in range(3))
    for j in range(3):N[j][~mask]=0
    div=max(float(np.max(abs(sum(kk[j]*N[j] for j in range(3))))),0.)
    # Full norm and separately native Galerkin norm: omitted generated modes have no inner product with q.
    weight=np.ones(M//2+1);weight[1:-1]=2
    fn=0.;gn=0.;rm=0.
    for j in range(3):
        vv=abs(N[j])**2*ks*weight[None,None,:]
        fn+=float(np.sum(vv));gn+=float(np.sum(vv,where=ks<=cut**2));rm+=float(np.sum(vv,where=ks>cut**2));del vv
    nh=N[(slice(None),)+idx].copy()
    return nh,half,M,fn,gn,rm,leak,div

def audit(file,meta,history,kappa):
    with np.load(file) as z:
        raw=z["u"];x=z["x"];t=float(z["t"]);nu=float(z["nu"]);n=int(z["n"]);E0=float(z["E0"]);steps=int(z["steps"])
    sha=hsh(raw);pair=hsh(x);m=moments(raw);Z,A,B=m["Z"],m["A"],m["B"]
    assert abs(meta["Z"]-Z)<1e-10*max(1.,Z)
    k,v,K=W.load_modes(raw);del raw
    cut=n//3-1;nh,half,M,fn,gn,rm,leak,div=full_nonlinear(k,v,K,cut)
    k2=np.sum(k*k,axis=1).astype(float);vh=v[:,half];kh=k2[half];wh=np.where(k[half,2]==0,1.,2.)
    if Z>0 and A>0:
        qh=(kh-A/Z)*vh
        rn=float(np.sum(abs(qh)**2*kh*wh))
        inner=float(np.sum((nh*np.conj(qh)).real*kh*wh))
        C=inner/A;V=rn/A;Vvar=B/A-A/Z
        chi=inner/math.sqrt(fn*rn) if fn>0 and rn>0 else 0.
        chin=inner/math.sqrt(gn*rn) if gn>0 and rn>0 else 0.
        assert abs(V-Vvar)<1e-9*max(1.,abs(V),abs(Vvar))
        assert abs(chi)<=1.+1e-10 and abs(chin)<=1.+1e-10
        # exact half-log frequency evolution using unweighted contractions
        P=float(np.sum((nh*np.conj(vh)).real*kh*wh));P2=float(np.sum((nh*np.conj(vh)).real*kh**2*wh))
        net=C-nu*V
        signed_log=.5*((2*P2-2*nu*B)/A-(2*P-2*nu*A)/Z)
        assert abs(net-signed_log)<1e-9*max(1.,abs(net),abs(signed_log))
    else:
        rn=inner=C=V=Vvar=chi=chin=P=P2=net=signed_log=0.
    rec=None
    if history["complete_t0"] and Z>0 and A>0:
        Z0=history["Z0"];Ms=max([p["Z"] for p in history["samples"] if p["t"]<=t+1e-10]+[Z]);X=Ms/Z0
        Qrec=2*E0*A/(Ms*Z)
        rec=dict(M_sampled_lower=Ms,M0=Z0,X_sampled=X,Q_rec_sampled=Qrec,Omega_sampled=Qrec>kappa,kappa=kappa,H_inv_sampled=nu**4*A/(Ms**2*Z),
            weighted_cost_sampled=max(chi,0.)**2*fn/(4*nu*A*X),native_weighted_cost_sampled=max(chin,0.)**2*gn/(4*nu*A*X),record_scope="observed checkpoint and trace sample maximum only, not continuous or every-step record")
    return dict(t=t,n=n,steps=steps,nu=nu,field_sha=sha,pair_sha=pair,archive_sha=meta["archive"],trace_hash_verified=meta["trace_match"],sidecar_verified=meta["sidecar"],**m,E0=E0,K=K,padding=M,full_grad_N_sq=fn,native_grad_N_sq=gn,removed_grad_N_sq=rm,centered_grad_q_sq=rn,inner=inner,chi=chi,chi_native=chin,C_N=C,V=V,V_moments=Vvar,nuV=nu*V,net=net,signed_half_log_frequency_rate=signed_log,P=P,P2=P2,zero_norms=dict(f=fn==0,r=rn==0,A=A==0,Z=Z==0),pressure_projection_divergence=div,outside_support_leakage=leak,record=rec)

def read_traces(root):
    rr=[]
    for f in root.rglob("trace.jsonl"):
        for l in f.read_text().splitlines():
            if l.strip():
                q=json.loads(l)
                if "Z" in q:rr.append(q)
    return rr
def inventory(root):
    traces=read_traces(root);out=[]
    for f in sorted(root.rglob("*.npz")):
        try:
            with np.load(f) as z:
                if not all(k in z for k in ("u","x","t","n","E0","nu","steps")):continue
                t=float(z["t"]);n=int(z["n"]);raw=z["u"];sha=hsh(raw);pair=hsh(z["x"]);m=moments(raw)
        except Exception as e:raise RuntimeError(f"unreadable native checkpoint {f}: {e}")
        with f.open("rb") as fp:arch=hashlib.file_digest(fp,"sha256").hexdigest()
        sf=f.with_suffix(".sha256")
        if sf.exists():assert sf.read_text().split()[0]==arch
        matches=[q for q in traces if abs(q["t"]-t)<1e-10 and q.get("n")==n and "hash" in q and "pairSha" in q]
        if matches:assert any(q["hash"]==sha and q["pairSha"]==pair for q in matches),(f,t,n)
        out.append(dict(path=str(f),t=t,n=n,field=sha,pair=pair,archive=arch,trace_match=bool(matches),sidecar=sf.exists(),**m))
    return out,traces

def main(a):
    own=Path(a.own);meta,trace=inventory(own)
    prev=[];pt=[]
    if a.previous:
        prev,pt=inventory(Path(a.previous))
    samples=[dict(t=q["t"],Z=q["Z"]) for q in trace+pt+meta+prev]
    zero=[q["Z"] for q in samples if abs(q["t"])<1e-10]
    # only attach record when actual chain from t0 supplied and time coverage provenance declared
    h=dict(complete_t0=bool(zero) and a.contiguous_chain,Z0=zero[0] if zero else None,samples=samples)
    rows=[]
    for q in meta:
        if a.only and Path(q["path"]).name!=a.only:continue
        row=audit(Path(q["path"]),q,h,a.kappa);rows.append(row);Path("actual_covariance.json").write_text(json.dumps(rows,indent=2))
        print("ACTUAL_COVARIANCE_RESULT",json.dumps(row),flush=True)
    assert rows
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--own",required=True);p.add_argument("--previous");p.add_argument("--only");p.add_argument("--contiguous-chain",action="store_true");p.add_argument("--kappa",type=float,default=.5);main(p.parse_args())
