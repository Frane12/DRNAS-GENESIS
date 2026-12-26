"""Actual extreme N224 anchor; global covariance not requiring material pair."""
import json,hashlib,math,sys
from pathlib import Path
import numpy as np
import native_actual_gradient_covariance as C
import native_signed_W_dynamics as W
p=Path(sys.argv[1])
with p.open("rb") as f:archive=hashlib.file_digest(f,"sha256").hexdigest()
assert archive=="d48de882b6b9314f84926e04cf2ab414e0c3c76ce0942861d8cf1a30ea0c76d0"
with np.load(p) as z:
    u=z["u"];t=float(z["t"]);nu=float(z["nu"]);n=int(z["n"]);cut=int(z["cut"]) if "cut" in z else (n-1)//3;E0=float(z["E0"]) if "E0" in z else None;keys=list(z.keys())
assert C.hsh(u)=="c3cd7e0b40fee24acad4ba9a39ab3de9818eba041020b40cea9e57fbdc6e75a3"
m=C.moments(u);E,Z,A,B=[m[k] for k in ("E","Z","A","B")];k,v,K=W.load_modes(u);del u
nh,half,M,fn,gn,rm,leak,div=C.full_nonlinear(k,v,K,cut)
kh=np.sum(k[half]*k[half],axis=1).astype(float);vh=v[:,half];wh=np.where(k[half,2]==0,1.,2.)
q=(kh-A/Z)*vh;rn=float(np.sum(abs(q)**2*kh*wh));inner=float(np.sum((nh*np.conj(q)).real*kh*wh))
chi=inner/math.sqrt(fn*rn) if fn>0 and rn>0 else 0.;chin=inner/math.sqrt(gn*rn) if gn>0 and rn>0 else 0.
CN=inner/A;V=rn/A;Vvar=B/A-A/Z;P=float(np.sum((nh*np.conj(vh)).real*kh*wh));P2=float(np.sum((nh*np.conj(vh)).real*kh**2*wh));net=CN-nu*V
identity=.5*((2*P2-2*nu*B)/A-(2*P-2*nu*A)/Z)
assert abs(V-Vvar)<1e-8*max(1.,abs(V)) and abs(net-identity)<1e-8*max(1.,abs(net))
# Prior archived global moment audit established these sampled values conditional on observed record, not full unsaved trajectory.
Z0=1348.250064;Ms=3451.5094279374757;X=Ms/Z0
out=dict(t=t,n=n,nu=nu,archive_sha=archive,record_scope="same prior archived sampled M, not full accepted-step record",keys=keys,**m,E0=E0,K=K,padding=M,full_grad_N_sq=fn,native_grad_N_sq=gn,removed_grad_N_sq=rm,centered_grad_q_sq=rn,inner=inner,chi=chi,chi_native=chin,C_N=CN,V=V,V_moments=Vvar,nuV=nu*V,net=net,signed_half_log_frequency_rate=identity,P=P,P2=P2,projection_divergence=div,outside_support_leakage=leak,record=dict(M_sampled_lower=Ms,M0=Z0,X_sampled=X,Q_rec_sampled=2*E0*A/(Ms*Z) if E0 is not None else None,H_inv_sampled=nu**4*A/(Ms**2*Z),weighted_cost_sampled=max(chi,0.)**2*fn/(4*nu*A*X)))
print("ACTUAL_EXTREME_COVARIANCE_RESULT",json.dumps(out),flush=True)
Path("actual_extreme_covariance.json").write_text(json.dumps(out,indent=2))
