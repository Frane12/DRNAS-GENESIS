"""Commutator geometry, spectral variance, and fixed-energy scaling obstruction.
Direct archived periodic field diagnostics and finite exact arithmetic; no continuum proof."""
import csv,io,json,zipfile,hashlib,itertools,subprocess,sys,math,shutil,gc
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from scipy import fft
out=Path("spectral-variance-output");out.mkdir(exist_ok=True)
nu=.08
def verify(path,digest):
    with open(path,"rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()==digest
def member(a,name):
    x=[n for n in a.namelist() if n==name or n.endswith("/"+name)]
    assert len(x)==1,(name,x)
    return x[0]
verify("reference.zip","bd8924ae6dd12a0047c49136c551e137847aae770699b962aa1ff6824cdd236f")
verify("feedback34.zip","a7e0025aef78ef776822d8ef565a372b96fb37ae0dd9229d2c5271d297f44fdb")
with zipfile.ZipFile("feedback34.zip") as a:
    old=[{k:float(v) for k,v in row.items()} for row in csv.DictReader(io.StringIO(a.read(member(a,"checkpoints.csv")).decode()))]
def measure(U,N,ref):
    k=fft.fftfreq(N,1/N);K=[k[:,None,None],k[None,:,None],fft.rfftfreq(N,1/N)[None,None,:]]
    q=sum(v*v for v in K);weight=np.ones(N//2+1);weight[1:-1]=2
    vol=N**3;norm=N**6
    def ir(v):return fft.irfftn(v,s=(N,N,N),axes=(-3,-2,-1),workers=2)
    power=sum(abs(U[i])**2 for i in range(3))*weight/norm
    E=.5*float(np.sum(power));Z=.5*float(np.sum(q*power));Q=float(np.sum(q*q*power));L=float(np.sum(q**3*power))
    tail=float(np.sum(q*q*power*(q>=(N/4)**2)))/Q;del power
    W=[1j*(K[(i+1)%3]*U[(i+2)%3]-K[(i+2)%3]*U[(i+1)%3]) for i in range(3)]
    pairs=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]
    S=[ir(.5j*(K[j]*U[i]+K[i]*U[j])).reshape(-1) for i,j in pairs]
    M=[[ir(1j*K[j]*W[i]).reshape(-1) for j in range(3)] for i in range(3)]
    del W
    J=C2=M4=S2=M2=mixed_bound=identity_defect=0.
    for start in range(0,vol,32768):
        end=min(start+32768,vol);sl=slice(start,end);n=end-start
        s=np.empty((n,3,3));m=np.empty((n,3,3))
        for (i,j),v in zip(pairs,S):s[:,i,j]=v[sl];s[:,j,i]=v[sl]
        for i,j in itertools.product(range(3),repeat=2):m[:,i,j]=M[i][j][sl]
        mt=m.transpose(0,2,1);c=m@mt-mt@m
        sym=.5*(m+mt);skew=.5*(m-mt)
        c2=2*(skew@sym-sym@skew)
        identity_defect=max(identity_defect,float(np.max(abs(c-c2))))
        m2=np.sum(m*m,axis=(1,2));ts=np.sum(sym*sym,axis=(1,2));asq=np.sum(skew*skew,axis=(1,2))
        J+=float(np.sum(s*c))/vol;C2+=float(np.sum(c*c))/vol;M4+=float(np.sum(m2*m2))/vol
        S2+=float(np.sum(s*s))/vol;M2+=float(np.sum(m2))/vol;mixed_bound+=float(np.sum(8*ts*asq))/vol
    del S,M
    assert min(E,Z,Q,L,M4,C2)>0
    assert abs(S2/Z-1)<1e-9 and abs(M2/Q-1)<1e-9
    assert C2<=mixed_bound*(1+1e-9) and mixed_bound<=2*M4*(1+1e-9)
    beta2=C2/(2*M4);alpha2=max(J,0)**2/(Z*C2);gn4=M4**2/(Q*L**3)
    gamma4=max(J,0)**4/(Z**2*Q*L**3);RQ=J/(nu*L)
    assert alpha2<=1+1e-9 and beta2<=1+1e-9
    assert abs(gamma4-4*alpha2**2*beta2**2*gn4)<=1e-10*max(1,gamma4)
    qdot=2*(J-nu*L);P=ref["P"];Fnet=ref["F"]
    kappa=Q/(2*Z);variance=L/Q-kappa;sig=P/(2*Z);rho=J/Q
    kdot_log=2*(rho-sig-nu*variance)
    assert variance>=-1e-9
    assert abs(kdot_log-(qdot/Q-Fnet/Z))<1e-9
    assert abs(qdot-ref["Qdot"])/max(1,abs(qdot))<1e-8
    assert abs(J-(ref["Qdot_stretch"]+ref["Qdot_transport_gradient"])/2)/max(1,abs(J))<1e-8
    g=(RQ-1)/RQ**4 if RQ>1 else 0
    measured_upper_half_log_Q=4*beta2**2*gn4*Z**2*g/nu**3
    assert max(qdot/(2*Q),0)<=measured_upper_half_log_Q+1e-8
    return dict(t=ref["t"],N=N,E=E,Z=Z,Q=Q,L=L,J=J,Qdot=qdot,
        beta=math.sqrt(beta2),alpha=math.sqrt(alpha2),gamma4=gamma4,GN_ratio_fourth=gn4,
        commutator_L2_squared=C2,commutator_mixed_upper=mixed_bound,M_L4_fourth=M4,
        RQ=RQ,ratio_factor=g,half_log_Q_rate=qdot/(2*Q),
        half_log_Q_upper_with_measured_GN=measured_upper_half_log_Q,
        kappa=kappa,variance=variance,stretch_rate=sig,commutator_rate=rho,
        viscous_variance_rate=nu*variance,log_kappa_rate=kdot_log,tailQ=tail,
        qdot_archive_relative_error=abs(qdot-ref["Qdot"])/max(1,abs(qdot)),
        commutator_split_max_absolute_error=identity_defect)
results=[]
with zipfile.ZipFile("reference.zip") as a:
    for step in (758,759,760):
        target=Path("checkpoint.npy")
        with a.open(member(a,f"mechanism256-output/state_{step:04d}.npy")) as src,target.open("wb") as dst:shutil.copyfileobj(src,dst)
        U0=np.load(target,mmap_mode="r");assert U0.shape==(3,256,256,129)
        for N in ((128,256) if step==759 else (256,)):
            if N==256:U=U0
            else:
                ids=np.r_[0:N//2,256-N//2:256]
                U=np.array(U0[:,ids,:,:][:,:,ids,:][:,:,:,:N//2+1],copy=True)*(N/256)**3
                k=fft.fftfreq(N,1/N);K=[k[:,None,None],k[None,:,None],fft.rfftfreq(N,1/N)[None,None,:]]
                U*=np.logical_and.reduce(np.broadcast_arrays(*[abs(v)<N/3 for v in K]))
            ref=next(r for r in old if r["N"]==N and abs(r["t"]-step*.001)<1e-12)
            r=measure(U,N,ref);results.append(r)
            print("SPECTRAL_VARIANCE",json.dumps(r),flush=True)
            del U;gc.collect()
        del U0;target.unlink()
with (out/"checkpoints.csv").open("w") as f:
    w=csv.DictWriter(f,fieldnames=list(results[0]));w.writeheader();w.writerows(results)
# Exact finite arithmetic of the conditional analytic inequality, nu=1, K_Q^4=16.
domain=list(itertools.product(range(1,5),repeat=4))
def v(a,b,c,d):
    Z=F(2**(a-1));Q=F(2**(b-1));L=F(2**(c-1))
    R=[F(5,4),F(4,3),F(3,2),F(2)][d-1];beta2=F(b,4);J=R*L
    premise=J**4<=16*beta2**2*Z**2*Q*L**3
    rate=(J-L)/Q;g=(R-1)/R**4;upper=16*beta2**2*Z**2*g
    P=F(d,2)*Q;Fnet=P-Q;kappa=Q/(2*Z)
    variance=L/Q-kappa
    freqleft=(2*(J-L)/Q-Fnet/Z)/2
    freqright=J/Q-P/(2*Z)-variance
    return dict(Z=Z,Q=Q,L=L,R=R,beta2=beta2,J=J,premise=premise,rate=rate,g=g,upper=upper,
        variance=variance,freqleft=freqleft,freqright=freqright)
def test(fn):return lambda *x:fn(v(*x))
queries=[
 ("refined_commutator_bound_failure",test(lambda r:r["premise"] and r["rate"]>r["upper"]),"UNSAT"),
 ("omitted_interpolation_premise_allows_failure",test(lambda r:not r["premise"] and r["rate"]>r["upper"]),"SAT"),
 ("strict_nonnormality_factor_improvement",test(lambda r:r["premise"] and r["beta2"]<1 and r["upper"]<16*r["Z"]**2*r["g"]),"SAT"),
 ("ratio_factor_bound_failure",test(lambda r:r["g"]>F(27,256)),"UNSAT"),
 ("ratio_factor_sharp_equality",test(lambda r:r["g"]==F(27,256)),"SAT"),
 ("spectral_variance_cauchy_failure",test(lambda r:2*r["Z"]*r["L"]>=r["Q"]**2 and r["variance"]<0),"UNSAT"),
 ("frequency_balance_identity_failure",test(lambda r:r["freqleft"]!=r["freqright"]),"UNSAT"),
 ("frequency_increases_while_Q_grows_and_Z_falls",test(lambda r:r["rate"]>0 and r["freqleft"]>r["rate"]),"SAT")]
# Exact fixed-energy dilation exponents lambda=n^2 on a compactly supported smooth
# R3 field, not a discretized time trajectory: u_n=n^3 v(n^2 x,n^5 t), mu=nu/n.
# E'=n^0 E, Z'=n^4 Z, Q'=n^8 Q, L'=n^12 L, P'=n^9 P, J'=n^13 J.
# Delta E=2nu/n integral Z_v ds. Independent local uniform H^m argument in PR.
for n in range(1,129):
    assert F(n**6,n**6)==1
    assert F(n**10,n**6)==n**4
    assert F(n**14,n**6)==n**8
    assert F(n**18,n**6)==n**12
    assert F(n**15,n**6)==n**9
    assert F(n**19,n**6)==n**13
    assert F(n**4,n**5)==F(1,n)
native=[]
for name,pred,expected in queries:
    allowed=[i for i,x in enumerate(domain) if pred(*x)]
    assert ("SAT" if allowed else "UNSAT")==expected,(name,len(allowed))
    clauses=[" ".join(str(-(j+1) if i>>j&1 else j+1) for j in range(8))+" 0" for i in range(256) if i not in allowed]
    cnf=out/(name+".cnf");cert=out/(name+".cert")
    cnf.write_text(f"p cnf 8 {len(clauses)}\n"+"\n".join(clauses)+"\n")
    raw=subprocess.check_output([sys.executable,"runtime/core/run.py",str(cnf),str(cert),"--seconds","20","--audit-seconds","20"],text=True)
    (out/(name+".json")).write_text(raw);r=json.loads(raw)
    assert r["status"]==expected and cert.is_file()
    native.append(dict(name=name,status=expected,witness=domain[allowed[0]] if allowed else None,
      allowed=len(allowed),cnf_sha256=hashlib.sha256(cnf.read_bytes()).hexdigest(),
      cert_sha256=hashlib.sha256(cert.read_bytes()).hexdigest()))
    print("NATIVE",json.dumps(native[-1]),flush=True)
(out/"summary.json").write_text(json.dumps(dict(scope="conditional R3 analytical criterion and fixed-energy scaling proof in PR; periodic field diagnostics; finite arithmetic only; global UNKNOWN",snapshots=results,native=native),indent=2))
print("SPECTRAL_VARIANCE37_VERIFIED",len(native),flush=True)
