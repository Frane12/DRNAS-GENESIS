"""Material signed gradient-source jets to order three, with full generated Fourier support.
Coefficients Taylor normalized. Direct independent Gamma derivative consistency.
No continuum interval certification: double precision polynomial at archived field.
"""
import argparse,json,math,hashlib
from pathlib import Path
import numpy as np
from scipy import fft
import nemesis_blind_global_signed_new as F
B=F.B

def conv(a,b,op,n):
    return sum(op(a[j],b[n-j]) for j in range(n+1))

def series_inv(x):
    y=[1/x[0]]
    for n in range(1,len(x)):y.append(-sum(x[j]*y[n-j] for j in range(1,n+1))/x[0])
    return np.array(y)
def series_sqrt(x):
    assert x[0]>0
    y=[np.sqrt(x[0])]
    for n in range(1,len(x)):y.append((x[n]-sum(y[j]*y[n-j] for j in range(1,n)))/(2*y[0]))
    return np.array(y)

def phase_poly(g,X,n):
    # Evaluate exact exponential coefficient recursion with finite material Taylor X.
    pp=[g.phase(X[0])]
    a=[None]+[1j*sum(g.k[j]*X[k][j] for j in range(3)) for k in range(1,n+1)]
    for k in range(1,n+1): pp.append(sum(j*a[j]*pp[k-j] for j in range(1,k+1))/k)
    return pp
def eval_coefficient(g,spec,pp,n,mult=1):
    if spec[0].ndim==4:return sum(np.einsum("cxyz,xyz->c",spec[j],pp[n-j]*mult,optimize=False) for j in range(n+1)).real
    return sum(np.einsum("xyz,xyz->",spec[j],pp[n-j]*mult,optimize=False) for j in range(n+1)).real

def spectral_jets(g0,u0,nu):
    # Determine actual exact nonzero spectral support, not a floating magnitude cutoff.
    support=np.any(u0!=0,axis=0);K=int(math.ceil(math.sqrt(float(g0.k2[support].max()))))
    assert K<=g0.cut
    M=fft.next_fast_len(10*K+2,real=True)
    while M%2:M=fft.next_fast_len(M+1,real=True)
    assert M>10*K
    g=B.Grid(M,2);u=B.embed(u0,g0,g) if M>=g0.n else None
    if u is None:
        # g0 has many zero-padding modes; embed only exact nonzero coefficients.
        u=np.zeros((3,M,M,M),complex);q=np.where(support);dest=tuple(g0.f[x]%M for x in q);u[(slice(None),)+dest]=u0[(slice(None),)+q]
    us=[u];pr=[];real=[];om=[]
    for n in range(4):
        # Each u^[n] has support (n+1)K; products at this order at most (n+2)K.
        real.append(g.inv(us[n]));om.append(g.inv(g.curl(us[n])))
        rr=np.zeros_like(real[0]);kin=np.zeros_like(real[0][0])
        for j in range(n+1):
            rr+=B.cross(real[j],om[n-j]);kin+=.5*np.sum(real[j]*real[n-j],axis=0)
        N=g.fwd(rr);del rr
        pp=-1j*g.dotk(N)*g.ki-g.fwd(kin);del kin
        pp[0,0,0]=0
        mask=g.k2<=((n+2)*K)**2
        # Exact polynomial support zero outside: log roundoff leakage before masking.
        leakage=max(float(np.max(abs(N[:,~mask]))),float(np.max(abs(pp[~mask])))) if np.any(~mask) else 0.
        pr.append(pp*mask)
        un=(g.project(N)-nu*g.k2*us[n])/(n+1);un*=mask
        us.append(un);del N,pp,un,mask
        print("JET_ORDER",json.dumps(dict(n=n,padding=M,K=K,max_leakage=leakage)),flush=True)
    del real,om
    return g,us,pr,K

def material(g,us,pr,pos):
    X=[np.array(pos,float)]
    for n in range(4):
        pp=phase_poly(g,X,n);X.append(eval_coefficient(g,us,pp,n)/(n+1));del pp
    pp=phase_poly(g,X,4)
    U=np.array([eval_coefficient(g,us,pp,n) for n in range(4)])
    G=np.array([np.column_stack([eval_coefficient(g,us,pp,n,1j*g.k[j]) for j in range(3)]) for n in range(5)])
    Hp=np.array([np.array([[eval_coefficient(g,pr,pp,n,-g.k[i]*g.k[j]) for j in range(3)] for i in range(3)]) for n in range(4)])
    LapG=np.array([np.column_stack([eval_coefficient(g,us,pp,n,-g.k2*1j*g.k[j]) for j in range(3)]) for n in range(4)])
    return dict(X=np.array(X),U=U,G=G,Hp=Hp,LapG=LapG)
def material_source(g0,u0,x,nu):
    g,us,pr,K=spectral_jets(g0,u0,nu);a,b=[material(g,us,pr,p) for p in x]
    poisson=[np.array([np.trace(v["Hp"][n])+conv(v["G"],v["G"],lambda A,B:float(np.trace(A@B)),n) for n in range(4)]) for v in [a,b]]
    poisson_scaled=max(abs(e[n])/max(1.,abs(np.trace(v["Hp"][n]))) for e,v in zip(poisson,[a,b]) for n in range(4))
    assert poisson_scaled<1e-7,(poisson,poisson_scaled)
    T=a["G"]-b["G"];DX=a["X"]-b["X"];DU=a["U"]-b["U"]
    Kdiff=a["Hp"]-b["Hp"];Y=np.array([B.tf(d) for d in Kdiff]);S=np.array([B.sym(t) for t in T[:4]])
    GG=np.array([conv(a["G"],a["G"],np.matmul,n)-conv(b["G"],b["G"],np.matmul,n) for n in range(4)])
    L=a["LapG"]-b["LapG"];contraction=lambda p,q:float(np.sum(p*q))
    pc=np.array([-conv(S,Y,contraction,n) for n in range(4)])
    sc=np.array([-conv(T,GG,contraction,n) for n in range(4)])
    vc=np.array([nu*conv(T,L,contraction,n) for n in range(4)])
    gam=np.array([.5*conv(T,T,contraction,n) for n in range(5)])
    dgam=np.array([(n+1)*gam[n+1] for n in range(4)])
    balance=pc+sc+vc-dgam
    tol=max(abs(balance[n])/max(1.,abs(pc[n]),abs(sc[n]),abs(vc[n]),abs(dgam[n])) for n in range(4))
    assert tol<1e-7,(balance,tol)
    rr=series_sqrt(np.array([conv(DX,DX,np.dot,n) for n in range(4)]));ri=series_inv(rr)
    nvec=np.array([conv(DX[:4],ri,lambda v,s:v*s,n) for n in range(4)])
    q=np.array([conv(nvec,DU,np.dot,n) for n in range(4)])
    bc=np.array([-conv(q,ri,lambda p,s:p*s,n) for n in range(4)])
    # Full matrix material pressure/gradient coefficients and pair geometry saved for audits.
    fac=np.array([math.factorial(n) for n in range(4)])
    out=dict(K=K,padding=g.n,order=3,
      coefficients={"pressure":pc.tolist(),"self":sc.tolist(),"visc_direct":vc.tolist(),"Gamma_prime":dgam.tolist(),"rho":rr.tolist(),"q":q.tolist(),"b":bc.tolist(),"n":nvec.tolist()},
      derivatives={k:(fac*v).tolist() for k,v in [("pressure",pc),("self",sc),("visc_direct",vc),("Gamma_prime",dgam),("rho",rr),("q",q),("b",bc)]},
      balance_coefficients=balance.tolist(),max_scaled_balance_error=tol,poisson_material_coefficients=[e.tolist() for e in poisson],poisson_max_scaled_error=poisson_scaled,endpoints=[{k:v.tolist() for k,v in p.items()} for p in [a,b]])
    return out

def main(a):
    prev=Path(a.previous);summ=json.loads((prev/"summary.json").read_text());assert summ["id"]==a.id and summ["lane"]=="spatial" and summ["forecast_sha"]=="0762e9a8ca51462eb04347cb49268b7a835d8edf6710e8a981da89d04816f44d"
    t=0. if a.state=="initial" else summ["accepted"];name=f"t{t:.8f}_N48";file=prev/(name+".npz")
    sha=hashlib.sha256(file.read_bytes()).hexdigest();assert sha==(prev/(name+".sha256")).read_text().split()[0]
    z=np.load(file);u=z["u"];x=z["x"];nu=float(z["nu"]);g=B.Grid(int(z["n"]),2);B.NU=nu
    assert abs(float(z["t"])-t)<1e-12
    trace=[json.loads(l) for l in (prev/"trace.jsonl").read_text().splitlines() if l.strip()]
    row=next(r for r in trace if abs(r["t"]-t)<1e-12)
    assert row["hash"]==F.hsh(u) and row["pairSha"]==F.hsh(x)
    out=material_source(g,u,x,nu)
    # Separate legacy actual full derivative evaluation at same field, independent formula.
    d=F.state(g,u,x,t,float(z["loss"]),float(z["E0"]),float(z["dt"]),True)
    errors={}
    for key,prime in F.EVENTS.items():
        errors[key+"0"]=abs(out["derivatives"][key][0]-d[key])/max(1.,abs(d[key]))
        errors[key+"1"]=abs(out["derivatives"][key][1]-d[prime])/max(1.,abs(d[prime]))
    assert max(errors.values())<1.e-7,errors
    out.update(id=a.id,t=t,state=a.state,field_sha=F.hsh(u),pair_sha=F.hsh(x),checkpoint_sha=sha,nu=nu,legacy_independent_scaled_errors=errors)
    Path(a.output).write_text(json.dumps(out,indent=2,allow_nan=False))
    print("MATERIAL_SIGNED_JETS",json.dumps({k:v for k,v in out.items() if k!="endpoints"}),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--previous",required=True);p.add_argument("--id",required=True);p.add_argument("--state",choices=["initial","terminal"],required=True);p.add_argument("--output",default="signed_material_jets.json");main(p.parse_args())
