"""Geometry-weight dynamics and direct 256 checkpoint measurements.
Numerical quadrature and finite scalar controls, not continuum regularity proof."""
import csv, io, json, zipfile, hashlib, itertools, subprocess, sys, math
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from scipy import fft
out=Path("weight-dynamics-output");out.mkdir(exist_ok=True)
sources=[
 ("six96-nu001","six001.zip","a9d29a3ae10d5a03555386e0ef6a2865f60be1f44960ab394976094b9111114f",.01,96),
 ("six96-nu004","six004.zip","8c207bc48ac248887806a788c7f90fc83fc4d6beb4f0919117829aa17d50c62d",.04,96),
 ("six128-nu001","fine001.zip","8613886af83702315bf3c0e6ad07fb761bc4a1c1feab55efa8910a43d99298f4",.01,128)]
def digest(path,expected):
    with open(path,"rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()==expected
def member(z,name):
    names=[n for n in z.namelist() if n==name or n.endswith("/"+name)]
    assert len(names)==1,(name,names)
    return names[0]
def read(path,sha,name):
    digest(path,sha)
    with zipfile.ZipFile(path) as a:
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(io.StringIO(a.read(member(a,name)).decode()))]
def write(name,data):
    if data:
        with (out/name).open("w") as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
def enrich(r,nu):
    r=dict(r);Z=r["Z"];Q=r["Q"];P=r["P"];C=r["capacity"];Qm=r["Qmag"]
    assert Z>0 and Q>0 and C>0 and 0<=Qm<=Q*(1+1e-10)
    eta=max(P,0)/C;m=min(1.,Qm/Q);mu=min(1.,m+2*Z/Q);R=P/(nu*Q)
    g=(R-1)/R**4 if R>1 else 0.
    G=eta**4*m**3;Y=G*Z;W=Y*g
    r.update(eta=eta,m=m,G=G,Y=Y,R=R,g=g,W=W,H=max(P-nu*Q,0)/Z**2,
        periodic_G=eta**4*mu**3,periodic_W=eta**4*mu**3*Z*g,
        K_required_fourth=C**4/(Z**3*Qm**3) if Qm>0 else None)
    return r
def peak(g,key):
    r=max(g,key=lambda x:x[key]);return {"value":r[key],"t":r["t"]}
def changes(a,b):
    # Exact two-endpoint product rule, even at R=1 because g is clipped.
    dY=b["Y"]-a["Y"];dg=b["g"]-a["g"];dW=b["W"]-a["W"]
    growth=.5*(a["G"]+b["G"])*(b["Z"]-a["Z"])
    geow=.5*(a["Z"]+b["Z"])*(b["G"]-a["G"])
    yterm=.5*(a["g"]+b["g"])*dY
    rterm=.5*(a["Y"]+b["Y"])*dg
    return dict(t0=a["t"],t1=b["t"],delta_Y=dY,delta_W=dW,
        Y_enstrophy= growth,Y_geometry=geow,W_Y=yterm,W_ratio=rterm,
        Y_defect=dY-growth-geow,W_defect=dW-yterm-rterm,
        geometry_suppression_rate=-(math.log(b["G"]/a["G"])) if min(a["G"],b["G"])>0 else None,
        log_Z_growth=math.log(b["Z"]/a["Z"]))
def report(label,g,nu,N):
    active=[r for r in g if r["R"]>1]
    aa=[(a,b) for a,b in zip(g,g[1:]) if a["R"]>1 and b["R"]>1]
    edges=[changes(a,b) for a,b in aa];cross=[]
    for a,b in zip(g,g[1:]):
        if a["R"]>1>=b["R"]:
            cross.append(dict(**changes(a,b),before={k:a[k] for k in ("t","Z","R","eta","m","G","Y","W","H")},
                after={k:b[k] for k in ("t","Z","R","eta","m","G","Y","W","H")}))
    info=dict(label=label,N=N,nu=nu,samples=len(g),active_samples=len(active),active_intervals=len(edges),
        rising_Y=sum(b["Y"]>a["Y"] for a,b in aa),rising_G=sum(b["G"]>a["G"] for a,b in aa),
        falling_W_despite_rising_Y=sum(b["W"]<a["W"] and b["Y"]>a["Y"] for a,b in aa),
        G_depletion_beats_Z_growth=sum(e["geometry_suppression_rate"] is not None and e["geometry_suppression_rate"]>=e["log_Z_growth"] for e in edges),
        peak_G=peak(active,"G") if active else None,peak_Y=peak(active,"Y") if active else None,peak_W=peak(active,"W") if active else None,
        max_H=peak(g,"H"),crossings=cross,integral_W_ds=sum((b["t"]-a["t"])*(a["W"]*a["Z"]+b["W"]*b["Z"])/2 for a,b in zip(g,g[1:])),
        max_product_defect=max([abs(e["Y_defect"])+abs(e["W_defect"]) for e in edges]+[0.]))
    write(label+".csv",g);write(label+"-edges.csv",edges)
    print("WEIGHT_DYNAMICS",json.dumps(info),flush=True)
    return info
results=[]
for label,path,sha,nu,N in sources:
    data=read(path,sha,"result/losses.csv")
    g=[enrich(dict(r,Q=r["nuQ"]/nu,Qmag=r["Dmag"]/nu),nu) for r in data if r["region"]==0]
    info=report(label,g,nu,N);info["max_tailQ"]=max(r["tailQ"] for r in g);results.append(info)

# Read the actual stored reference fields. Nested file names are resolved uniquely.
refsha="bd8924ae6dd12a0047c49136c551e137847aae770699b962aa1ff6824cdd236f"
digest("reference.zip",refsha)
with zipfile.ZipFile("reference.zip") as a:
    trace=[{k:float(v) for k,v in r.items()} for r in csv.DictReader(io.StringIO(a.read(member(a,"mechanism256-output/trace.csv")).decode()))]
    states=[n for n in a.namelist() if n.split("/")[-1] in ("state_0758.npy","state_0759.npy","state_0760.npy") and "mechanism256-output" in n]
    assert len(states)==3,states
    states.sort()
    snapshot=[]
    for name in states:
        step=int(name.split("/")[-1][6:10])
        ref=trace[step];assert abs(ref["t"]-step*.001)<1e-12
        target=Path("checkpoint.npy")
        with a.open(name) as src,target.open("wb") as dst:
            import shutil
            shutil.copyfileobj(src,dst)
        U0=np.load(target,mmap_mode="r");assert U0.shape==(3,256,256,129)
        for N in (128,256):
            if N==256:U=U0
            else:
                ids=np.r_[0:N//2,256-N//2:256]
                U=np.array(U0[:,ids,:,:][:,:,ids,:][:,:,:,:N//2+1],copy=True)*(N/256)**3
            k=fft.fftfreq(N,1/N);K=[k[:,None,None],k[None,:,None],fft.rfftfreq(N,1/N)[None,None,:]]
            q=sum(v*v for v in K)
            if N<256:U*=np.logical_and.reduce(np.broadcast_arrays(*[abs(v)<N/3 for v in K]))
            weight=np.ones(N//2+1);weight[1:-1]=2
            def ir(v):return fft.irfftn(v,s=(N,N,N),axes=(-3,-2,-1),workers=2)
            power=np.sum(abs(U)**2,axis=0)*weight/N**6
            E=.5*float(np.sum(power));Z=.5*float(np.sum(q*power));Q=float(np.sum(q*q*power))
            tail=float(np.sum(q*q*power*(q>=(N/4)**2)))/Q
            del power
            W=[1j*(K[(i+1)%3]*U[(i+2)%3]-K[(i+2)%3]*U[(i+1)%3]) for i in range(3)]
            w=[ir(v) for v in W];w2=sum(v*v for v in w)
            pairs=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]
            S=[];P=0.
            for i,j in pairs:
                s=ir(.5j*(K[j]*U[i]+K[i]*U[j]))
                S.append(s.reshape(-1))
                P+=(1 if i==j else 2)*float(np.mean(w[i]*w[j]*s))
            Csum=0.;flat=w2.reshape(-1)
            for i in range(0,N**3,32768):
                j=min(i+32768,N**3);A=np.empty((j-i,3,3))
                for (x,y),s in zip(pairs,S):A[:,x,y]=s[i:j];A[:,y,x]=s[i:j]
                Csum+=float(np.dot(flat[i:j],np.linalg.eigvalsh(A)[:,2]))
            C=Csum/N**3
            del S,flat,A,s
            Qm=0.;Qcheck=0.
            for j in range(3):
                dot=np.zeros_like(w2)
                for i in range(3):
                    dw=ir(1j*K[j]*W[i]);dot+=w[i]*dw;Qcheck+=float(np.mean(dw*dw));del dw
                dot*=dot
                np.divide(dot,w2,out=dot,where=w2>0)
                dot[w2==0]=0.
                Qm+=float(np.mean(dot));del dot
            r=enrich(dict(t=ref["t"],N=N,E=E,Z=Z,Q=Q,P=P,capacity=C,Qmag=Qm,Qdir=Q-Qm,tailQ=tail,
                Q_check_defect=abs(Qcheck-Q),P_archive_relative_defect=abs(P-ref["P"])/max(1,abs(ref["P"])),
                Z_archive_relative_defect=abs(Z-ref["Z"])/ref["Z"]),.08)
            assert abs(Qcheck-Q)/Q<1e-10
            if N==256:
                assert r["P_archive_relative_defect"]<1e-9 and r["Z_archive_relative_defect"]<1e-9
            snapshot.append(r);print("SNAPSHOT",json.dumps(r),flush=True)
            del U,W,w,w2,q
            import gc
            gc.collect()
        del U0;target.unlink()
write("reference-checkpoints.csv",snapshot)
checkpoints=[]
for N in (128,256):
    g=sorted([r for r in snapshot if r["N"]==N],key=lambda x:x["t"])
    sec=changes(g[0],g[-1]);sec["N"]=N
    sec["dG_dt_secant"]=(g[-1]["G"]-g[0]["G"])/(g[-1]["t"]-g[0]["t"])
    sec["dY_dt_secant"]=(g[-1]["Y"]-g[0]["Y"])/(g[-1]["t"]-g[0]["t"])
    checkpoints.append(sec)
print("CHECKPOINT_DYNAMICS",json.dumps(checkpoints),flush=True)

# Exact scalar obstruction, not an actual NS solution:
# alpha=k/(k+1), Z=(1-t)^(-alpha), t=1-n^(-k-1), nu=1,
# Q=F=Z', P=2Q, R=2, K^4=32, G=alpha/(2*n^(k-1)).
# Then G~Z^(-(k-1)/k) tends to zero but Y=GZ~n and H~n diverge,
# energy clock finite; Cauchy and refined interpolation premises satisfied.
domain=list(itertools.product(range(1,17),range(2,18)))
def v(n,k):
    p=F(k,k+1);Z=F(n**k);Q=p*n**(2*k+1);G=p/(2*n**(k-1));Y=G*Z;H=Q/Z**2
    E=4+F(2*(k+1),n);clock=F(k+1)*(1-F(1,n))
    return p,Z,Q,G,Y,H,E,clock
for n,k in domain:
    p,Z,Q,G,Y,H,E,clock=v(n,k)
    assert 32*G*Z**3==16*Q and H==2*Y and H==p*n
    assert Q>=2*Z**2/E and 0<G<1 and clock<k+1
    if n>1:
        assert G<v(n-1,k)[3] and Y>v(n-1,k)[4]
queries=[
 ("refined_bound_failure",lambda n,k:v(n,k)[5]>2*v(n,k)[4],"UNSAT"),
 ("decreasing_G_increasing_Y",lambda n,k:n>1 and v(n,k)[3]<v(n-1,k)[3] and v(n,k)[4]>v(n-1,k)[4],"SAT"),
 ("small_G_large_H",lambda n,k:v(n,k)[3]<F(1,100) and v(n,k)[5]>8,"SAT"),
 ("scalar_energy_cauchy_failure",lambda n,k:v(n,k)[2]<2*v(n,k)[1]**2/v(n,k)[6],"UNSAT"),
 ("inverse_Z_depletion_bound_failure",lambda n,k:v(n,k)[3]*v(n,k)[1]<=1 and v(n,k)[5]>2,"UNSAT"),
 ("ratio_factor_global_bound_failure",lambda n,k:(F(n+k,k)-1)/F(n+k,k)**4>F(27,256),"UNSAT"),
 ("ratio_factor_sharp_equality",lambda n,k:(F(n+k,k)-1)/F(n+k,k)**4==F(27,256),"SAT"),
 ("finite_energy_clock_large_Y",lambda n,k:v(n,k)[7]<k+1 and v(n,k)[4]>5,"SAT")]
native=[]
for name,pred,expected in queries:
    allowed=[i for i,x in enumerate(domain) if pred(*x)]
    assert ("SAT" if allowed else "UNSAT")==expected,(name,len(allowed))
    clauses=[" ".join(str(-(j+1) if i>>j&1 else j+1) for j in range(8))+" 0" for i in range(256) if i not in allowed]
    cnf=out/(name+".cnf");cert=out/(name+".cert")
    cnf.write_text(f"p cnf 8 {len(clauses)}\n"+"\n".join(clauses)+"\n")
    raw=subprocess.check_output([sys.executable,"runtime/core/run.py",str(cnf),str(cert),"--seconds","20","--audit-seconds","20"],text=True)
    (out/(name+".json")).write_text(raw);result=json.loads(raw)
    assert result["status"]==expected and cert.is_file()
    native.append(dict(name=name,status=expected,witness=domain[allowed[0]] if allowed else None,
      allowed=len(allowed),cnf_sha256=hashlib.sha256(cnf.read_bytes()).hexdigest(),
      cert_sha256=hashlib.sha256(cert.read_bytes()).hexdigest()))
    print("NATIVE",json.dumps(native[-1]),flush=True)
(out/"summary.json").write_text(json.dumps(dict(scope="periodic sampled diagnostics, finite controls, conditional R3 criterion, no global proof",
    time_series=results,snapshots=snapshot,checkpoint_dynamics=checkpoints,native=native),indent=2))
print("WEIGHT_DYNAMICS33_VERIFIED",len(native),flush=True)
