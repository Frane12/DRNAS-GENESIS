"""Read-only certified P4 H1 tube gate lower without inventing higher-moment errors."""
import json,math,hashlib,sys
from fractions import Fraction as F
from pathlib import Path
from itertools import product
Q=F
ZERO=(0,)*6
def k2(k): return sum(x*x for x in k)
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def addmode(m,k,v):
    if k in m: v=add(m[k],v)
    if any(v):m[k]=v
    else:m.pop(k,None)
def reduce_map(d,m):
    g=d
    for v in m.values():
        for x in v:g=math.gcd(g,x)
        if g==1:break
    if g>1:d//=g;m={k:tuple(x//g for x in v) for k,v in m.items()}
    return d,m

def initial():
    o={}
    for ax in [1,2]:
        for m,s in product([-1,0,1],[-1,1]):
            k=[m,0,0];k[ax]=s
            v=[16,0,0,0,0,0] if not m else [-4,4*m,0,0,0,0]
            v[2*ax]=-m*s*v[0];v[2*ax+1]=-m*s*v[1];addmode(o,tuple(k),tuple(v))
    for m,i,j in product([-1,1],repeat=3):
        addmode(o,(m,i,j),(0,2*m,0,-i,0,-j))
    return reduce_map(16,o)

def verify(A):
    d,m=A
    assert d>0
    for k,v in m.items():
        assert sum(k[i]*v[2*i] for i in range(3))==0
        assert sum(k[i]*v[2*i+1] for i in range(3))==0
        w=m[tuple(-x for x in k)]
        assert all(v[j]==((-1 if j%2 else 1)*w[j]) for j in range(6))

def l2square(A,j):
    d,m=A
    return Q(sum((k2(k)**j)*sum(x*x for x in v) for k,v in m.items()),d*d)

sys.set_int_max_str_digits(0)
S=10**14
NU=F(1,1000);KAPPA=F(1,2)
def dec(x):
    if isinstance(x,dict):
        if set(x)=={"exact","preview"}:return F(x["exact"])
        return {k:dec(v) for k,v in x.items()}
    if isinstance(x,list):return [dec(v) for v in x]
    return x
def canonical(x):return hashlib.sha256(json.dumps(x,sort_keys=True,separators=(",",":")).encode()).hexdigest()
def hmap(A):
    d,m=A;sha=hashlib.sha256();sha.update((str(d)+"\n").encode())
    for k,v in sorted(m.items()):sha.update((str(k)+":"+",".join(str(x) for x in v)+"\n").encode())
    return sha.hexdigest()
def sqbounds(x):
    a=math.isqrt(x.numerator*S*S//x.denominator)
    lo=F(a,S);hi=lo if lo*lo==x else F(a+1,S)
    assert lo*lo<=x<=hi*hi
    return lo,hi
def load(p):
    z=json.loads(p.read_text());digest=z.pop("payload_sha256");assert canonical(z)==digest
    u=(int(z["denominator"]),{tuple(k):tuple(int(v) for v in w) for k,w in z["coefficients"]})
    verify(u);assert hmap(u)==z["center_hash"] and (0,0,0) not in u[1]
    return z,u,digest
def exact_bounds(u):return [sqbounds(l2square(u,j)) for j in (0,1)]
def intersect(a,b):
    if a is None:return b
    c=(max(a[0],b[0]),min(a[1],b[1]));assert c[0]<=c[1],(a,b);return c
def expand(a,d):return max(F(0),a[0]-d),a[1]+d
def enc(x):
    if isinstance(x,F):return {"exact":str(x),"preview":float(x)}
    if isinstance(x,dict):return {k:enc(v) for k,v in x.items()}
    if isinstance(x,(tuple,list)):return [enc(v) for v in x]
    return x
paths=sorted(Path("parents").rglob("*.checkpoint.json"))
cps=[]
for p in paths:
    z,u,digest=load(p);cps.append((z,u,digest,str(p)))
cps.sort(key=lambda t:t[0]["accepted_count"])
z,u,digest,_=cps[-1];assert z["accepted_count"]==29 and F(z["t"])==F(183,1000) and z["center_hash"]=="766c488027e3cb5efbc82e1180b837bc5664d60582771885e09585f4fb50d8bb"
assert digest=="5e8d6887a6cacec92108d3fb46e384b4cbf1bcb7c040f2322d00ffd37c51aab7"
raw=z["accepted_state"]["segments"];seg=dec(raw);state=dec(z["accepted_state"]);N=len(seg);assert N==29
u0=initial();verify(u0);assert z["initial_hash"]==hmap(u0) and (0,0,0) not in u0[1]
E0=l2square(u0,0)/2;Z0=l2square(u0,1)
known={0:exact_bounds(u0)};anchors=[];prevh=hmap(u0);t=F(0);err0=err1=F(0)
for i,s in enumerate(seg):
    assert s["segment"]==i and s["start"]==t and s["initialE"]==err0 and s["initialX"]==err1
    assert s["status"]=="accepted_recenter" and s["center_input_hash"]==prevh
    assert s["end"]-t==s["steps"]*state["step"]
    t=s["end"];err0=s["postjumpE"];err1=s["postjumpX"];prevh=s["change"]["new_hash"]
for w,v,dig,p in cps:
    n=w["accepted_count"];assert w["params"]==z["params"] and w["initial_hash"]==z["initial_hash"] and w["accepted_state"]["segments"]==raw[:n]
    assert w["center_hash"]==seg[n-1]["change"]["new_hash"] and F(w["t"])==seg[n-1]["end"]
    assert F(w["E"])==seg[n-1]["postjumpE"] and F(w["X"])==seg[n-1]["postjumpX"]
    known[n]=exact_bounds(v)
    # Exact center high moments are NOT enclosures of actual continuum moments.
    anchors.append(dict(index=n,t=F(w["t"]),path=p,center_hash=w["center_hash"],digest=dig,center_E=l2square(v,0)/2,center_Z=l2square(v,1),center_A_proxy=l2square(v,2),center_B_proxy=l2square(v,3),error_L2=F(w["E"]),error_grad=F(w["X"])))
# Center-to-center distance upper: polynomial increment plus actual recenter bound.
# combinedJ includes Taylor-vs-exact heat remainder and rounding, safe overestimate.
delta=[]
for s in seg:
    h=s["end"]-s["start"];d=s["data"];poly=d["M0l1"]
    delta.append([sum(v*h**j for j,v in enumerate(poly[k]) if j>=1)+s["combinedJ"+str(k)] for k in (0,1)])
# Bidirectional propagation/intersection of rigorous center norm bounds.
bounds=[[None,None] for _ in range(N+1)]
for n,b in known.items():bounds[n]=list(b)
for i in range(N):
    for k in (0,1):bounds[i+1][k]=intersect(bounds[i+1][k],expand(bounds[i][k],delta[i][k]))
for i in range(N-1,-1,-1):
    for k in (0,1):bounds[i][k]=intersect(bounds[i][k],expand(bounds[i+1][k],delta[i][k]))
# Whole exact H1 tube slab enclosures; current segment radius monotone majorants.
slabs=[];byseg=[];Mlo=Mhi=Z0;energy_floor=E0;energy_cap=E0
for i,s in enumerate(seg):
    h=s["end"]-s["start"];d=s["data"];poly=d["M0l1"];tail=d["tail_remainder_coeff"];p=d["degree"]
    radii=[max(s["initialE"],s["prejumpE"],s["postjumpE"]),max(s["initialX"],s["prejumpX"],s["postjumpX"])]
    local=[]
    for j in range(s["steps"]):
        a=j*state["step"];b=(j+1)*state["step"];tube=[]
        for k in (0,1):
            # true approximate center v(s)=Taylor_p(s)+exact heat remainder,
            # distance to left and right restored centers bounded uniformly on [a,b].
            rem=tail[k]*b**(p+1)
            dl=sum(v*b**ell for ell,v in enumerate(poly[k]) if ell>=1)+rem
            dr=sum(v*(h**ell-a**ell) for ell,v in enumerate(poly[k]) if ell>=1)+rem+s["change"]["J"+str(k)]
            center=intersect(expand(bounds[i][k],dl),expand(bounds[i+1][k],dr))
            tube.append(expand(center,radii[k]))
        Elo=tube[0][0]**2/2;Ehi=min(energy_cap,E0,tube[0][1]**2/2);energy_cap=Ehi
        Zlo=tube[1][0]**2;Zhi=tube[1][1]**2
        # Exact periodic unforced energy equality and zero-mean Poincare give
        # lower E and Z over whole certified slab. No use of unknown A/B upper.
        energy_floor=max(F(0),energy_floor-NU*Zhi*(b-a))
        Elo=max(Elo,energy_floor);Zlo=max(Zlo,2*Elo)
        assert Elo<=Ehi and Zlo<=Zhi
        Mlo=max(Mlo,Zlo);Mhi=max(Mhi,Zhi)
        QJlo=(E0/Ehi)**2*Zlo**2/(Mhi*Z0) if Ehi>0 else F(0)
        q=dict(segment=i,start=s["start"]+a,end=s["start"]+b,Elo=Elo,Ehi=Ehi,Zlo=Zlo,Zhi=Zhi,Mlo=Mlo,Mhi=Mhi,c_lo=Zlo/(2*Ehi),c_hi=Zhi/(2*Elo) if Elo>0 else None,QJ_lower=QJlo,OmegaJ_lower_certified=QJlo>KAPPA,A_actual_lower=Zlo**2/(2*Ehi),source_sector="unknown: H1 cannot upper bound A,B,V,Delta or signed source")
        slabs.append(q);local.append(q)
    byseg.append(dict(segment=i,start=s["start"],end=s["end"],slabs=len(local),certified_Omega_slabs=sum(x["OmegaJ_lower_certified"] for x in local),QJ_lower_min=min(x["QJ_lower"] for x in local),E=[min(x["Elo"] for x in local),max(x["Ehi"] for x in local)],Z=[min(x["Zlo"] for x in local),max(x["Zhi"] for x in local)],M=[min(x["Mlo"] for x in local),max(x["Mhi"] for x in local)],radii=radii))
out=dict(scope="periodic exact P4 H1 tube, continuous in certified slabs; not R3 and not H2/H3 error",E0=E0,Z0=Z0,nu=NU,segment_count=N,slab_count=len(slabs),certified_Omega_slabs=sum(x["OmegaJ_lower_certified"] for x in slabs),certified_Omega_segments=sum(x["certified_Omega_slabs"]==x["slabs"] for x in byseg),kappa=KAPPA,known_centers=anchors,center_norm_intervals=bounds,segments=byseg,slabs=slabs,source_sector="all undecidable without higher-moment/source enclosures")
Path("p4_certified_H1_gate_audit.json").write_text(json.dumps(enc(out),indent=2))
print("P4_CERTIFIED_GATE_SUMMARY",json.dumps(enc({k:v for k,v in out.items() if k not in ("center_norm_intervals","slabs","known_centers")})),flush=True)
