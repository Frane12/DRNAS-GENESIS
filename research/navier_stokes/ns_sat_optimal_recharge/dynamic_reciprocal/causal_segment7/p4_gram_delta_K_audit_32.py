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

# All true coefficient anchors are actual exact retained center maps and carried radius.
src=dec(json.loads(Path("p4_tight_record_gate.json").read_text()))
assert len(src["slabs"])==1884 and src["E0"]==F(99,32) and src["Z0"]==F(137,16)
E0=src["E0"];Z0=src["Z0"]; u0=initial();verify(u0)
anchors=[dict(t=F(0),state=u0,E=F(0),X=F(0),hash=hmap(u0))]
for p in Path("parents").rglob("*.checkpoint.json"):
 z,u,dig=load(p)
 assert z["initial_hash"]==hmap(u0)
 anchors.append(dict(t=F(z["t"]),state=u,E=F(z["E"]),X=F(z["X"]),hash=z["center_hash"]))
anchors.sort(key=lambda a:a["t"]);assert anchors[-1]["t"]==F(471,2500)
# Use all actual modes of three distinct low shells; conjugates counted
# as independent terms of the real Fourier energy sum.
ks=sorted({k for a in anchors for k in a["state"][1] if 1<=k2(k)<=3})
for a in anchors:
 den,m=a.pop("state");am={}
 for k in ks:
  l=k2(k);v=m.get(k,ZERO);norm=sqbounds(F(sum(x*x for x in v),den*den))[0]
  # Pointwise coefficient error bounded by min(global L2,H1/sqrt(lambda)).
  err=min(a["E"],a["X"]/sqbounds(F(l))[0])
  am[k]=max(F(0),norm-err)
 a["mode_lower"]=am
def rr(x):return F(-(-x.numerator*S//x.denominator),S)
def dd(x):return F(x.numerator*S//x.denominator,S)
def mode_lower(k,a,t0,t1):
 lam=k2(k);d=max(abs(t0-a["t"]),abs(t1-a["t"]));lo=a["mode_lower"][k]
 # Forward semigroup e^(-νλd)>=max(0,1−νλd).
 # If t is on either side of anchor, forward lower is also safe backward.
 # |Nhat(k)| <= |k| sqrt(U_parallel² U_perp²) <= |k|E0.
 # This uses full Leray; no spectral truncation of physical solution.
 return max(F(0),dd(lo*max(F(0),1-NU*lam*d)-E0*sqbounds(F(lam))[1]*d))
rows=[];Mlo=Mhi=Z0
I_J=[F(0),F(0)];I_JoverX=[F(0),F(0)];I_rawJ=[F(0),F(0)];I_J1=[F(0),F(0)];I_JoverX1=[F(0),F(0)]
for q in src["slabs"]:
 t0,t1=q["start"],q["end"];h=t1-t0
 mass={l:F(0) for l in (1,2,3)}
 for k in ks:
  lo=max(mode_lower(k,a,t0,t1) for a in anchors)
  mass[k2(k)]+=lo*lo
 # Pairwise Gram identity, unordered pairs of distinct radii.
 G=sum(mass[l]*mass[m]*(l-m)**2 for l,m in ((1,2),(1,3),(2,3)))
 El,Eh=q["Elo"],q["Ehi"];Zl,Zh=q["Zlo"],q["Zhi"]
 Al,Ah=max(q["Alo"],dd((Zl**2+G)/(2*Eh))),q["Ahi"];assert Al<=Ah
 Bl,Bh=q["Blo"],q["Bhi"];Ml,Mh=q["Mlo"],q["Mhi"];xl=Ml/Z0;xh=Mh/Z0
 # Delta lower from Gram/(2EZ), delta=Gram/(2EA).
 Dl=max(q["Delta"][0],dd(G/(2*Eh*Zh)));dl=max(q["delta"][0],dd(G/(2*Eh*Ah)),1-min(F(1),Zh**2/(2*El*Al)))
 dh=min(q["delta"][1],1-Zl**2/(2*Eh*Ah))
 vl=max(F(0),q["v"][0],Bl*Zl/Ah**2-1);vh=min(q["v"][1],Bh*Zh/Al**2-1)
 assert dl<=dh and vl<=vh
 QJlo=dd(2*E0**2*Al/(Mh*Eh*Z0));QJhi=rr(2*E0**2*Ah/(Ml*El*Z0))
 Klo=dd(max(2*El*Al,Zl*Zl+G)/Mh**2);Khi=rr(2*Eh*Ah/Ml**2)
 omegaJ="active" if QJlo>KAPPA else ("inactive" if QJhi<=KAPPA else "undecided")
 omegaK="active" if Klo>KAPPA else ("inactive" if Khi<=KAPPA else "undecided")
 # ΩK subset ΩJ follows from exact ratio, independent of interval rounding.
 if omegaK=="active":omegaJ="active"
 if omegaJ=="inactive":omegaK="inactive"
 difference="excluded" if omegaK=="active" or omegaJ=="inactive" else ("certified present" if omegaJ=="active" and omegaK=="inactive" else "undecided")
 omegaK1="active" if Klo>1 else ("inactive" if Khi<=1 else "undecided")
 if omegaJ=="inactive":omegaK1="inactive"
 difference1="excluded" if omegaK1=="active" or omegaJ=="inactive" else ("certified present" if omegaJ=="active" and omegaK1=="inactive" else "undecided")
 P=max(abs(x) for x in q["P"]);GA=max(abs(x) for x in q["GA"])
 # Orthogonal contraction identity J/A=GA/A−(1+v/delta)*P/Z.
 JA=rr(GA/Al+(1+vh/dl)*P/Zl) if dl>0 else None
 if JA is not None:
  cap=JA if omegaK!="inactive" else F(0)
  I_J=[I_J[0]-h*cap,I_J[1]+h*cap];I_JoverX=[I_JoverX[0]-h*cap/xl,I_JoverX[1]+h*cap/xl];I_rawJ=[I_rawJ[0]-h*cap*Ah,I_rawJ[1]+h*cap*Ah]
  cap1=JA if omegaK1!="inactive" else F(0)
  I_J1=[I_J1[0]-h*cap1,I_J1[1]+h*cap1];I_JoverX1=[I_JoverX1[0]-h*cap1/xl,I_JoverX1[1]+h*cap1/xl]
 rows.append(dict(segment=q["segment"],start=t0,end=t1,mass=mass,Gram_lower=G,Delta_lower=Dl,delta=[dl,dh],v=[vl,vh],A=[Al,Ah],M=[Ml,Mh],QJ=[QJlo,QJhi],K=[Klo,Khi],OmegaJ=omegaJ,OmegaK=omegaK,difference=difference,OmegaK1=omegaK1,difference1=difference1,J_over_A=None if JA is None else [-JA,JA]))
byseg=[]
for i in range(32):
 a=[q for q in rows if q["segment"]==i]
 byseg.append(dict(segment=i,start=a[0]["start"],end=a[-1]["end"],min_Gram=min(q["Gram_lower"] for q in a),min_Delta=min(q["Delta_lower"] for q in a),min_delta=min(q["delta"][0] for q in a),J_bounded=sum(q["J_over_A"] is not None for q in a),K_active=sum(q["OmegaK"]=="active" for q in a),K_inactive=sum(q["OmegaK"]=="inactive" for q in a),difference_excluded=sum(q["difference"]=="excluded" for q in a),difference_present=sum(q["difference"]=="certified present" for q in a),K1_active=sum(q["OmegaK1"]=="active" for q in a),K1_inactive=sum(q["OmegaK1"]=="inactive" for q in a),difference1_excluded=sum(q["difference1"]=="excluded" for q in a),difference1_present=sum(q["difference1"]=="certified present" for q in a),max_J_over_A=max((q["J_over_A"][1] for q in a if q["J_over_A"] is not None),default=None)))
out=dict(scope="Exact actual periodic 1884 slabs; signed interval bounds only; no R3 claim; source integrals on OmegaK restricted and missing Delta slabs NOT zero",segments=byseg,slabs=rows,
 anchors=[dict(t=a["t"],hash=a["hash"],E=a["E"],X=a["X"]) for a in anchors],mode_count=len(ks),Gram_positive=sum(q["Gram_lower"]>0 for q in rows),J_bounded=sum(q["J_over_A"] is not None for q in rows),K_active=sum(q["OmegaK"]=="active" for q in rows),K_inactive=sum(q["OmegaK"]=="inactive" for q in rows),J_active=sum(q["OmegaJ"]=="active" for q in rows),difference_excluded=sum(q["difference"]=="excluded" for q in rows),difference_present=sum(q["difference"]=="certified present" for q in rows),K1_active=sum(q["OmegaK1"]=="active" for q in rows),K1_inactive=sum(q["OmegaK1"]=="inactive" for q in rows),difference1_excluded=sum(q["difference1"]=="excluded" for q in rows),difference1_present=sum(q["difference1"]=="certified present" for q in rows),I_J_over_A=I_J,I_J_over_AX=I_JoverX,I_rawJ=I_rawJ,I_J1_over_A=I_J1,I_J1_over_AX=I_JoverX1,M=src["M"])
Path("p4_gram_delta_K_audit.json").write_text(json.dumps(enc(out),indent=2));print("P4_GRAM_DELTA_K_SUMMARY",json.dumps(enc({k:v for k,v in out.items() if k!="slabs"})),flush=True)
