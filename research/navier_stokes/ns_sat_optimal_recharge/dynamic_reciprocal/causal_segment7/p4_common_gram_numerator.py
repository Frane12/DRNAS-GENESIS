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

# All true field enclosures from exact 32-segment P4, with checked old prefix.
gate=dec(json.loads(next(Path("gate").rglob("p4_tight_record_gate.json")).read_text()));gram=dec(json.loads(next(Path("gate").rglob("p4_gram_delta_K_audit.json")).read_text()))
ratio=dec(json.loads(next(Path("ratio").rglob("p4_orthogonal_ratio_sharpen.json")).read_text()))
bar=dec(json.loads(next(Path("barrier").rglob("p4_moment_barriers_32.json")).read_text()))
N=32;assert len(gate["slabs"])==len(gram["slabs"])==len(ratio["slabs"])==1884
u0=initial();verify(u0);anchors=[dict(index=0,t=F(0),state=u0,hash=hmap(u0),error=[F(0)]*4)]
cps=[]
for p in Path("parents").rglob("*.checkpoint.json"):
 z,u,dig=load(p);assert z["initial_hash"]==hmap(u0);cps.append((z,u,dig))
cps.sort(key=lambda t:t[0]["accepted_count"])
z,u,digest=cps[-1];assert digest==bar["payload_sha256"] and z["center_hash"]==bar["center_hash"] and z["accepted_count"]==32
raw=z["accepted_state"]["segments"];seg=dec(raw);state=dec(z["accepted_state"]);Bseg=bar["segments"]
assert len(seg)==len(Bseg)==N
def up(x):return F(-(-x.numerator*S//x.denominator),S)
def dn(x):return F(x.numerator*S//x.denominator,S)
def sqrtup(x):return sqbounds(x)[1]
def mul(a,b):
 z=[x*y for x in a for y in b];return dn(min(z)),up(max(z))
def div(a,b):assert b[0]>0;return mul(a,(1/b[1],1/b[0]))
def addiv(a,b):return dn(a[0]+b[0]),up(a[1]+b[1])
def subiv(a,b):return addiv(a,(-b[1],-b[0]))
def mulpt(a,b):return mul(a,(b,b))
def inter(a,b):
 c=(max(a[0],b[0]),min(a[1],b[1]));assert c[0]<=c[1],(a,b);return c
for w,v,dig in cps:
 n=w["accepted_count"];assert w["accepted_state"]["segments"]==raw[:n]
 assert w["center_hash"]==seg[n-1]["change"]["new_hash"] and F(w["t"])==seg[n-1]["end"]
 anchors.append(dict(index=n,t=F(w["t"]),state=v,hash=w["center_hash"],error=[F(w["E"]),F(w["X"]),Bseg[n-1]["postY"],Bseg[n-1]["postW"]]))
# Compute exact fixed anchor low Fourier cubic on divergence-free real v.
# All products use Python integers, pressure projection drops in pairing with v.
CUTOFF=25
def cubic(A):
 den,m=A;P=GA=Etransfer=0
 for k,v in m.items():
  lam=k2(k);ip=0
  for p,a in m.items():
   q=tuple(k[i]-p[i] for i in range(3));b=m.get(q)
   if b is None:continue
   re=sum(k[i]*a[2*i] for i in range(3));im=sum(k[i]*a[2*i+1] for i in range(3))
   # Imaginary part of conjugate(v) · [(a·k) b]
   for i in range(3):
    R=re*b[2*i]-im*b[2*i+1];I=re*b[2*i+1]+im*b[2*i]
    ip+=v[2*i]*I-v[2*i+1]*R
  Etransfer+=ip;P+=lam*ip;GA+=lam*lam*ip
 assert Etransfer==0
 return F(P,den**3),F(GA,den**3)
for a in anchors:
 den,m=a.pop("state");v=(den,{k:w for k,w in m.items() if k2(k)<=CUTOFF});verify(v)
 full=[l2square((den,m),j) for j in range(4)];mom=[l2square(v,j) for j in range(4)]
 tail=[sqrtup(x-y) for x,y in zip(full,mom)]
 P,GA=cubic(v)
 G=mom[0]*mom[2]-mom[1]**2;K=mom[0]*mom[3]-mom[1]*mom[2];W=mom[1]*mom[3]-mom[2]**2
 Nume=G*GA-K*P
 U,Z,A,B=mom
 # Exact NS derivatives at v only (not the unknown true solution).
 Up=-2*NU*Z;Zp=2*(P-NU*A);Ap=2*(GA-NU*B)
 assert G*Ap-K*Zp+W*Up==2*Nume
 Ginf=sum(sqrtup(F(k2(k)*sum(x*x for x in w),den*den)) for k,w in v[1].items())
 a.update(modes=len(v[1]),P=P,GA=GA,Gram=G,Kcoef=K,numerator=Nume,mom=mom,tail=tail,Ginf=Ginf)
 print("ANCHOR_CUBIC",a["index"],float(a["t"]),len(v[1]),float(P),float(GA),float(Nume),flush=True)
# Certified exact inter-center displacement envelopes, not interpolation.
polys=[];D=[]
for s,b in zip(seg,Bseg):
 h=s["end"]-s["start"];d=s["data"];poly=d["M0l1"];tail=d["tail_remainder_coeff"];p=d["degree"]
 pp=poly+[[x*2*b["Kv"] for x in poly[2]]];tt=tail+[tail[2]*2*b["Kv"]]
 jumps=[s["combinedJ0"],s["combinedJ1"],s["combinedJ1"]*b["Kjump"],s["combinedJ1"]*b["Kjump"]**2]
 polys.append((pp,tt,jumps));D.append([up(sum(v*h**j for j,v in enumerate(pp[k]) if j>=1)+jumps[k]) for k in range(4)])
prefix=[[F(0)]*4]
for d in D:prefix.append([x+y for x,y in zip(prefix[-1],d)])
rows=[];total={str(k):{"lo":F(0),"hi":F(0),"weighted_lo":F(0),"weighted_hi":F(0),"prior_weighted_cap":F(0)} for k in (F(1,2),F(1))}
for q,r,rt in zip(gate["slabs"],gram["slabs"],ratio["slabs"]):
 assert (q["start"],q["end"])==(r["start"],r["end"])==(rt["start"],rt["end"])
 i=q["segment"];s=seg[i];b=Bseg[i];dt=q["end"]-q["start"];a0=q["start"]-s["start"];a1=q["end"]-s["start"];h=s["end"]-s["start"];pp,tt,jumps=polys[i];p=s["data"]["degree"]
 # true-to-current approximate center radii from the exact complete path.
 er=[b["E"],b["X"],b["Y"],b["W"]];disL=[];disR=[]
 for j in range(4):
  rem=tt[j]*a1**(p+1)
  disL.append(up(sum(v*a1**k for k,v in enumerate(pp[j]) if k>=1)+rem))
  disR.append(up(sum(v*(h**k-a0**k) for k,v in enumerate(pp[j]) if k>=1)+rem+jumps[j]))
 GU=q["Ginf"];Zu=sqrtup(q["Zhi"]);Au=sqrtup(q["Ahi"]);Bu=sqrtup(q["Bhi"])
 anchor_data=[]
 for a in anchors:
  n=a["index"];dist=[]
  for j in range(4):
   if n<=i: d=prefix[i][j]-prefix[n][j]+disL[j]
   else:d=prefix[n][j]-prefix[i+1][j]+disR[j]
   dist.append(up(d+er[j]+a["tail"][j]))
  Zv=sqrtup(a["mom"][1]);Av=sqrtup(a["mom"][2]);Bv=sqrtup(a["mom"][3]);GV=a["Ginf"]
  Xe=min(dist[1],Zu+Zv);Ye=min(dist[2],Au+Av);We=min(dist[3],Bu+Bv)
  Ge=min(GU+GV,13*sqrtup(Ye*We))
  # P and GA exact cubic forms with pressure and transport cancelled.
  EP=up(Xe*(GU*Zu+GV*Zv)+Ge*Zv*Zu)
  EGA=up(3*(Ye*(GU*Au+GV*Av)+Ge*Av*Au))
  anchor_data.append(dict(anchor=n,t=a["t"],P=a["P"],GA=a["GA"],EP=EP,EGA=EGA,Xe=Xe,Ye=Ye,We=We,Ge=Ge))
 row=dict(segment=i,start=q["start"],end=q["end"],anchors=anchor_data,Gram_lower=r["Gram_lower"],gates={})
 for k in (F(1,2),F(1)):
  key=str(k);kr=rt["gates"][key];omega=kr["Omega"];prior=tuple(kr["J_over_A"])
  if omega=="inactive":row["gates"][key]=dict(Omega=omega,J_over_A=(0,0),Gram_numerator=(0,0),reason="inactive");continue
  Ulo,Uhi=2*q["Elo"],2*q["Ehi"];Zl,Zh=q["Zlo"],q["Zhi"];Al=max(r["A"][0],(Zl**2+kr["Gram_conditional"])/Uhi,k*q["Mlo"]**2/Uhi);Ah=r["A"][1]
  assert Al<=Ah
  Glo=kr["Gram_conditional"];Ghi=Uhi*Ah-Zl**2;assert Glo<=Ghi
  elllo=Al/Zh;ellhi=Ah/Zl*(1+kr["ratio_upper"])
  Gi=(Glo,Ghi);Ai=(Al,Ah);L=(elllo,ellhi)
  # Exact common numerator after viscosity cancels: Q=G*GA−G*ell*P.
  # Compute normalized and numerator enclosures from same cubic anchors,
  # no separate absolute values of viscosity/derivative terms.
  J=prior;Q=mul(mul(Gi,Ai),J);best=None
  for a in anchor_data:
   # common signed affine center expression, error includes common ell interval.
   base=subiv((a["GA"],a["GA"]),mulpt(L,a["P"]))
   error=up(a["EGA"]+ellhi*a["EP"])
   B=addiv(base,(-error,error))
   candidateJ=div(B,Ai);candidateQ=mul(Gi,B)
   old=J;J=inter(J,candidateJ);Q=inter(Q,candidateQ)
   if J!=old:best=a["anchor"]
  Q=inter(Q,mul(mul(Gi,Ai),J))
  row["gates"][key]=dict(Omega=omega,Gram=Gi,ell=L,Gram_numerator=Q,twice_numerator=mulpt(Q,2),J_over_A=J,prior_J_over_A=prior,last_improving_anchor=best,sign="positive" if J[0]>0 else "negative" if J[1]<0 else "undecided")
  # rigorous interval integral over actual active mask; unknown mask hull with zero.
  lo,hi=J
  if omega!="active":lo=min(lo,F(0));hi=max(hi,F(0))
  wt=div((lo,hi),(q["Mlo"]/gate["Z0"],q["Mhi"]/gate["Z0"]))
  T=total[key];T["lo"]+=dt*lo;T["hi"]+=dt*hi;T["weighted_lo"]+=dt*wt[0];T["weighted_hi"]+=dt*wt[1];T["prior_weighted_cap"]+=dt*prior[1]/(q["Mlo"]/gate["Z0"])
 rows.append(row)
out=dict(scope="Exact actual periodic 1884 slabs; low anchor Fourier cubic with rigorous center displacement and carried errors, not interpolated field; Gram numerator viscosity cancels algebraically; no R3 claim",anchors=anchors,totals=total,slabs=rows,improved={str(k):sum(r["gates"][str(k)].get("last_improving_anchor") is not None for r in rows) for k in (F(1,2),F(1))},signs={str(k):{sg:sum(r["gates"][str(k)].get("sign")==sg for r in rows) for sg in ("negative","positive","undecided")} for k in (F(1,2),F(1))})
Path("p4_common_gram_numerator.json").write_text(json.dumps(enc(out),indent=2));print("P4_COMMON_GRAM_NUMERATOR_SUMMARY",json.dumps(enc({k:v for k,v in out.items() if k!="slabs"})),flush=True)
