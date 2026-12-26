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
z,u,digest,_=cps[-1];assert z["accepted_count"]==32 and F(z["t"])==F(471,2500) and z["center_hash"]=="15bf9d48c1a6201eaee958751d382bc760dc6ffc451522399078cc0111faba7a"
assert digest=="024e44d8d73dca0c83f57611865bd0cae12431d9d222849f7d70e1ae2ba6935b"
raw=z["accepted_state"]["segments"];seg=dec(raw);state=dec(z["accepted_state"]);N=len(seg);assert N==32
u0=initial();verify(u0);assert z["initial_hash"]==hmap(u0) and (0,0,0) not in u0[1]
E0=l2square(u0,0)/2;Z0=l2square(u0,1)
known={0:exact_bounds(u0)};anchors=[];prevh=hmap(u0);t=F(0);err0=err1=F(0)
for i,s in enumerate(seg):
    assert s["segment"]==i and s["start"]==t and s["initialE"]==err0 and s["initialX"]==err1
    assert s["status"]=="accepted_recenter" and s["center_input_hash"]==prevh
    assert s["end"]-t==s["steps"]*state["step"]
    t=s["end"];err0=s["postjumpE"];err1=s["postjumpX"];prevh=s["change"]["new_hash"]
for w,v,dig,p in cps:
    n=w["accepted_count"];assert w["initial_hash"]==z["initial_hash"] and w["accepted_state"]["segments"]==raw[:n]
    assert w["center_hash"]==seg[n-1]["change"]["new_hash"] and F(w["t"])==seg[n-1]["end"]
    assert F(w["E"])==seg[n-1]["postjumpE"] and F(w["X"])==seg[n-1]["postjumpX"]
    known[n]=exact_bounds(v)
    # Exact center high moments are NOT enclosures of actual continuum moments.
    anchors.append(dict(index=n,t=F(w["t"]),path=p,center_hash=w["center_hash"],digest=dig,center_E=l2square(v,0)/2,center_Z=l2square(v,1),center_A_proxy=l2square(v,2),center_B_proxy=l2square(v,3),error_L2=F(w["E"]),error_grad=F(w["X"])))

# Correlated error barriers from exact same 29-segment checkpoint.
bp=next(Path("barrier").rglob("p4_moment_barriers_32.json"));bar=dec(json.loads(bp.read_text()))
assert bar["payload_sha256"]==digest and bar["center_hash"]==z["center_hash"]
Bseg=bar["segments"];assert len(Bseg)==N
def up(x):return F(-(-x.numerator*S//x.denominator),S)
def down(x):return F(x.numerator*S//x.denominator,S)
def R(a,b):return max(F(0),down(a)),up(b)
def sqrtup(x):return sqbounds(x)[1]
# Restore all exact center moment norms where the exact map survived.
Kknown={0:[sqbounds(l2square(u0,j)) for j in range(4)]}
for w,v,dig,p in cps:Kknown[w["accepted_count"]]=[sqbounds(l2square(v,j)) for j in range(4)]
# H2/H3 center increments use actual support and H1 recenter displacement;
# no assertion that higher moments are conserved or reset.
bounds=[[None]*4 for _ in range(N+1)]
for n,b in Kknown.items():bounds[n]=list(b)
delta=[];polys=[]
for s,b in zip(seg,Bseg):
 h=s["end"]-s["start"];d=s["data"];poly=d["M0l1"];tail=d["tail_remainder_coeff"];p=d["degree"]
 assert s["segment"]==b["segment"] and s["start"]==b["start"] and s["end"]==b["end"]
 pp=poly+[ [x*2*b["Kv"] for x in poly[2]] ];tt=tail+[tail[2]*2*b["Kv"]]
 jumps=[s["combinedJ0"],s["combinedJ1"],s["combinedJ1"]*b["Kjump"],s["combinedJ1"]*b["Kjump"]**2]
 polys.append((pp,tt,jumps))
 delta.append([up(sum(v*h**j for j,v in enumerate(pp[k]) if j>=1)+jumps[k]) for k in range(4)])
for i in range(N):
 for k in range(4):bounds[i+1][k]=intersect(bounds[i+1][k],expand(bounds[i][k],delta[i][k]))
for i in range(N-1,-1,-1):
 for k in range(4):bounds[i][k]=intersect(bounds[i][k],expand(bounds[i+1][k],delta[i][k]))
# Support-correlated true squared moment interval:
# cross term only on supported center; use error H1/H2 radius and frequency cap.
def correlated(center,r,cap):
 lo,hi=center
 cross=min(r,cap)
 return R(max(0,lo-cross)**2,hi*hi+2*hi*cross+r*r)
slabs=[];anchors_idx={0:(E0,E0,Z0,Z0)};idx=0
for i,(s,b) in enumerate(zip(seg,Bseg)):
 h=s["end"]-s["start"];d=s["data"];pp,tt,jumps=polys[i];p=d["degree"];K=2*b["Kv"]
 X=b["X"];Y=b["Y"];W=b["W"];e0=b["E"]
 ru=[e0,X,Y,W]
 for j in range(s["steps"]):
  a=j*state["step"];bb=(j+1)*state["step"];cn=[]
  for k in range(4):
   rem=tt[k]*bb**(p+1)
   dl=sum(v*bb**ell for ell,v in enumerate(pp[k]) if ell>=1)+rem
   dr=sum(v*(h**ell-a**ell) for ell,v in enumerate(pp[k]) if ell>=1)+rem+jumps[k]
   cn.append(intersect(expand(bounds[i][k],up(dl)),expand(bounds[i+1][k],up(dr))))
  U=correlated(cn[0],e0,e0); Z=correlated(cn[1],X,X)
  A=correlated(cn[2],Y,K*X); B=correlated(cn[3],W,min(K*Y,K*K*X))
  Uinf=up(sum(v*bb**ell for ell,v in enumerate(pp[0]))+tt[0]*bb**(p+1)+13*sqrtup(X*Y))
  Ginf=up(sum(v*bb**ell for ell,v in enumerate(pp[1]))+tt[1]*bb**(p+1)+13*sqrtup(Y*W))
  slabs.append(dict(segment=i,start=s["start"]+a,end=s["start"]+bb,Elo=U[0]/2,Ehi=min(E0,U[1]/2),Zlo=Z[0],Zhi=Z[1],Alo=A[0],Ahi=A[1],Blo=B[0],Bhi=B[1],Uinf=Uinf,Ginf=Ginf))
  idx+=1
 if i+1 in Kknown:
  e=seg[i]["postjumpE"];x=seg[i]["postjumpX"];b0,b1=Kknown[i+1][:2]
  anchors_idx[idx]=(max(0,b0[0]-e)**2/2,min(E0,(b0[1]+e)**2/2),max(0,b1[0]-x)**2,(b1[1]+x)**2)
assert len(slabs)==1884
old=dec(json.loads(next(Path('oldgate').rglob('p4_tight_record_gate.json')).read_text()));assert len(old['slabs'])==1830
for x,y in zip(slabs,old['slabs']):
 assert (x['segment'],x['start'],x['end'])==(y['segment'],y['start'],y['end'])
 for name in ('E','Z','A','B'):
  x[name+'lo'],x[name+'hi']=intersect((x[name+'lo'],x[name+'hi']),(y[name+'lo'],y[name+'hi']))
# True Z'=2<P N,L u>-2nu A. P both convective and strain forms.
# Actual nonlinear enstrophy |P|<=min(||u||inf sqrt(AZ),||grad u||inf Z).
# Exact rational outward slope, with signed viscosity; same physical trajectory.
def slope(q):
 P=up(min(q["Uinf"]*sqrtup(q["Ahi"]*q["Zhi"]),q["Ginf"]*q["Zhi"]))
 return down(-2*P-2*NU*q["Ahi"]),up(2*P-2*NU*q["Alo"])
for loop in range(4):
 # Endpoints lie in both adjacent slab envelopes; anchors further intersect.
 en=[]
 for j in range(len(slabs)+1):
  cand=[]
  if j:cand.append((slabs[j-1]["Zlo"],slabs[j-1]["Zhi"]))
  if j<len(slabs):cand.append((slabs[j]["Zlo"],slabs[j]["Zhi"]))
  if j in anchors_idx:cand.append(anchors_idx[j][2:])
  en.append((max(x[0] for x in cand),min(x[1] for x in cand)))
 for j,q in enumerate(slabs):
  l,h=slope(q);dt=q["end"]-q["start"]
  en[j+1]=intersect(en[j+1],R(en[j][0]+l*dt,en[j][1]+h*dt))
 for j in range(len(slabs)-1,-1,-1):
  q=slabs[j];l,h=slope(q);dt=q["end"]-q["start"]
  en[j]=intersect(en[j],R(en[j+1][0]-h*dt,en[j+1][1]-l*dt))
 for j,q in enumerate(slabs):
  l,h=slope(q);dt=q["end"]-q["start"]
  inter=intersect((q["Zlo"],q["Zhi"]),R(max(en[j][0]+min(0,l)*dt,en[j+1][0]-max(0,h)*dt),min(en[j][1]+max(0,h)*dt,en[j+1][1]-min(0,l)*dt)))
  q["Zlo"],q["Zhi"]=inter
 # Energy-clock average and slope gives another rigorous uniform bound between known anchor times.
 for a,b in zip(sorted(anchors_idx),sorted(anchors_idx)[1:]):
  h=slabs[b-1]["end"]-slabs[a]["start"]
  avgup=up((anchors_idx[a][1]-anchors_idx[b][0])/(NU*h))
  avglo=max(0,down((anchors_idx[a][0]-anchors_idx[b][1])/(NU*h)))
  L=max(max(abs(x) for x in slope(q)) for q in slabs[a:b])
  # Integral over each side of t, <= L h /2 for all t in interval.
  for q in slabs[a:b]:
   q["Zlo"],q["Zhi"]=intersect((q["Zlo"],q["Zhi"]),R(avglo-L*h/2,avgup+L*h/2))

 # Stronger energy-clock bound: for any candidate height H in slab j,
 # derivative cost bounds from j to every other slab force a lower tent.
 # Integrate max(existing lower, H-cost) over the entire exact anchor interval.
 # All integer scaling costs round up, lower values down; no floats in check.
 S1=10**10
 for aa,bb in zip(sorted(anchors_idx),sorted(anchors_idx)[1:]):
  h0=slabs[aa]["end"]-slabs[aa]["start"]
  assert all(q["end"]-q["start"]==h0 for q in slabs[aa:bb])
  I=(anchors_idx[aa][1]-anchors_idx[bb][0])/(NU*h0)*S1
  budget=I.numerator//I.denominator
  plus=[0];minus=[0];baseline=[]
  for q in slabs[aa:bb]:
   l,h=slope(q);kp=max(0,h)*h0*S1;km=max(0,-l)*h0*S1
   plus.append(plus[-1]-(-kp.numerator//kp.denominator))
   minus.append(minus[-1]-(-km.numerator//km.denominator))
   L=q["Zlo"]*S1;baseline.append(L.numerator//L.denominator)
  assert sum(baseline)<=budget
  for j,q in enumerate(slabs[aa:bb]):
   # For any t in j and any s in k, full end slabs conservatively included.
   costs=[plus[j+1]-plus[k] if k<j else minus[k+1]-minus[j] for k in range(bb-aa)]
   U=q["Zhi"]*S1;Hhi=-(-U.numerator//U.denominator)
   Hlo=0
   def admissible(H):return sum(max(v,H-c) for v,c in zip(baseline,costs))<=budget
   if not admissible(Hhi):
    while Hhi-Hlo>1:
     mid=(Hhi+Hlo)//2
     if admissible(mid):Hlo=mid
     else:Hhi=mid
    q["Zhi"]=min(q["Zhi"],F(Hlo+1,S1))
   assert q["Zlo"]<=q["Zhi"]

 # Cauchy and spectral moments improve local bounds without any added dissipation.
 Ec=E0; floor=E0
 for q in slabs:
  h=q["end"]-q["start"];q["Ehi"]=min(q["Ehi"],Ec);Ec=min(Ec,q["Ehi"])-NU*h*q["Zlo"]
  floor=max(0,floor-NU*h*q["Zhi"]);q["Elo"]=max(q["Elo"],floor)
  q["Zlo"]=max(q["Zlo"],2*q["Elo"])
  q["Alo"]=max(q["Alo"],down(q["Zlo"]**2/(2*q["Ehi"])),q["Zlo"])
  q["Blo"]=max(q["Blo"],down(q["Alo"]**2/q["Zhi"]),q["Alo"])
  assert q["Elo"]<=q["Ehi"] and q["Zlo"]<=q["Zhi"] and q["Alo"]<=q["Ahi"] and q["Blo"]<=q["Bhi"]
Mlo=Mhi=Z0
for j,q in enumerate(slabs):
 # Z at left/right anchors and derivative enclosure for entire slab.
 Mlo=max(Mlo,q["Zlo"]);Mhi=max(Mhi,q["Zhi"])
 if j<1830:
  Mlo=max(Mlo,old["slabs"][j]["Mlo"]);Mhi=min(Mhi,old["slabs"][j]["Mhi"])
 q.update(Mlo=Mlo,Mhi=Mhi)
 lo=down(2*E0**2*q["Alo"]/(Mhi*q["Ehi"]*Z0))
 hi=up(2*E0**2*q["Ahi"]/(Mlo*q["Elo"]*Z0))
 mlo=down(q["Alo"]/q["Zhi"]);mhi=up(q["Ahi"]/q["Zlo"]);clo=down(q["Zlo"]/(2*q["Ehi"]));chi=up(q["Zhi"]/(2*q["Elo"]))
 dlo=max(0,down(mlo-chi));dhi=max(0,up(mhi-clo))
 vlo=max(0,down(q["Blo"]/q["Ahi"]-mhi));vhi=max(0,up(q["Bhi"]/q["Alo"]-mlo))
 P=up(min(q["Uinf"]*sqrtup(q["Ahi"]*q["Zhi"]),q["Ginf"]*q["Zhi"]))
 gradN=up(q["Ginf"]*sqrtup(q["Zhi"])+q["Uinf"]*sqrtup(q["Ahi"]))
 GA=up(gradN*sqrtup(q["Bhi"]))
 J=None if dlo<=0 else up(GA+mhi*(1+vhi/dlo)*P)
 Hlo=down(NU**4*q["Alo"]/(Mhi**2*q["Zhi"]));Hhi=up(NU**4*q["Ahi"]/(Mlo**2*q["Zlo"]))
 zlo=down(q["Zlo"]/Mhi);zhi=min(1,up(q["Zhi"]/Mlo));Xlo=Mlo/Z0;Xhi=Mhi/Z0
 vv_lo=down(vlo/mhi);vv_hi=up(vhi/mlo);dd_lo=down(dlo/mhi);dd_hi=min(1,up(dhi/mlo));gamma_lo=max(0,1-dd_hi)
 sqlo=lambda x:sqbounds(x)[0]
 quarter=lambda x:sqrtup(sqrtup(x))
 Fhi=up(sqrtup(vv_hi)*(1+quarter(1+vv_hi))+sqrtup(dd_hi))
 h34=up(sqrtup(Hhi)*quarter(Hhi))
 gates=dict(near_energy=(zlo>=F(1,4) and Hhi<=1/Xhi and vv_hi<=sqlo(1/Xhi) and dd_hi<=sqlo(1/Xhi)),
            direct=(h34*Fhi<=sqlo(zlo)*(1+Hlo)/Xhi),
            low_z=(zhi<=1/Xhi and Hhi<=zlo/Xhi and vv_hi<=1),
            high_H=(Hlo>=Xhi**4/zlo**2 and vv_hi<=1),
            slack_only=(gamma_lo>=F(1,4) and vv_hi<=gamma_lo*dd_lo and Xhi*sqrtup(Hhi)<=1+Hlo))
 # Direct gate sufficient inequality excludes K6 explicitly per fixed threshold;
 # price gate needs certified exact K6 and therefore is not inferred.
 chosen=next((k for k in ("near_energy","direct","low_z","high_H") if gates[k]),None) if lo>KAPPA else None
 q.update(H_inv=[Hlo,Hhi],relative_z=[zlo,zhi],v=[vv_lo,vv_hi],gamma_lower=gamma_lo,gates=gates,owner=chosen or "undecided",price_gate="unknown until exact K6 supplied")
 q.update(QJ=[lo,hi],Omega="certified" if lo>KAPPA else ("excluded" if hi<=KAPPA else "undecided"),m=[mlo,mhi],c=[clo,chi],Delta=[dlo,dhi],V=[vlo,vhi],delta=[down(dlo/mhi),min(1,up(dhi/mlo))],P=[-P,P],GA=[-GA,GA],J=None if J is None else [-J,J],source_sign="undecided")
byseg=[]
for i in range(N):
 a=[q for q in slabs if q["segment"]==i]
 byseg.append(dict(segment=i,start=a[0]["start"],end=a[-1]["end"],M=[a[-1]["Mlo"],a[-1]["Mhi"]],Z=[min(q["Zlo"] for q in a),max(q["Zhi"] for q in a)],A=[min(q["Alo"] for q in a),max(q["Ahi"] for q in a)],B=[min(q["Blo"] for q in a),max(q["Bhi"] for q in a)],Omega_certified=sum(q["Omega"]=="certified" for q in a),Omega_excluded=sum(q["Omega"]=="excluded" for q in a),J_bounded=sum(q["J"] is not None for q in a),owners={k:sum(q["owner"]==k for q in a) for k in ("near_energy","direct","low_z","high_H","undecided")},slack_only=sum(q["gates"]["slack_only"] and q["Omega"]=="certified" for q in a)))
out=dict(scope="Exact rational normalized periodic P4 path, no R3 continuation claim; direct pressure/source signs undecided without per-slab center maps",E0=E0,Z0=Z0,segments=byseg,slabs=slabs,M=[Mlo,Mhi],anchors=anchors_idx,Omega_certified=sum(q["Omega"]=="certified" for q in slabs),Omega_excluded=sum(q["Omega"]=="excluded" for q in slabs),J_bounded=sum(q["J"] is not None for q in slabs),owners={k:sum(q["owner"]==k for q in slabs) for k in ("near_energy","direct","low_z","high_H","undecided")},slack_only=sum(q["gates"]["slack_only"] and q["Omega"]=="certified" for q in slabs))
Path("p4_tight_record_gate.json").write_text(json.dumps(enc(out),indent=2));print("P4_TIGHT_RECORD_SUMMARY",json.dumps(enc({k:v for k,v in out.items() if k!="slabs"})),flush=True)
