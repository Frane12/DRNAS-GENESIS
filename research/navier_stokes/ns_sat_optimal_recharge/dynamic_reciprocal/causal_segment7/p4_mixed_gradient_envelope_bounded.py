"""Read-only certified P4 H1 tube gate lower without inventing higher-moment errors."""
import json,math,hashlib,sys
from fractions import Fraction as F
from pathlib import Path
from itertools import product
import time
t0=time.monotonic()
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

# Actual final ranked source and true original 32-segment P4 chain.
gate=dec(json.loads(next(Path("gate").rglob("p4_tight_record_gate.json")).read_text()));gr=dec(json.loads(next(Path("gate").rglob("p4_gram_delta_K_audit.json")).read_text()));rank=dec(json.loads(next(Path("rank").rglob("p4_signed_chunk_reducer.json")).read_text()));bar=dec(json.loads(next(Path("barrier").rglob("p4_moment_barriers_32.json")).read_text()))
N=32;assert len(gate["slabs"])==len(gr["slabs"])==len(rank["slabs"])==1884
u0=initial();verify(u0);anchors=[dict(index=0,t=F(0),state=u0,hash=hmap(u0))]
cps=[]
for p in Path("parents").rglob("*.checkpoint.json"):
 z,u,dig=load(p);assert z["initial_hash"]==hmap(u0);cps.append((z,u,dig))
cps.sort(key=lambda t:t[0]["accepted_count"])
z,u,digest=cps[-1];assert digest==bar["payload_sha256"] and z["center_hash"]==bar["center_hash"] and z["accepted_count"]==32
raw=z["accepted_state"]["segments"];seg=dec(raw);Bseg=bar["segments"]
for w,v,dig in cps:
 n=w["accepted_count"];assert w["accepted_state"]["segments"]==raw[:n]
 assert w["center_hash"]==seg[n-1]["change"]["new_hash"] and F(w["t"])==seg[n-1]["end"]
 anchors.append(dict(index=n,t=F(w["t"]),state=v,hash=w["center_hash"]))
def up(x):return F(-(-x.numerator*S//x.denominator),S)
def dn(x):return F(x.numerator*S//x.denominator,S)
def roundiv(a):return dn(a[0]),up(a[1])
def sqrtup(x):return sqbounds(x)[1]
def sqrtlo(x):return sqbounds(x)[0]
def mul(a,b):
 z=[x*y for x in a for y in b];return dn(min(z)),up(max(z))
def div(a,b):assert b[0]>0;return mul(a,(1/b[1],1/b[0]))
def addiv(a,b):return dn(a[0]+b[0]),up(a[1]+b[1])
def subiv(a,b):return addiv(a,(-b[1],-b[0]))
def inter(a,b):
 c=(max(a[0],b[0]),min(a[1],b[1]));assert c[0]<=c[1],(a,b);return c
def abslow(a):return F(0) if a[0]<=0<=a[1] else min(abs(a[0]),abs(a[1]))
for a in anchors:
 den,m=a.pop("state");shell={}
 for k,w in m.items():
  l=k2(k);shell[l]=shell.get(l,0)+sum(x*x for x in w)
 a["shells"]={l:(dn(F(v,den*den)),up(F(v,den*den))) for l,v in shell.items()}
# Real center distance bound using all actual certified H0 polynomial changes.
delta=[];polys=[]
for s,b in zip(seg,Bseg):
 h=s["end"]-s["start"];d=s["data"];poly=d["M0l1"][0];tail=d["tail_remainder_coeff"][0];p=d["degree"]
 polys.append((poly,tail,s["combinedJ0"],p))
 delta.append(up(sum(v*h**j for j,v in enumerate(poly) if j>=1)+s["combinedJ0"]))
pref=[F(0)]
for x in delta:pref.append(pref[-1]+x)
ANCHOR_CACHE={}
def weighted_anchor(theta,a):
 # Round the actual theta enclosure OUTWARD to 1e-4. Rigorously widen
 # weights at both ends; cache only identical enclosing rational bins.
 unit=10**4
 l=F(theta[0].numerator*unit//theta[0].denominator,unit)
 h=F(-(-theta[1].numerator*unit//theta[1].denominator),unit)
 assert 0<=l<=theta[0]<=theta[1]<=h
 key=(a["index"],l,h)
 if key not in ANCHOR_CACHE:
  lo=sum(dn(w[0]/(1+h*k)) for k,w in a["shells"].items())
  hi=sum(up(w[1]/(1+l*k)) for k,w in a["shells"].items())
  ANCHOR_CACHE[key]=(lo,hi)
 return ANCHOR_CACHE[key]
def bessel_caps(p,coef,rhi):
 return up(max(x*y for x in p for y in coef)+rhi)
def geometric_upper(p,slo,shi,a,b,C,D,E,Fx):
 # Safe one-dimensional subdivision of upper-parameter concave expression;
 # retains shared s across common premium and residual. No independent global extrema.
 if D[0]>0:shi=min(shi,C[1]/D[0])
 if Fx[0]>0:shi=min(shi,E[1]/Fx[0])
 assert slo<=shi
 best=None
 for i in range(32):
  l=slo+(shi-slo)*i/32;h=slo+(shi-slo)*(i+1)/32
  L=max(F(1),a[0]*l-b[1]);H=max(L,a[1]*h-b[0])
  r=sqrtup(max(F(0),C[1]-D[0]*l)*max(F(0),E[1]-Fx[0]*l))
  value=bessel_caps(p,(L,H),r)
  best=value if best is None else max(best,value)
 return best
rows=[];totals={k:dict(GA_over_A=[F(0),F(0)],GA_over_AX=[F(0),F(0)],net_A=[F(0),F(0)],net_AX=[F(0),F(0)]) for k in ("1/2","1")}
def masked(a,omega):return (F(0),F(0)) if omega=="inactive" else (min(F(0),a[0]),max(F(0),a[1])) if omega=="undecided" else a
def gate_result(lo,hi,T):return "pass" if hi<=T[0] else ("fail" if lo>T[1] else "unknown")
part=int(sys.argv[1]);assert 0<=part<4
loidx=471*part;hiidx=471*(part+1)
for q,g,r in zip(gate["slabs"][loidx:hiidx],gr["slabs"][loidx:hiidx],rank["slabs"][loidx:hiidx]):
 assert (q["start"],q["end"])==(g["start"],g["end"])==(r["start"],r["end"])
 U,Z,A,B=map(roundiv,(r["U"],r["Z"],r["A"],r["B"]));G,V,P,GA,M=map(roundiv,(r["G"],r["V"],r["P"],r["GA"],r["M"]));X=roundiv((M[0]/gate["Z0"],M[1]/gate["Z0"]))
 m=div(A,Z);theta=(1/m[1],1/m[0])
 delta_iv=(max(F(0),G[0]/(G[0]+Z[1]**2)),min(F(1),G[1]/(G[1]+Z[0]**2)))
 delta_iv=roundiv(delta_iv);dl,dh=delta_iv;gl,gh=1-dh,1-dl;assert 0<gl<=gh and dl>0
 gam=(gl,gh);vv=inter(div(V,m),(max(F(0),B[0]*Z[0]/A[1]**2-1),B[1]*Z[1]/A[0]**2-1))
 vv=roundiv(vv);vl,vh=vv
 # Variational 2x2 inverse-moment bound, exact shared normalization.
 dlo0=dn(gl*dl**2/((1+gh)*vh+2*dh));dhi0=up(gh*dh/2)
 tlo=(1+dlo0)/(1+gh);thi=1-gl/2
 # Subtract proven low-shell masses, residual measure still nonnegative.
 mass={int(k):max(F(0),dn(x)) for k,x in g["mass"].items()};uK=sum(mass.values());zK=sum(l*w for l,w in mass.items());aK=sum(l*l*w for l,w in mass.items())
 Urlo=max(F(0),U[0]-uK);Zrlo=max(F(0),Z[0]-zK);Zrhi=max(F(0),Z[1]-zK);Arhi=max(F(0),A[1]-aK)
 low_shell=sum(w/(1+theta[1]*l) for l,w in mass.items());low_res=Urlo**2/(Urlo+theta[1]*Zrhi) if Urlo else F(0)
 tlo=max(tlo,(low_shell+low_res)/U[1])
 lost_shell=sum(w*theta[0]*l/(1+theta[0]*l) for l,w in mass.items());lost_res=theta[0]*Zrlo**2/(Zrlo+theta[0]*Arhi) if Zrlo else F(0)
 thi=min(thi,1-(lost_shell+lost_res)/U[1])
 t_before=(tlo,thi);assert tlo<=thi
 # Actual local weighted reference from exact saved anchors plus certified H0 carry.
 i=q["segment"];s=seg[i];b=Bseg[i];a0=q["start"]-s["start"];a1=q["end"]-s["start"];h=s["end"]-s["start"];poly,tail,jump,p=polys[i]
 rem=tail*a1**(p+1)
 disL=up(sum(v*a1**j for j,v in enumerate(poly) if j>=1)+rem)
 disR=up(sum(v*(h**j-a0**j) for j,v in enumerate(poly) if j>=1)+rem+jump)
 best_anchor_lo=best_anchor_hi=None
 for a in anchors:
  n=a["index"];dist=(pref[i]-pref[n]+disL) if n<=i else (pref[n]-pref[i+1]+disR)
  e=up(dist+b["E"]);lo,hi=weighted_anchor(theta,a)
  cand=(max(F(0),sqrtlo(lo)-e)**2/U[1],(sqrtup(hi)+e)**2/U[0])
  if cand[0]>tlo:tlo=cand[0];best_anchor_lo=n
  if cand[1]<thi:thi=cand[1];best_anchor_hi=n
 assert tlo<=thi
 tlo,thi=dn(tlo),up(thi)
 dlow=dn(max(dlo0,(1+gl)*tlo-1));dhigh=up(min(dhi0,(1+gh)*thi-1));assert 0<dlow<=dhigh
 slo,shi=dn(1/dhigh),up(1/dlow)
 pp=div(P,Z);Pmin=abslow(P)
 N0=up(up(q["Uinf"])*sqrtup(Z[1]));Fn=up(up(q["Ginf"])*sqrtup(Z[1])+up(q["Uinf"])*sqrtup(A[1]))
 n2=N0**2+theta[1]*Fn**2
 # Gradient Bessel upper and rigorous lower from actual signed covariant leg.
 rg=sqrtup(max(F(0),V[1]/A[0]*(Fn**2-Pmin**2/Z[1])))
 bgu=bessel_caps(pp,(F(1),F(1)),rg);bgminus=bessel_caps((-pp[1],-pp[0]),(F(1),F(1)),rg)
 CNi=subiv(div(GA,A),pp);bgl=pp[0]+abslow(CNi)
 # Shared one-variable inverse Gram s. Fully outward coefficient box.
 aa=(gl*dl/(1+gh),gh*dh/(1+gl));bb=(dl/(1+gh),dh/(1+gl))
 Cc=((vl+2*dl/(1+gh))/(U[1]*gh),(vh+2*dh/(1+gl))/(U[0]*gl))
 Dd=(dl**2/(U[1]*(1+gh)),dh**2/(U[0]*(1+gl)))
 Fx=(Pmin**2/(U[1]*m[1]**2*(1+gh)),max(abs(x) for x in P)**2/(U[0]*m[0]**2*(1+gl)))
 Ee=(F(0),n2-Fx[0]);assert Ee[1]>=0
 aa,bb,Cc,Dd,Ee,Fx=map(roundiv,(aa,bb,Cc,Dd,Ee,Fx))
 bmu=geometric_upper(pp,slo,shi,aa,bb,Cc,Dd,Ee,Fx);bmminus=geometric_upper((-pp[1],-pp[0]),slo,shi,aa,bb,Cc,Dd,Ee,Fx)
 lam=(max(F(1),aa[0]*slo-bb[1]),max(F(1),aa[1]*shi-bb[0]));lp=mul(lam,pp);rml=abslow(subiv(div(GA,A),lp));bml=lp[0]+rml
 # Explicit no-D direct alternative (not extra physical credit).
 direct=sqrtup(n2*(dh+gh*vh)/(U[0]*gl**2))
 # Both upper caps refer to same signed common GA/A.
 prior=div(GA,A);joint=inter(prior,(-min(bgminus,bmminus,direct),min(bgu,bmu,direct)))
 positive_bg=max(F(0),bgu);positive_bm=max(F(0),bmu)
 H=(NU**4*m[0]/M[1]**2,NU**4*m[1]/M[0]**2)
 Tclk=(Z[0]*gate["Z0"]*(1+H[0])/NU**3,Z[1]*gate["Z0"]*(1+H[1])/NU**3)
 Bplus=addiv(div(B,A),div(Z,U));Tcost=div(mul(Bplus,(NU,NU)),X);T=(max(Tclk[0],Tcost[0]),max(Tclk[1],Tcost[1]))
 low_bound=max(F(0),bgl,bml,prior[0])
 # A fail of both envelope actual values needs each lower above threshold.
 def outcome(T):
  if min(positive_bg,positive_bm)<=T[0]:return "pass"
  if max(F(0),bgl)>T[1] and max(F(0),bml)>T[1]:return "fail_both"
  return "unknown"
 row=dict(start=q["start"],end=q["end"],segment=i,certified_center=r["certified_center"],theta=theta,gamma=gam,delta=delta_iv,v=vv,t_before_anchors=t_before,t=[tlo,thi],M0=[U[0]*tlo,U[1]*thi],d=[dlow,dhigh],s=[slo,shi],anchor_lo=best_anchor_lo,anchor_hi=best_anchor_hi,lambda_mix=lam,N0_upper=N0,Fn_upper=Fn,bg=[bgl,bgu],bm=[bml,bmu],bg_minus_upper=bgminus,bm_minus_upper=bmminus,direct_cap=direct,prior_GA_over_A=prior,joint_GA_over_A=joint,upper_winner="mixed" if positive_bm<positive_bg else "gradient" if positive_bg<positive_bm else "tie",actual_dominance="mixed" if bmu<bgl else "gradient" if bgu<bml else "undecided",Tclock=Tclk,Tcost=Tcost,Tmax=T,reference=outcome(T),cost_reference=outcome(Tcost),gates={})
 dt=q["end"]-q["start"]
 for k in ("1/2","1"):
  gq=r["gates"][k];omega=gq["Omega"]
  ga=inter(tuple(gq["physical"]["GA_over_A"]),joint)
  cost=roundiv(gq["physical"]["nu_B_over_A_plus_c"]);net=subiv(ga,cost)
  row["gates"][k]=dict(Omega=omega,source=ga,net_once=net,reference=outcome(T),cost_reference=outcome(Tcost))
  for name,val in (("GA_over_A",ga),("GA_over_AX",div(ga,X)),("net_A",net),("net_AX",div(net,X))):
   totals[k][name]=list(addiv(totals[k][name],mul(masked(val,omega),(dt,dt))))
 rows.append(row)
 if len(rows)%25==0:print("PROGRESS",len(rows),"cache",len(ANCHOR_CACHE),"seconds",time.monotonic()-t0,flush=True)
assert len(rows)==471
out=dict(part=part,first_index=loidx,last_index_exclusive=hiidx,scope="Outward rational-rounded pointwise mixed and gradient signed Bessel bounds on actual normalized periodic P4 path; spectral moment intervals not invented samples; no R3 Sobolev constant, no C4 or new physical debit",slabs=rows,totals=totals,counts=dict(upper_winner={x:sum(r["upper_winner"]==x for r in rows) for x in ("mixed","gradient","tie")},actual_dominance={x:sum(r["actual_dominance"]==x for r in rows) for x in ("mixed","gradient","undecided")},improved_prior=sum(r["joint_GA_over_A"]!=r["prior_GA_over_A"] for r in rows),reference={x:sum(r["reference"]==x for r in rows) for x in ("pass","fail_both","unknown")},cost_reference={x:sum(r["cost_reference"]==x for r in rows) for x in ("pass","fail_both","unknown")},anchor_lo=sum(r["anchor_lo"] is not None for r in rows),anchor_hi=sum(r["anchor_hi"] is not None for r in rows)),
segments=[dict(segment=i,slabs=sum(r["segment"]==i for r in rows),mixed_upper=sum(r["segment"]==i and r["upper_winner"]=="mixed" for r in rows),improved_prior=sum(r["segment"]==i and r["joint_GA_over_A"]!=r["prior_GA_over_A"] for r in rows)) for i in range(32)])
Path(f"p4_mixed_gradient_envelope_part{part}.json").write_text(json.dumps(enc(out),indent=2));print("P4_MIXED_GRADIENT_ENVELOPE_SUMMARY",json.dumps(enc({k:v for k,v in out.items() if k!="slabs"})),flush=True)
