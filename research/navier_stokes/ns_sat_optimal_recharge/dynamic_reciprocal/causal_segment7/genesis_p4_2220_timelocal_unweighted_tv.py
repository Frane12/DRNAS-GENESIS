#!/usr/bin/env python3
"""Actual compact-prefix unweighted pair TV envelope; row weights only analytical
upper coefficients in a fixed unweighted observable, no PDE replay/reset.
Reads original verified CORE row and moment artifact plus same signed chain/dynamic
H3 error rows. Weighted H4 inequalities retain shared actual B and recenter jumps.
"""
import json,sys,math
from fractions import Fraction as F
sys.set_int_max_str_digits(0)
nu=F(1,1000); den=10**14
def Q(x):return F(x["exact"]) if isinstance(x,dict) and "exact" in x else F(x)
def ceil(x,d=den):return F(-(-x.numerator*d//x.denominator),d)
def up(x,d=den):
 assert x>=0
 q=-(-x.numerator*d*d//x.denominator); r=math.isqrt(q)
 return F(r+(r*r<q),d)
def downsqrt(x,d=den):
 assert x>0
 r=math.isqrt(x.numerator*d*d//x.denominator)
 assert r>0
 return F(r,d)
def enc(x):
 if isinstance(x,F):return str(x)
 if isinstance(x,dict):return {k:enc(v) for k,v in x.items()}
 if isinstance(x,(list,tuple)):return [enc(v) for v in x]
 return x
def preview(x):return format(float(x),".8g")
def read(p):return json.load(open(p))
tvfile,momentfile,chainfile,dynfile,outfile=sys.argv[1:6]
old=read(tvfile); moments=read(momentfile); chain=read(chainfile); dyn=read(dynfile)
payload="939b88c1dd609ac2d211e7f03d2dd44394c351af6dab6c78b012f38615d43ca4"
assert old["state_payload"]==moments["checkpoint_payload"]==chain["checkpoint_payload"]==dyn["checkpoint_payload"]==payload
assert old["chain_terminal"]==moments["chain_terminal"]==dyn["chain_terminal"]==chain["terminal_hash"]
assert len(old["rows"])==len(moments["rows"])==len(chain["rows"])==len(dyn["rows"])==2220
B0=Q(old["B0"]);assert B0==F(401,16)
def coefficient_bounds(m2,m,z,zhi):
 # original Sobolev constants, exact log/rho and covariance centering
 s=downsqrt(z); su=up(zhi)
 om=min(nu*m+16*m*m,nu*m+8*m2*m2+8*m*su)
 A0=F(1);A1=9*m;A2=3*m+144*m*m;At=2*om
 # At valid also in Frobenius: augmented unit-projector derivative norm
 # sqrt(2/a)*Omega < 2 Omega for a=137/256>1/2.
 rho=64*m*m/z;ell=0
 while F(2**ell)<1+rho:ell+=1
 W0=F(ell);W1=3*m/s;W2=18*m*m/z+m/s;Wt=(W0+4)*om/s
 D0=W0;D1=W0*A1+2*W1;D2=W0*A2+2*W1*A1+2*W2
 Dt=W0*At+2*Wt
 zp=2*su*om
 return {"A":(A0,A1,A2,At),"WA":(D0,D1,D2,Dt),
         "WA_over_Z":(D0/z,D1/z,D2/z,Dt/z+2*D0*zp/z**2)}
rows=[];lastc=laste=lastj=F(0)
for i,(r,mr,ch,dr) in enumerate(zip(old["rows"],moments["rows"],chain["rows"],dyn["rows"])):
 assert r["index"]==mr["index"]==dr["index"]==i
 assert r["dependency"]==mr["dependency"]==dr["dependency"]==ch["row_hash"]
 l,h=Q(r["start"]),Q(r["end"]);assert l==Q(ch["start"])==F(i,10000) and h==Q(ch["end"])==F(i+1,10000)
 m2,m=Q(r["m2"]),Q(r["m3"]);assert 0<m2<=m
 z,zhi=map(Q,mr["Z"]); assert zhi>=z>=8
 Blo,Bhi=map(Q,mr["B"]);assert Bhi>=Blo>=0
 c,e,j=map(Q,(r["center_H4"],r["error_H4"],r["jump_H4"]))
 assert c>=lastc and e>=laste and j>=lastj
 W=Q(dr["W"]);assert W>=0
 d=coefficient_bounds(m2,m,z,zhi)
 weights={}
 for k,(d0,d1,d2,dt2) in d.items():
  cp=5*d0+288*d2;cm=30*d1+288*d2
  weights[k]=[ceil(134*cp*m*m),ceil(2*nu*(cp+cm)+126*dt2)]
 rows.append(dict(index=i,dep=r["dependency"],dt=h-l,m2=m2,m=m,z=z,zhi=zhi,
                  Blo=Blo,Bhi=Bhi,source=Q(r["source"]),center=c-lastc,error=e-laste,
                  recenter=j-lastj,W2=W*W,I=Q(r["I4_upper"]),coeff=d,weights=weights))
 lastc,laste,lastj=c,e,j
# shared B endpoints: both actual row enclosures contain true common endpoint.
for i in range(len(rows)-1):
 lo=max(rows[i]["Blo"],rows[i+1]["Blo"]);hi=min(rows[i]["Bhi"],rows[i+1]["Bhi"])
 assert hi>=lo
 rows[i]["B_boundary"]=(lo,hi)
def weighted_H4(R,q):
 assert len(R)==len(q)>0 and all(x>0 for x in q)
 # direct H3 energy weighted, one history, exact signed weight motion:
 direct=q[0]*B0/nu-q[-1]*R[-1]["Blo"]/nu
 direct+=sum(ceil(a*r["dt"]*r["source"]**2/nu**2) for r,a in zip(R,q))
 # actual integrated center and error weights; recenter charge already /nu
 center=sum(ceil(a*r["center"]) for r,a in zip(R,q))
 err=sum(ceil(a*r["error"]) for r,a in zip(R,q))
 wjump=F(0);rjump=F(0)
 for i in range(len(R)-1):
  dq=q[i+1]-q[i];lo,hi=R[i]["B_boundary"]
  direct+=ceil(dq*(hi if dq>=0 else lo)/nu)
  # simultaneous q change and recenter: delta q times OLD actual e²,
  # plus q_new times actual positive recenter upper. e² lower=0.
  wjump+=ceil(max(F(0),dq)*R[i]["W2"]/nu)
  rjump+=ceil(q[i+1]*R[i]["recenter"])
 direct=ceil(direct);carry=ceil(2*(center+err+wjump+rjump))
 baseline=ceil(max(q)*R[-1]["I"])
 assert min(direct,carry,baseline)>=0
 return dict(upper=min(direct,carry,baseline),direct=direct,carry=carry,baseline=baseline,
             center=center,error=err,weight_jump=wjump,recenter=rjump)
outputs=[]
for N in (100,500,1000,1500,2000,2220):
 R=rows[:N]; E={}
 for k in ("A","WA","WA_over_Z"):
  aa=[r["weights"][k][0] for r in R];bb=[r["weights"][k][1] for r in R]
  Ibb=weighted_H4(R,bb)
  candidates=[]
  for label,q in (("unit",[F(1)]*N),("linear_coefficient",aa),("quadratic_coefficient",bb)):
   Iq=weighted_H4(R,q); c=ceil(sum(ceil(a*a*r["dt"]/x) for a,r,x in zip(aa,R,q)))
   candidates.append(dict(label=label,weighted_H4=Iq,cauchy_first=c,linear=up(c*Iq["upper"])))
  lower_linear=min(v["linear"] for v in candidates)
  E[k]=dict(upper=ceil(lower_linear+Ibb["upper"]),linear=lower_linear,quadratic=Ibb,candidates=candidates)
 row=dict(rows=N,time=F(N,10000),TV=E);outputs.append(row)
 print("GENESIS_P4_TIME_LOCAL",N,{k:preview(v["upper"]) for k,v in E.items()},flush=True)
json.dump(enc(dict(scope="actual 2220 fixed periodic prefix; same unweighted pair derivative TV, row coefficient upper weights only; not observed TV/no future claim",
                   state_payload=payload,chain_terminal=chain["terminal_hash"],checkpoints=outputs,rows=rows)),open(outfile,"w"),sort_keys=True)
