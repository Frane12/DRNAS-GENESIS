#!/usr/bin/env python3
"""Actual same P4 compact-prefix unweighted pair TV envelope, not measured TV.
Inputs SHA-pinned native 2220 checkpoint, signed 2220 full dependency chain and
dynamic H2/H3 error rows. No PDE replay, no future regularity, no physical debit.
All comparisons, square roots, time integration and envelopes rational."""
import json,sys,hashlib,math
from pathlib import Path
from fractions import Fraction as F
sys.set_int_max_str_digits(0)
nu=F(1,1000); den=10**14
Q=lambda x: F(x["exact"]) if isinstance(x,dict) and "exact" in x else F(x)
def decode(x):
 if isinstance(x,dict):
  if set(x)=={"exact","preview"}:return F(x["exact"])
  return {k:decode(v) for k,v in x.items()}
 if isinstance(x,list):return [decode(v) for v in x]
 return x
def enc(x):
 if isinstance(x,F): return str(x)
 if isinstance(x,dict):return {k:enc(v) for k,v in x.items()}
 if isinstance(x,(tuple,list)):return [enc(v) for v in x]
 return x
def ceil(x,d=den):return F(-(-x.numerator*d//x.denominator),d)
def up(x,d=den):
 assert x>=0
 q=-(-x.numerator*d*d//x.denominator); r=math.isqrt(q)
 return F(r+(r*r<q),d)
def interval_upper(p,l,h):return max(F(0),sum(max(x*l**i,x*h**i) for i,x in enumerate(p)))
def read(p):return json.load(open(p))
def preview(x):return format(float(x),".8g")
statefile,chainfile,dynfile,outfile,momentfile=sys.argv[1:6]
ck=read(statefile);payload=ck.pop("payload_sha256")
assert hashlib.sha256(json.dumps(ck,sort_keys=True,separators=(",",":")).encode()).hexdigest()==payload
assert payload=="939b88c1dd609ac2d211e7f03d2dd44394c351af6dab6c78b012f38615d43ca4"
assert ck["center_hash"]=="1357e814d33cb70f6a5055babea6f217c4ba53ef5638900f191a7d7a240682a5"
assert Q(ck["t"])==F(111,500)
state=decode(ck["accepted_state"]);segs=state["segments"];assert len(segs)==64
chain=read(chainfile);dyn=read(dynfile)
assert chain["checkpoint_payload"]==dyn["checkpoint_payload"]==payload
assert chain["terminal_hash"]==dyn["chain_terminal"] and len(chain["rows"])==len(dyn["rows"])==2220
assert chain["rows"][2212]["row_hash"]=="5fb9db424e4ff97d0fd69db1c3756a1b8b869ece5993cf10813601e097b3ac56"
ml=read(momentfile);assert ml["checkpoint_payload"]==payload and ml["chain_terminal"]==chain["terminal_hash"] and len(ml["rows"])==2220
# Original t0 unweighted B=||u||H3^2 exact (direct initial coefficient sum 6416/256).
B0=F(401,16)
mfirst=F(25174987197469,5000000000000); I4first=F(109)
# z=8 strict lower: Z0=137/16 and all actual first2220 rows certified growing records
z=F(8)
def envelopes(m,I,T):
 # Prior f9e8... exactly proven estimate for actual coefficient A, WA, WA/Z.
 om=nu*m+16*m*m
 At=3*om; A0=F(1); A1=9*m; A2=3*m+144*m*m
 rho=64*m*m/z; R1=48*m*m/z; R2=34*m*m/z
 Rt=16*m*om/z+16*m**3*om/z**2
 W0=rho; W1=R1; W2=R2+R1**2; Wt=(rho+2)*Rt
 D0=W0;D1=W0*A1+2*W1;D2=W0*A2+2*W1*A1+2*W2
 Dt=W0*At+2*Wt
 zp=2*m*om
 def tv(d0,d1,d2,dt):
  cp=5*d0+288*d2;cm=30*d1+288*d2
  return ceil(134*cp*m*m*up(T*I)+2*nu*(cp+cm)*I+126*dt*I)
 return {"A":tv(A0,A1,A2,At),"WA":tv(D0,D1,D2,Dt),
         "WA_over_Z":tv(D0/z,D1/z,D2/z,Dt/z+2*D0*zp/z**2),
         "coefficient_bounds":{"A":[A0,A1,A2,At],"WA":[D0,D1,D2,Dt],
          "WA_over_Z":[D0/z,D1/z,D2/z,Dt/z+2*D0*zp/z**2]}}
# Three valid I4 routes:
# (1) direct actual H3 balance; (2) direct from accepted first100 H3/ I4;
# (3) carried error H4 energy plus center H4, with all recenter jumps.
direct=B0/nu; directtail=I4first+mfirst*mfirst/nu
error_integral=F(0); center_integral=F(0); jumps=F(0)
m3max=F(0); m2max=F(0); rows=[]; out=[]; nmeta=0
for ix,(ch,dr) in enumerate(zip(chain["rows"],dyn["rows"])):
 assert ch["index"]==ix if "index" in ch else True
 assert dr["index"]==ix and dr["dependency"]==ch["row_hash"] and dr["segment"]==ch["segment"]
 l,h=Q(ch["start"]),Q(ch["end"]);assert l==F(ix,10000) and h==F(ix+1,10000)
 dt=h-l;i=ch["segment"];seg=segs[i];d=seg["data"];pr=chain["segment_proofs"][i]
 assert ch["barrier_proof_hash"]==pr["proof_hash"]
 assert pr["center_input"]==seg["center_input_hash"] and pr["center_output"]==seg["change"]["new_hash"]
 assert pr["residual_hashes"]==d["residual_hashes"]
 E,X,Y,W=map(Q,[dr["E"],dr["X"],dr["Y"],dr["W"]])
 alpha,V2,V3,r1,r2=map(Q,[dr["alpha"],dr["V2"],dr["V3"],dr["r1"],dr["r2"]])
 radii=list(map(Q,dr["poly_radii"]));kv=Q(pr["Kv"])
 # V2,V3 bound actual finite-support heat center spatial derivative sup => mean L2.
 c2,c3=V2,V3; m2,m3=c2+Y,c3+W
 used="L1_center_support"
 if "center_moment_polynomials" in d:
  pols=d["center_moment_polynomials"];assert len(pols)==4
  lt,ht=l-seg["start"],h-seg["start"];assert lt>=0 and ht>=lt
  p2,p3=up(interval_upper(pols[2],lt,ht)),up(interval_upper(pols[3],lt,ht))
  m2=min(m2,p2+radii[2]);m3=min(m3,p3+radii[3])
  c2=min(c2,p2+radii[2]-Y);c3=min(c3,p3+radii[3]-W)
  used="stored_polynomial_moment_plus_carried_error";nmeta+=1
 mr=ml["rows"][ix];assert mr["index"]==ix and mr["dependency"]==ch["row_hash"]
 m2=min(m2,up(F(mr["A"][1])));m3=min(m3,up(F(mr["B"][1])))
 # actual center heat norm <= actual u norm + carried error radius
 c3=min(c3,m3+W)
 used+="+original_true_moment_shard"
 if ix<100:m3=min(m3,mfirst)
 m2=min(m2,m3);m2=ceil(m2);m3=ceil(m3)
 assert m2>0 and m3>=m2 and c3>=0
 m2max=max(m2max,m2);m3max=max(m3max,m3)
 # Direct actual (not numerical residual) H3 energy:
 # B'+nu H4^2 <= ||D2 N||^2/nu, ||D2N||<=min(32m3^2,35m2*m3).
 source=min(32*m3*m3,35*m2*m3)
 step=ceil(dt*source**2/nu**2)
 direct+=step
 if ix>=100:directtail+=step
 # Actual carried heat-center error H3 balance as in certified dynamic proof.
 pos3=(8*alpha+338*up(Y*W))*W*W+(12*V2*Y+8*V3*X)*W+(V3*E+r2)**2/nu
 error_integral+=ceil(dt*pos3/nu)
 # center support |k|<=2Kv, hence H4<=2Kv*H3.
 center_integral+=ceil(dt*(2*kv*c3)**2)
 if "recenter" in ch:
  J3=Q(ch["recenter"]["J3_upper"])
  assert J3>=0
  jumps+=ceil((2*W*J3+J3*J3)/nu)
 err_route=2*(center_integral+error_integral+jumps)
 choices=[direct,err_route]
 if ix>=99:choices.append(directtail)
 if ix==99:choices.append(I4first)
 I=min(choices)
 rows.append(dict(index=ix,segment=i,start=l,end=h,dependency=ch["row_hash"],
   m2=m2,m3=m3,center_H3=c3,mode=used,source=source,direct=direct,
   center_H4=center_integral,error_H4=error_integral,jump_H4=jumps,
   error_route=err_route,direct_tail_from_first100=directtail if ix>=99 else None,I4_upper=I))
 if ix+1 in [100,500,1000,1500,2000,2220]:
  e=envelopes(m3max,I,h)
  row=dict(rows=ix+1,time=h,m2_sup=m2max,m3_sup=m3max,I4_upper=I,
    direct=direct,error_route=err_route,direct_tail_from_first100=directtail,
    integrated_center_H4=center_integral,integrated_error_H4=error_integral,
    recenter_jump_H4=jumps,TV=e,n_stored_moment_rows=nmeta)
  out.append(row)
  print("CORE_ACTUAL_P4_UNWEIGHTED_TV_CHECKPOINT",ix+1,preview(m3max),preview(I),
   {k:preview(e[k]) for k in ("A","WA","WA_over_Z")},used,flush=True)
assert len(rows)==2220 and len(out)==6
assert rows[-1]["end"]==F(111,500)
print("CORE_ACTUAL_P4_UNWEIGHTED_TV_FINAL",len(rows),"stored_moment_rows",nmeta,flush=True)
json.dump(enc(dict(scope="same certified periodic P4 prefix only; original all2220 true moment shards intersected with native center/error bounds. theoretical upper envelopes, NOT measured TV nor future H3/H4. No physical debit.",
 state_payload=payload,chain_terminal=chain["terminal_hash"],B0=B0,nu=nu,Z_lower=z,
 first100_m3=mfirst,first100_I4=I4first,checkpoints=out,rows=rows)),open(outfile,"w"),sort_keys=True)
