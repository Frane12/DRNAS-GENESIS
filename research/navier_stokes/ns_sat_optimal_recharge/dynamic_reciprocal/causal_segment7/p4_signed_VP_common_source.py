import argparse,json,math,time,sys
from fractions import Fraction as Q
from functools import reduce
from itertools import product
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
def coeffsum(ops):
    ops=[(d,m,s) for d,m,s in ops if m and s]
    if not ops:return 1,{}
    d=math.lcm(*(d*s.denominator for d,m,s in ops));o={}
    for de,m,s in ops:
        a=(d//(de*s.denominator))*s.numerator
        for k,v in m.items():addmode(o,k,tuple(a*x for x in v))
    return reduce_map(d,o)
def scale(A,s):return coeffsum([(A[0],A[1],Q(s))])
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
def projection(A):
    d,m=A
    z=math.lcm(*(k2(k) or 1 for k in m))
    out={}
    for k,v in m.items():
        s=k2(k)
        if s:
            r=sum(k[i]*v[2*i] for i in range(3));im=sum(k[i]*v[2*i+1] for i in range(3))
            f=z//s
            w=tuple(f*(s*v[j]-k[j//2]*(r if j%2==0 else im)) for j in range(6))
        else:w=tuple(z*x for x in v)
        if any(w):out[k]=w
    return reduce_map(d*z,out)
def verify(A):
    d,m=A
    assert d>0
    for k,v in m.items():
        assert sum(k[i]*v[2*i] for i in range(3))==0
        assert sum(k[i]*v[2*i+1] for i in range(3))==0
        w=m[tuple(-x for x in k)]
        assert all(v[j]==((-1 if j%2 else 1)*w[j]) for j in range(6))
def raw(A,B):
    da,ma=A; db,mb=B; out={}
    rowsB=list(mb.items())
    # -i * (U(k) dot l) * V(l), every generated Fourier mode
    for (a,b,c),(ur,ui,vr,vi,wr,wi) in ma.items():
        for (x,y,z),v in rowsB:
            rr=ur*x+vr*y+wr*z; ii=ui*x+vi*y+wi*z
            if rr==0 and ii==0:continue
            k=(a+x,b+y,c+z); w0,w1,w2,w3,w4,w5=v
            w=(ii*w0+rr*w1,ii*w1-rr*w0,ii*w2+rr*w3,ii*w3-rr*w2,ii*w4+rr*w5,ii*w5-rr*w4)
            old=out.get(k)
            if old is None:out[k]=w
            else:out[k]=(old[0]+w[0],old[1]+w[1],old[2]+w[2],old[3]+w[3],old[4]+w[4],old[5]+w[5])
    return reduce_map(da*db,{k:v for k,v in out.items() if any(v)})
def diffusion(A):
    d,m=A
    return reduce_map(d*1000,{k:tuple(-k2(k)*x for x in v) for k,v in m.items() if k2(k)})
def l2square(A,j):
    d,m=A
    return Q(sum((k2(k)**j)*sum(x*x for x in v) for k,v in m.items()),d*d)
def sqrtceil(z,scale=10**12):
    assert z>=0
    n=(z.numerator*scale**2+z.denominator-1)//z.denominator
    r=math.isqrt(n);r+=r*r<n
    y=Q(r,scale);assert y*y>=z
    return y
def sharp(A,j):
    d,m=A
    # S Fourier Frobenius squared=|k|^2|v_k|^2/2; trace zero yields
    # -lambda_min <= sqrt(2/3)||S||F. Thus alpha <= sum sqrt(k2*|v_k|^2/3)
    # Hessian Frobenius <= sum |k|^2 |v_k|.
    return sum((sqrtceil(Q(sum(x*x for x in v)*k2(k),3*d*d) if j==1 else Q(sum(x*x for x in v)*k2(k)**2,d*d)) for k,v in m.items()),Q(0))
def crude(A,j):
    d,m=A;return Q(sum(sum(abs(x) for x in v)*sum(abs(w) for w in k)**j for k,v in m.items()),d)
def ceil(x,d=10**15):return Q((x.numerator*d+x.denominator-1)//x.denominator,d)
def encode(x):
    if isinstance(x,Q):return {'exact':str(x),'preview':float(x)}
    if isinstance(x,dict):return {k:encode(v) for k,v in x.items()}
    if isinstance(x,(tuple,list)):return [encode(v) for v in x]
    return x
def log(label,obj): print(label,json.dumps(encode(obj),sort_keys=True),flush=True)
def carry(M1,M2,R0,R1,p,step):
    t=E=X=Q(0); limit=Q(1,16000); guard=limit-Q(1,10**9);slabs=0;trace=[]
    for i in range(100000):
        b=t+step
        alpha=sum(x*b**j for j,x in enumerate(M1));B=sum(x*b**j for j,x in enumerate(M2))
        if 2*alpha*step>=1:raise RuntimeError('step too large')
        I0=sum(R0[n]*(b**(n+1)-t**(n+1))/(n+1) for n in range(p,2*p+1))
        I1=sum(R1[n]*(b**(n+1)-t**(n+1))/(n+1) for n in range(p,2*p+1))
        # e^a <= 1/(1-a), outward every step, true inherited errors never reset
        Enew=ceil((E+I0)/(1-alpha*step));Xnew=ceil((X+B*step*Enew+I1)/(1-2*alpha*step))
        if Xnew>guard:return dict(final=t,E=E,X=X,slabs=slabs,step=step,guard=guard,rejected=dict(time=b,E=Enew,X=Xnew),trace=trace)
        E,X,t=Enew,Xnew,b;slabs+=1
        if slabs%1000==0:trace.append(dict(t=t,E=E,X=X))
    raise RuntimeError('did not reach exit, increase maxslabs')

# Exact artifact-only audit, with local initial polynomial recurrence used only
# to reconstruct coefficients already fixed by actual P4 (not a PDE replay).
from pathlib import Path
F=Q;S=10**14
sys.set_int_max_str_digits(0)
def dec(x):
 if isinstance(x,dict):
  if set(x)=={"exact","preview"}:return F(x["exact"])
  return {k:dec(v) for k,v in x.items()}
 if isinstance(x,list):return [dec(v) for v in x]
 return x
def up(x):return F(-(-x.numerator*S//x.denominator),S)
def dn(x):return F(x.numerator*S//x.denominator,S)
def root(x):
 assert x>=0
 y=math.isqrt(x.numerator*S*S//x.denominator);lo=F(y,S);hi=lo if lo*lo==x else F(y+1,S);return lo,hi
def mul(a,b):
 z=[x*y for x in a for y in b];return dn(min(z)),up(max(z))
def div(a,b):assert b[0]>0;return mul(a,(1/b[1],1/b[0]))
def addiv(a,b):return dn(a[0]+b[0]),up(a[1]+b[1])
def subiv(a,b):return addiv(a,(-b[1],-b[0]))
def inter(a,b):
 c=(max(a[0],b[0]),min(a[1],b[1]));assert c[0]<=c[1],(a,b);return c
def load(name,path):return dec(json.loads(next(Path(path).rglob(name)).read_text()))
gate=load("p4_tight_record_gate.json","gate");gr=load("p4_gram_delta_K_audit.json","gate");rat=load("p4_orthogonal_ratio_sharpen.json","ratio");com=load("p4_common_gram_numerator.json","common");orth=load("p4_energy_orthogonal_numerator.json","orth");chain=load("p4_interval_chain_1884.json","barrier")
initial_cert=load("p4_initial_gram_certificate.json","initialcert");assert len(initial_cert["intervals"])==100
checkpoint=json.loads(next(Path("checkpoint").rglob("*.checkpoint.json")).read_text());data=dec(checkpoint["accepted_state"]["segments"][0]["data"])
assert len(gate["slabs"])==len(gr["slabs"])==len(rat["slabs"])==len(com["slabs"])==len(orth["slabs"])==len(chain["rows"])==1884
assert data["mode"]=="full_no_spatial_truncation" and data["degree"]==4 and not any(data["tail_remainder_coeff"])
# Exact t0 Taylor coefficients through degree2 of already prescribed P4 center.
a=[initial()];conv={}
def Nraw(n):
 terms=[]
 for i in range(len(a)):
  j=n-i
  if 0<=j<len(a):
   if (i,j) not in conv:conv[i,j]=raw(a[i],a[j])
   terms.append((*conv[i,j],F(1)))
 return coeffsum(terms)
for n in (1,2):
 a.append(scale(coeffsum([(*projection(Nraw(n-1)),F(1)),(*diffusion(a[n-1]),F(1))]),F(1,n)));verify(a[-1])
# Compare exact first three l1 moments to actual P4 ledger generated by original full build.
def l1mom(A,j):
 d,m=A;return sum((sum(abs(x) for x in k)**j*sqrtceil(F(sum(x*x for x in v),d*d)) for k,v in m.items()),F(0))
for j in range(3):assert [l1mom(v,j) for v in a]==data["M0l1"][j][:3]
assert [len(x[1]) for x in a]==[20,92,308]
def ip(A,B,j):
 da,ma=A;db,mb=B
 return F(sum(k2(k)**j*sum(x*y for x,y in zip(v,mb[k])) for k,v in ma.items() if k in mb),da*db)
mom=[[sum((ip(a[i],a[n-i],j) for i in range(3) if 0<=n-i<3),F(0)) for n in range(5)] for j in range(4)]
N=[Nraw(n) for n in range(5)]
P=[sum((ip(N[i],a[n-i],1) for i in range(5) if 0<=n-i<3),F(0)) for n in range(7)]
GA=[sum((ip(N[i],a[n-i],2) for i in range(5) if 0<=n-i<3),F(0)) for n in range(7)]
energy=[sum((ip(N[i],a[n-i],0) for i in range(5) if 0<=n-i<3),F(0)) for n in range(7)]
assert not any(energy) and P[0]==F(1,2) and GA[0]==3
def polyiv(c,a,b):
 lo=hi=F(0)
 for n,x in enumerate(c):
  l=x*a**n;r=x*b**n
  lo+=min(l,r);hi+=max(l,r)
 return dn(lo),up(hi)
def pprod(a,b):
 z=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):z[i+j]+=x*y
 return z
def psub(a,b):
 z=[F(0)]*max(len(a),len(b))
 for i,x in enumerate(a):z[i]+=x
 for i,x in enumerate(b):z[i]-=x
 return z
Gp=psub(pprod(mom[0],mom[2]),pprod(mom[1],mom[1]));Fp=psub(pprod(mom[0],mom[3]),pprod(mom[1],mom[2]));Qp=psub(pprod(Gp,GA),pprod(Fp,P));assert Qp[0]==F(243,16)
# Bound u-v2(t) using actual whole-slab carried radii and exact known P4 higher coefficient remainder.
totals={str(k):{"lo":F(0),"hi":F(0),"weighted_lo":F(0),"weighted_hi":F(0),"prior_weighted_lo":F(0),"prior_weighted_hi":F(0),"VP_only_weighted_cap":F(0)} for k in (F(1,2),F(1))}
rows=[];local_Mlo=local_Mhi=gate["Z0"]
for q,r,rt,c,o,ch in zip(gate["slabs"],gr["slabs"],rat["slabs"],com["slabs"],orth["slabs"],chain["rows"]):
 assert (q["start"],q["end"])==(r["start"],r["end"])==(rt["start"],rt["end"])==(c["start"],c["end"])==(o["start"],o["end"])==(F(ch["start"]),F(ch["end"]))
 Ulo,Uhi=2*q["Elo"],2*q["Ehi"];Zl,Zh=q["Zlo"],q["Zhi"];Blo,Bhi=q["Blo"],q["Bhi"];Ml,Mh=q["Mlo"],q["Mhi"];Xl,Xh=Ml/gate["Z0"],Mh/gate["Z0"];dt=q["end"]-q["start"]
 # Signed P and GA from true field intervals, not a sampled trend.
 Pi=tuple(q["P"]);Gi=tuple(q["GA"])
 for v in c["anchors"]:
  Pi=inter(Pi,(v["P"]-v["EP"],v["P"]+v["EP"]));Gi=inter(Gi,(v["GA"]-v["EGA"],v["GA"]+v["EGA"]))
 local=None
 if q["segment"]==0:
  aa,bb=q["start"],q["end"]
  # Use actual within radii, not uniform full-segment H1 radius.
  E,X,Y,W=map(F,ch["within_bounds"])
  K=2*chain["segment_proofs"][0]["Kv"]
  tail=[sum(data["M0l1"][j][n]*bb**n for n in (3,4)) for j in range(3)]
  tail.append(K*tail[2])
  e=[up(x+y) for x,y in zip((E,X,Y,W),tail)]
  Vm=[polyiv(m,aa,bb) for m in mom];Vm=[(max(F(0),x[0]),x[1]) for x in Vm]
  GV=sum(l1mom(x,1)*bb**n for n,x in enumerate(a))
  GU=min(q["Ginf"],GV+13*root(e[2]*e[3])[1]);Ge=13*root(e[2]*e[3])[1]
  true=[]
  for j in range(4):
   l=root(Vm[j][0])[0];h=root(Vm[j][1])[1];true.append((max(F(0),l-e[j])**2,(h+e[j])**2))
  Ulo,Uhi=inter((Ulo,Uhi),true[0]);Zl,Zh=inter((Zl,Zh),true[1]);Blo,Bhi=inter((Blo,Bhi),true[3])
  Alo,Ahi=inter(tuple(r["A"]),true[2])
  # Cubic transport cancellation and shared middle-gradient error.
  Zu=root(Zh)[1];Zv=root(Vm[1][1])[1];Au=root(Ahi)[1];Av=root(Vm[2][1])[1]
  EP=up(e[1]*(GU*Zu+GV*Zv)+Ge*Zv*Zu);EGA=up(3*(e[2]*(GU*Au+GV*Av)+Ge*Av*Au))
  Pv=polyiv(P,aa,bb);GAv=polyiv(GA,aa,bb)
  Pi=inter(Pi,addiv(Pv,(-EP,EP)));Gi=inter(Gi,addiv(GAv,(-EGA,EGA)))
  local=dict(center_UZAB=Vm,center_P=Pv,center_GA=GAv,center_common_numerator=polyiv(Qp,aa,bb),radius=e,P_error=EP,GA_error=EGA,true_A=[Alo,Ahi])
 else:Alo,Ahi=r["A"]
 # Stronger independent exact P4 degree4 signed numerator certificate on first100.
 exactQ=None
 if q["segment"]==0:
  cert=initial_cert["intervals"][len(rows)];assert (F(cert["start"]),F(cert["end"]))==(q["start"],q["end"]) and cert["sign"]=="positive"
  true=[(F(x[0])-F(d),F(x[1])+F(d)) for x,d in zip(cert["center_moments"],cert["delta_moments"])]
  Ulo,Uhi=inter((Ulo,Uhi),true[0]);Zl,Zh=inter((Zl,Zh),true[1]);Alo,Ahi=inter((Alo,Ahi),true[2]);Blo,Bhi=inter((Blo,Bhi),true[3])
  Pi=inter(Pi,(F(cert["center_P"][0])-F(cert["delta_P"]),F(cert["center_P"][1])+F(cert["delta_P"])))
  Gi=inter(Gi,(F(cert["center_GA"][0])-F(cert["delta_GA"]),F(cert["center_GA"][1])+F(cert["delta_GA"])))
  exactQ=tuple(F(x)/2 for x in cert["true_Gamma"]);assert exactQ[0]>0
  local_Mlo=max(local_Mlo,Zl);local_Mhi=max(local_Mhi,Zh)
  Ml=max(Ml,local_Mlo);Mh=min(Mh,local_Mhi);Xl,Xh=Ml/gate["Z0"],Mh/gate["Z0"]
 row=dict(start=q["start"],end=q["end"],segment=q["segment"],P=Pi,GA=Gi,local_polynomial=local,actual_Gamma_Q=exactQ,actual_M=[Ml,Mh],gates={})
 for k in (F(1,2),F(1)):
  key=str(k);kr=rt["gates"][key];oo=o["gates"][key];omega=kr["Omega"];prior=tuple(oo["J_over_A"])
  if Ulo*Alo/Mh**2>k:omega="active"
  if Uhi*Ahi/Ml**2<=k:omega="inactive"
  if omega=="inactive":row["gates"][key]=dict(Omega=omega,J_over_A=(0,0));continue
  Al=max(Alo,(Zl**2+kr["Gram_conditional"])/Uhi,k*Ml**2/Uhi);Ah=Ahi
  Glo=max(kr["Gram_conditional"],Ulo*Al-Zh**2);Ghi=Uhi*Ah-Zl**2
  Flo=max(F(0),Ulo*Blo-Zh*Ah,Glo*Al/Zh);Fhi=Uhi*Bhi-Zl*Al
  ell=(max(oo["ell"][0],Flo/Ghi),min(oo["ell"][1],Fhi/Glo));assert ell[0]<=ell[1]
  # UV/G positive. Use exact V=B/A−A/Z and conditional shared Gram.
  Vlo=max(F(0),Blo/Ah-Ah/Zl);Vhi=max(F(0),Bhi/Al-Al/Zh)
  if Zl**2>=Glo:Vshared=Uhi*Bhi/(Zl**2+Glo)-Zl/Uhi-Glo/(Uhi*Zl)
  else:Vshared=Uhi*Bhi/(Zl**2+Glo)-Zl/Uhi-Glo/(Uhi*Zh)
  assert Vshared>=0;Vhi=min(Vhi,Vshared)
  C=(Ulo*Vlo/Ghi,Uhi*Vhi/Glo)
  Ncap=q["Uinf"]*root(Zh)[1]
  VPCap=up(Ncap*Vhi*root(Uhi/Glo)[1])
  VP=inter(mul(C,Pi),(-VPCap,VPCap))
  # Signed C_N and signed VP retained. The common P expression is also
  # evaluated before splitting, and the equivalent intervals intersected.
  CNA=subiv(div(Gi,(Al,Ah)),div(Pi,(Zl,Zh)))
  Svp=subiv(CNA,VP)
  coef=addiv((1/Zh,1/Zl),C)
  Sshared=subiv(div(Gi,(Al,Ah)),mul(coef,Pi))
  Sfull=div(subiv(Gi,mul(ell,Pi)),(Al,Ah))
  J=inter(inter(inter(prior,Svp),Sshared),Sfull)
  QI=inter(tuple(oo["Gram_numerator"]),mul(mul((Glo,Ghi),(Al,Ah)),J))
  if exactQ is not None:
   QI=inter(QI,exactQ);J=inter(J,div(QI,mul((Glo,Ghi),(Al,Ah))))
  row["gates"][key]=dict(Omega=omega,prior_J_over_A=prior,J_over_A=J,Gram_numerator=QI,VP_signed=VP,VP_cap=VPCap,C_N=CNA,VP_split=Svp,VP_shared=Sshared,F_full=Sfull,UV_over_G=C,sign="positive" if J[0]>0 else "negative" if J[1]<0 else "undecided")
  lo,hi=J;plo,phi=prior
  if omega!="active":lo=min(lo,F(0));hi=max(hi,F(0));plo=min(plo,F(0));phi=max(phi,F(0))
  wt=div((lo,hi),(Xl,Xh));pwt=div((plo,phi),(Xl,Xh));T=totals[key]
  T["lo"]+=dt*lo;T["hi"]+=dt*hi;T["weighted_lo"]+=dt*wt[0];T["weighted_hi"]+=dt*wt[1];T["prior_weighted_lo"]+=dt*pwt[0];T["prior_weighted_hi"]+=dt*pwt[1]
  T["VP_only_weighted_cap"]+=dt*VPCap/Xl
 rows.append(row)
out=dict(scope="Exact signed separate VP, shared P and full F alternatives; degree2 initial center subpolynomial recovered from exact original data and certified higher coefficient remainder, no PDE evolution replay; periodic only",totals=totals,slabs=rows,initial_polynomial=dict(coeff_modes=[len(x[1]) for x in a],mom=mom,P=P,GA=GA,Gram_numerator=Qp),improved={str(k):sum(r["gates"][str(k)].get("prior_J_over_A")!=r["gates"][str(k)]["J_over_A"] for r in rows) for k in (F(1,2),F(1))},signs={str(k):{sg:sum(r["gates"][str(k)].get("sign")==sg for r in rows) for sg in ("negative","positive","undecided")} for k in (F(1,2),F(1))},K_active={str(k):sum(r["gates"][str(k)].get("Omega")=="active" for r in rows) for k in (F(1,2),F(1))},K_inactive={str(k):sum(r["gates"][str(k)].get("Omega")=="inactive" for r in rows) for k in (F(1,2),F(1))},positive_prefix_integral={str(k):{"unweighted_lo":sum((r["end"]-r["start"])*r["gates"][str(k)]["J_over_A"][0] for r in rows if r["segment"]==0 and r["gates"][str(k)]["Omega"]=="active"),"weighted_lo":sum((r["end"]-r["start"])*r["gates"][str(k)]["J_over_A"][0]*gate["Z0"]/r["actual_M"][1] for r in rows if r["segment"]==0 and r["gates"][str(k)]["Omega"]=="active"),"unweighted_hi":sum((r["end"]-r["start"])*r["gates"][str(k)]["J_over_A"][1] for r in rows if r["segment"]==0 and r["gates"][str(k)]["Omega"]!="inactive"),"weighted_hi":sum((r["end"]-r["start"])*r["gates"][str(k)]["J_over_A"][1]*gate["Z0"]/r["actual_M"][0] for r in rows if r["segment"]==0 and r["gates"][str(k)]["Omega"]!="inactive")} for k in (F(1,2),F(1))},sign_intervals={str(k):[[r["start"],r["end"],r["gates"][str(k)]["sign"]] for r in rows if r["gates"][str(k)].get("sign") in ("positive","negative")] for k in (F(1,2),F(1))})
Path("p4_signed_VP_common_source.json").write_text(json.dumps(encode(out),indent=2));print("P4_SIGNED_VP_COMMON_SOURCE_SUMMARY",json.dumps(encode({k:v for k,v in out.items() if k not in ("slabs","initial_polynomial")})),flush=True)
