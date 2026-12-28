#!/usr/bin/env python3
"""Second independent V3 evaluation: A via exact double periodic IBP
4∫Δd log(r/eps), B via -4∫∇d·∇ρ/r. Direct A/B plan already abstained.
Strict budget unchanged; weaker analytical bounds may only certify signs, never strict PASS."""
from NEMESIS_V3_exact_mismatch_closure import *
from NEMESIS_nonfft_shifted_Euler_interval import ilog
def axis_log(rho,ld,nB,j):
 rr=group(rho,j);aa=group(ld,j);bb=group(nB,j);kr=maxk(rho,j);kmax=max(kr,maxk(ld,j),maxk(nB,j),1)
 nmin=max(1,maxk(ld,j)+1,maxk(nB,j)+1)
 if not kr:return [dict(exact_poly=True,nmin=nmin,eta=Q(0),kappa=Q(1),margin=Q(0),C=[Q(0)]*3)]
 hi=min(Q(1,kr),Q(8,kmax));out=[]
 for kap in map(Q,('1/32','1/16','1/8','1/4','1/2','3/4')):
  target=(1-kap)*EPS;lo=Q(0);h=hi
  def margin(e):return sum((v*coshm1_upper(e*k) for k,v in rr.items()),Q(0))
  for _ in range(19):
   mid=(lo+h)/2
   if margin(mid)<=target:lo=mid
   else:h=mid
  if not lo:continue
  R=sum((v*exp_upper(lo*k) for k,v in rr.items()),Q(0))
  # Re(r/eps)>=kap; modulus <=(R+eps)/eps, arg absolute <= π/2<2.
  def log2ceil(x):
   n=0
   while x>1:x/=2;n+=1
   return n
  bl=Q(2+max(log2ceil(1/kap),log2ceil((R+EPS)/EPS)))
  MA=4*sum((v*exp_upper(lo*k) for k,v in aa.items()),Q(0))*bl
  MB=4*sum((v*exp_upper(lo*k) for k,v in bb.items()),Q(0))/(kap*EPS)
  assert margin(lo)<=target
  out.append(dict(exact_poly=False,nmin=nmin,eta=lo,kappa=kap,margin=margin(lo),C=[2*MA,2*MB,Q(0)]))
 return out
def strip_log(rho,ld,nB,budget,opts0):
 import NEMESIS_anisotropic_exact_strip_remaining255 as s
 s.TOL=budget;opts,ns,prod=choose(opts0);e=total_cost(opts,ns);assert max(e)<=budget
 return ns,e,prod,[dict(eta=str(o['eta']),kappa=str(o['kappa']),margin_exact=str(o['margin']),nmin=o['nmin'],C_exact=[str(x) for x in o['C']]) for o in opts]
def cheb_log(rho,ld,dr,gd,nB,budget):
 ss=sum((sqrt_up(cabs2(v)) for k,v in rho.items() if k!=ORG),Q(0));R=1+ss;L=max(Q(0),1-ss);a=EPS+(L+R)/2;b=(R-L)/2
 z=((EPS+L)*(EPS+R));n=math.isqrt((z.numerator<<128)//z.denominator);S=Q(n,1<<64);assert S>0
 q=b/(a+S);q=Q((q.numerator*(1<<24)+q.denominator-1)//q.denominator,1<<24);assert 0<=q<1
 c1=sqrt_up(norm2(ld));c3=sqrt_up(sum(norm2(x) for x in gd)*sum(norm2(x) for x in dr))
 def E(m):
  n=m+1;T0=q**n/(1-q);dl=2*T0/n;d1=2*T0/S
  return [8*c1*dl,8*c3*d1]
 hi=2048;lo=-1
 if max(E(hi))>budget:return None
 while hi-lo>1:
  mid=(lo+hi)//2
  if max(E(mid))<=budget:hi=mid
  else:lo=mid
 m=hi
 ns=[1+max(maxk(rho,j)*m+max(maxk(ld,j),maxk(nB,j)),2*max(maxk(x,j) for x in [ld,*dr,*gd]),maxk(nB,j)) for j in range(3)]
 return ns,E(m),math.prod(ns),dict(m=m,R=str(R),L=str(L),Slo=str(S),qhi=str(q),C1=str(c1),C3=str(c3))
def eval_log_mesh(w,Z,ns,shift):
 Nx,Ny,Nz=ns;tabs=[trig_table(n) for n in ns];total=[I(0),I(0)]
 akeys=[(0,0,0)]+[tuple(int(i==j) for i in range(3)) for j in range(3)]+list(dict.fromkeys(tuple(int(i==j)+int(i==l) for i in range(3)) for j in range(3) for l in range(3)))
 # "lapgrad" contracted third derivative of ω, via exact mode symbol.
 ak=akeys+['lg'+str(j) for j in range(3)]
 def der(v,k,alpha):
  if isinstance(alpha,str):
   z=ci(v,k[int(alpha[-1])]);m=-sum(x*x for x in k);return(z[0]*m,z[1]*m)
  for j,n in enumerate(alpha):
   for _ in range(n):v=ci(v,k[j])
  return v
 def key(j,l=None):return tuple(int(i==j)+(int(i==l) if l is not None else 0) for i in range(3))
 keys=[k for k in w if k>tuple(-i for i in k)];assert ORG not in w
 yz={k:cprod(reshape(lookup(tabs[1],Ny,k[1],shift,0,Ny),(Ny,1)),reshape(lookup(tabs[2],Nz,k[2],shift,0,Nz),(1,Nz))) for k in keys}
 for start in range(0,Nx,4):
  stop=min(start+4,Nx);sh=(stop-start,Ny,Nz);val={a:[I(np.zeros(sh)) for _ in range(3)] for a in ak}
  for k in keys:
   co,si=cprod(reshape(lookup(tabs[0],Nx,k[0],shift,start,stop),(stop-start,1,1)),reshape(yz[k],(1,Ny,Nz)))
   for a in ak:
    for i,v in enumerate(w[k]):
     re,im=der(v,k,a)
     if re:val[a][i]=val[a][i]+2*I.rat(re)*co
     if im:val[a][i]=val[a][i]-2*I.rat(im)*si
  om=val[ORG];dw=[val[key(j)] for j in range(3)];hw=[[val[key(j,l)] for l in range(3)] for j in range(3)]
  rho=sqnorm(om)/Z;r=rho+EPS
  dr=[2*dot(om,x)/Z for x in dw];gd=[2*isum(dot(dw[j],hw[j][l]) for j in range(3))/Z for l in range(3)]
  lapd=2*(isum(sqnorm(hw[j][l]) for j in range(3) for l in range(3))+isum(dot(dw[j],val['lg'+str(j)]) for j in range(3)))/Z
  vA=4*lapd*ilog(r/EPS);vB=-4*dot(gd,dr)/r
  total=[total[0]+pairwise(vA),total[1]+pairwise(vB)]
  del val;gc.collect()
  if start%32==0:print('V3_LOG_PROGRESS',shift,start,flush=True)
 return [x/Q(math.prod(ns)) for x in total]
def main():
 ap=argparse.ArgumentParser();ap.add_argument('fixture');ap.add_argument('which',choices=IDS);ap.add_argument('out');ap.add_argument('--plan-only',action='store_true');ap.add_argument('--extended-sign-diagnostic',action='store_true');a=ap.parse_args()
 f=next(x for x in json.load(open(a.fixture))['fields'] if x['id']==a.which);assert f['field_sha']==IDS[a.which]
 u,w,U,Z,A,P=exact_setup(f);rho,d,dr,gd,lapr,dr2,t1,t2,t3,nA,nB=polys(w,Z,A);ld=add(*(D(gd[j],j) for j in range(3)));assert mean(ld)==0
 opts0=[axis_log(rho,ld,nB,j) for j in range(3)]
 plans=[];selected=None
 for budget in [STRICT,Q(1,1000),Q(1,10),Q(1),Q(16)]+([Q(64),Q(128),Q(256)] if a.extended_sign_diagnostic else []):
  options=[];ch=cheb_log(rho,ld,dr,gd,nB,budget)
  if ch:options.append(('moment_cheb_log',ch))
  st=strip_log(rho,ld,nB,budget,opts0);options.append(('combined_numerator_log_strip',st))
  for method,(ns,e,prod,details) in options:
   rec=dict(method=method,budget=str(budget),dims=list(ns),product=prod,errors=[str(x) for x in e[:2]],error_preview=[float(x) for x in e[:2]],cap_feasible=prod<=CAP,details=details);plans.append(rec)
  feasible=[p for p in plans if p['budget']==str(budget) and p['cap_feasible']]
  if feasible:selected=min(feasible,key=lambda p:p['product']);break
 out=dict(id=a.which,field_sha=f['field_sha'],physical=dict(U=str(U),Z=str(Z),A=str(A),P=str(P)),exact_moments=dict(lapd2=str(norm2(ld)),dr2=str(sum(norm2(x) for x in dr)),gd2=str(sum(norm2(x) for x in gd)),rho_support=len(rho),d_support=len(d),lapd_support=len(ld),B_numerator_support=len(nB)),plans=plans,selected=selected,rows=[],scope='Exact periodic double-IBP A_log=4 mean Δd log(r/eps); B original first-IBP. Direct A/B prior abstention preserved. Conditional outward IEEE; ν² after unscaled.')
 json.dump(out,open(a.out,'w'),sort_keys=True);print('V3_LOG_PLAN',json.dumps(dict(id=a.which,selected=selected,plans=[{k:v for k,v in p.items() if k not in ('details','errors')} for p in plans])),flush=True)
 if a.plan_only or selected is None:return
 ns=selected['dims'];es=list(map(Q,selected['errors']));assert math.prod(ns)<=CAP
 for shift in [0,1]:
  vals=eval_log_mesh(w,Z,ns,shift);ints=[v.widen(e) for v,e in zip(vals,es)];row=dict(shift=shift,unscaled_arithmetic=[x.scalar() for x in vals],analytic_error_exact=[str(x) for x in es],unscaled_continuum=[x.scalar() for x in ints],ladder=[])
  for nu in map(Q,('1/100','1/10000','1/1000000','1/100000000','0')):
   pp=[nu*nu*x for x in ints] if nu else [I(0),I(0)];diff=pp[0]-pp[1] if nu else I(0)
   ok=max(abs(Q.from_float(float(diff.l))),abs(Q.from_float(float(diff.h))))<=Q(1,10**10)
   row['ladder'].append(dict(nu=str(nu),continuum=[x.scalar() for x in pp],difference=diff.scalar(),abs_1e10_guard=bool(ok),sign=[('positive' if x.l>0 else 'negative' if x.h<0 else 'exact_zero' if not nu else 'unresolved') for x in pp],strict_plan=selected['budget']==str(STRICT)))
  out['rows'].append(row);json.dump(out,open(a.out,'w'),sort_keys=True);print('V3_LOG_ACTUAL',json.dumps(row),flush=True)
 strict=selected['budget']==str(STRICT) and all(x['abs_1e10_guard'] for r in out['rows'] for x in r['ladder'])
 out['status']='PASS_CONDITIONAL_IEEE_V3_LOG_AND_B' if strict else 'ABSTAIN_STRICT_V3_LOG_DIAGNOSTIC_ONLY'
 json.dump(out,open(a.out,'w'),sort_keys=True);print('V3_LOG_FINAL',a.which,out['status'],flush=True)
if __name__=='__main__':main()
