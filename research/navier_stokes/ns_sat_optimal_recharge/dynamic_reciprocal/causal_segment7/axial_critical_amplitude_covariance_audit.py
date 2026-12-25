"""Independent exact covariance-polynomial audit and actual fixed-cap axial weighted ranking from immutable native catalog."""
from fractions import Fraction as F
import json,pathlib,sys
def trim(a):
 a=list(a)
 while len(a)>1 and a[-1]==0:a.pop()
 return a
def add(*a):return [sum(x[i] if i<len(x) else 0 for x in a) for i in range(max(map(len,a)))]
def mul(a,b):
 z=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):z[i+j]+=x*y
 return trim(z)
def scale(a,c):return [x*c for x in a]
def poly(x,k):return [F(v) for v in x[k]['poly']]
def at(x,n):
 s=sum((-1)**i*x**(2*i+1)/F(2*i+1) for i in range(n));t=s+(-1)**n*x**(2*n+1)/F(2*n+1)
 return min(s,t),max(s,t)
a,b=at(F(1,5),40);c,d=at(F(1,239),20);inv=(1/(16*b-4*c),1/(16*a-4*d))
def itv(p):
 s=[(min(v*inv[0]**i,v*inv[1]**i),max(v*inv[0]**i,v*inv[1]**i)) for i,v in enumerate(p)]
 return sum(a for a,b in s),sum(b for a,b in s)
def sign(p):
 lo,hi=itv(p);return 1 if lo>0 else -1 if hi<0 else 0 if all(v==0 for v in p) else None
def pack(p):return dict(poly=[str(x) for x in p],exact=[str(x) for x in itv(p)],preview=[float(x) for x in itv(p)],sign=sign(p))
def ratio(p,d):
 x=itv(p);y=itv(d)
 if y[0]<=0:return None
 z=[a/b for a in x for b in y]
 return dict(exact=[str(min(z)),str(max(z))],preview=[float(min(z)),float(max(z))])
rows=json.loads(pathlib.Path(sys.argv[1]).read_text());out=[];checks=0
for r in rows:
 P=lambda k:poly(r,k)
 assert trim(add(P('bC'),P('minus_Vark'),P('half_mu21'),P('Cov_kB'),P('Cov_sDtk')))==trim(P('Cprime'));checks+=1
 assert trim(add(P('Cov_sKt_inviscid'),P('Cov_sKt_visc'),P('Cov_sAdvk')))==trim(P('Cov_sDtk'));checks+=1
 assert trim(add(P('minus_Vark'),P('half_mu21')))==trim(add(scale(P('variance_square'),-1),scale(P('variance_center_square'),F(1,16))));checks+=1
 for k in ['C','Cprime','bC','minus_Vark','half_mu21','Cov_kB','Cov_sDtk','netprime','bprime']:
  assert sign(P(k))==r[k]['sign'];checks+=1
 b,c,e,f=r['abc'];h=r['h'];U=F(4+c+f+h);V=F(4+b+e);q=U-V;assert 0<U<V and q==F(r['q']);checks+=1
 cap=lambda s:s**3/(s+1)
 Ce=(cap(U)-cap(V))/q;assert Ce>0
 lam=[F(0),F(0),-26*Ce*q];assert sign(lam)==1;checks+=1
 bb=P('b');bb2=mul(bb,bb);bb3=mul(bb2,bb);Q=P('Qneg');Vb=P('b_visc');C=P('C')
 negabs=scale(Vb,-1) if sign(Vb)==-1 else Vb
 weighted=mul(lam,C);bQ=mul(bb,Q);bnu=mul(bb,negabs)
 out.append(dict(abc=r['abc'],h=h,nu=r['nu'],H=r['H'],family=r['family'],U=str(U),V=str(V),Ce=str(Ce),Lambda=pack(lam),C=pack(C),Cprime=pack(P('Cprime')),signed_Cprime={k:r[k] for k in ['bC','minus_Vark','half_mu21','Cov_kB','Cov_sDtk','Cov_sKt_inviscid','Cov_sKt_visc','Cov_sAdvk']},Xiprime=pack(P('netprime')),bprime=pack(P('bprime')),weighted_C=pack(weighted),b2=pack(bb2),Qneg=pack(Q),axial_visc=pack(Vb),weighted_b3=pack(mul(lam,bb3)),weighted_bQneg=pack(mul(lam,bQ)),weighted_b_abs_visc=pack(mul(lam,bnu)),
     C_over_b3=ratio(C,bb3),C_over_bQneg=ratio(C,bQ),C_over_b_abs_visc=ratio(C,bnu),a_positive_aPrime_positive=r['a']['sign']==1 and r['a_prime']['sign']==1))
assert len(rows)==59
def rank(rr,key):
 return sorted(rr,key=lambda r:F(r[key]['exact'][0]),reverse=True)
pos=[r for r in out if r['C']['sign']==1 and r['Cprime']['sign']==1 and r['Xiprime']['sign']==1 and r['bprime']['sign']==1]
for r in out:
 if r['a_positive_aPrime_positive'] or r in pos or r['C']['sign']==1 and r['Cprime']['sign']==1:print('WEIGHT_ROW',json.dumps(r),flush=True)
for k in ['weighted_C','C_over_b3','C_over_bQneg','C_over_b_abs_visc']:
 for label,rr in [('all59',out),('joint_positive',pos)]:
  rr=[x for x in rr if x[k] is not None];print('RANK',json.dumps(dict(group=label,key=k,top=rank(rr,k)[:3])),flush=True)
print('CHECKS',checks,flush=True)
pathlib.Path(sys.argv[2]).write_text(json.dumps(dict(checks=checks,rows=out),indent=2))
