"""Exact rational full NS/Poisson t=0 jets and outward interval nonaxial pressure curvature.
Parameter derivative computed analytically (full tangent), not temporal or parameter finite differences.
Finite native CORE panel only; no claim about later event or cumulative R_rem.
"""
from axial_pressure_covariance_core import *
from math import isqrt
# Outward interval arithmetic with exact rational endpoints and fixed decimal enclosure.
S=10**36
def fl(x):return F(x.numerator*S//x.denominator,S)
def ce(x):return -fl(-x)
class IV:
 def __init__(self,a,b=None):
  if isinstance(a,IV):self.a,self.b=a.a,a.b;return
  self.a=fl(F(a));self.b=ce(F(a if b is None else b));assert self.a<=self.b
 def __add__(self,o):
  o=IV(o);return IV(self.a+o.a,self.b+o.b)
 __radd__=__add__
 def __neg__(self):return IV(-self.b,-self.a)
 def __sub__(self,o):return self+-IV(o)
 def __rsub__(self,o):return IV(o)+-self
 def __mul__(self,o):
  o=IV(o);p=[a*b for a in (self.a,self.b) for b in (o.a,o.b)];return IV(min(p),max(p))
 __rmul__=__mul__
 def __truediv__(self,o):
  o=IV(o);assert o.a*o.b>0;return self*IV(1/o.b,1/o.a)
 def sqroot(self):
  assert self.a>0
  l=isqrt(self.a.numerator*S*S//self.a.denominator)
  h=isqrt((self.b.numerator*S*S+self.b.denominator-1)//self.b.denominator)+1
  assert F(l,S)**2<=self.a and F(h,S)**2>=self.b
  return IV(F(l,S),F(h,S))
 def abslo(self):return min(abs(self.a),abs(self.b)) if self.a*self.b>0 else F(0)
 def abshi(self):return max(abs(self.a),abs(self.b))
 def sign(self):return 1 if self.a>0 else -1 if self.b<0 else 0 if self.a==self.b==0 else None
 def out(self):return dict(bounds=[str(self.a),str(self.b)],preview=[float(self.a),float(self.b)],sign=self.sign())
class D:
 def __init__(self,a,b=0):
  if isinstance(a,D):self.v,self.d=a.v,a.d;return
  self.v,self.d=IV(a),IV(b)
 def __add__(self,o):
  o=D(o);return D(self.v+o.v,self.d+o.d)
 __radd__=__add__
 def __neg__(self):return D(-self.v,-self.d)
 def __sub__(self,o):return self+-D(o)
 def __rsub__(self,o):return D(o)+-self
 def __mul__(self,o):
  o=D(o);return D(self.v*o.v,self.d*o.v+self.v*o.d)
 __rmul__=__mul__
 def __truediv__(self,o):
  o=D(o);return D(self.v/o.v,(self.d*o.v-self.v*o.d)/(o.v*o.v))
 def sqroot(self):
  r=self.v.sqroot();return D(r,self.d/(2*r))
class J:
 def __init__(self,a,b=0,c=0):
  if isinstance(a,J):self.x=a.x;return
  self.x=[D(a),D(b),D(c)]
 def __add__(self,o):
  o=J(o);return J(*(a+b for a,b in zip(self.x,o.x)))
 __radd__=__add__
 def __neg__(self):return J(*[-x for x in self.x])
 def __sub__(self,o):return self+-J(o)
 def __rsub__(self,o):return J(o)+-self
 def __mul__(self,o):
  o=J(o);a,b,c=self.x;d,e,f=o.x;return J(a*d,a*e+b*d,a*f+b*e+c*d)
 __rmul__=__mul__
 def __truediv__(self,o):
  o=J(o);a,b,c=self.x;d,e,f=o.x;q0=a/d;q1=(b-e*q0)/d;q2=(c-f*q0-e*q1)/d;return J(q0,q1,q2)
 def sqroot(self):
  a,b,c=self.x;q0=a.sqroot();q1=b/(2*q0);q2=(c-q1*q1)/(2*q0);return J(q0,q1,q2)
def va(a,b):return [x+y for x,y in zip(a,b)]
def vs(a,b):return [x-y for x,y in zip(a,b)]
def vm(a,b):return [x*b for x in a]
def vd(a,b):return sum(x*y for x,y in zip(a,b))
def matv(A,v):return [vd(r,v) for r in A]
def tensorv(A,v,w):return [sum(A[i][j][k]*v[j]*w[k] for j in range(3) for k in range(3)) for i in range(3)]
def cpower(z,k):
 if k<0:return cpower((z[0],-z[1]),-k)
 v=(F(1),F(0))
 while k:
  if k&1:v=mul(v,z)
  z=mul(z,z);k//=2
 return v
def atan(x,n=45):
 if x<0:a,b=atan(-x,n);return -b,-a
 s=sum((-1)**i*x**(2*i+1)/F(2*i+1) for i in range(n));t=s+(-1)**n*x**(2*n+1)/F(2*n+1)
 return min(s,t),max(s,t)
pa,pb=atan(F(1,5));pc,pd=atan(F(1,239),25);PI=IV(16*pa-4*pd,16*pb-4*pc)
def wave(k,a,phase):
 assert sum(x*y for x,y in zip(k,a))==0 and sum(abs(x) for x in a)==1
 c=(F(1,2),F(0)) if phase=='cos' else (F(0),F(-1,2))
 return {tuple(k):tuple(scl(c,x) for x in a),tuple(-x for x in k):tuple(scl((c[0],-c[1]),x) for x in a)}
def times(A,c):return {k:tuple(scl(v,c) for v in U) for k,U in A.items() if c}
def vadd(*aa):
 r={}
 for x in aa:r=plus(r,x)
 return r
def nder(A,B):return vadd(conv(A,B),conv(B,A))
def ns_jet(u,nu,w=None):
 N0=conv(u,u);p0=pressure(N0);u1=vadd(projected(N0),times(lap(u),nu))
 N1=nder(u1,u);p1=pressure(N1);u2=vadd(projected(N1),times(lap(u1),nu))
 N2=vadd(nder(u2,u),times(conv(u1,u1),2));p2=pressure(N2)
 # full unprojected pressure Poisson from gradient products independently checked.
 direct={}
 for k,U in u.items():
  for l,V in u.items():
   j=tuple(a+b for a,b in zip(k,l));direct[j]=add(direct.get(j,Z),scl(mul(dot(k,V),dot(l,U)),-1))
 assert direct[(0,0,0)]==Z
 assert {k:scl(v,F(1,sum(x*x for x in k))) for k,v in direct.items() if any(k) and v!=Z}==p0
 base=(u,u1,u2,p0,p1,p2)
 if w is None:return base,(None,)*6
 W0=nder(w,u);wp0=pressure(W0);w1=vadd(projected(W0),times(lap(w),nu))
 W1=vadd(nder(w1,u),nder(u1,w));wp1=pressure(W1);w2=vadd(projected(W1),times(lap(w1),nu))
 W2=vadd(nder(w2,u),nder(u2,w),times(nder(u1,w1),2));wp2=pressure(W2)
 return base,(w,w1,w2,wp0,wp1,wp2)
def evaluate(A,Ad,ph,eta,orders,scalar=False):
 orders=list(set(tuple(sorted(o)) for o in orders))
 more=set(orders)
 for o in orders:
  for i,t in enumerate(eta):
   if t:more.add(tuple(sorted(o+(i,))))
 def eval_all(M,oo):
  width=1 if scalar else 3;res={o:[Z]*width for o in oo}
  for k,v in M.items():
   phase=(F(1),F(0))
   for j in range(3):phase=mul(phase,cpower(ph[j],k[j]))
   vv=[v] if scalar else v
   value=[mul(z,phase) for z in vv]
   for o in oo:
    fac=(F(1),F(0))
    for j in o:fac=mul(fac,scl(I,k[j]))
    if fac!=Z:res[o]=[add(a,mul(z,fac)) for a,z in zip(res[o],value)]
  assert all(z[1]==0 for val in res.values() for z in val)
  return {o:[z[0] for z in val] for o,val in res.items()}
 eu=eval_all(A,more);ed=eval_all(Ad or {},orders)
 result={}
 for o in orders:
  z=[D(v,d+sum(eta[i]*eu[tuple(sorted(o+(i,)))][j] for i in range(3) if eta[i])) for j,(v,d) in enumerate(zip(eu[o],ed[o]))]
  result[o]=z[0] if scalar else z
 return result
def endpoint(base,tan,ph,eta,nu):
 u,u1,u2,p,p1,p2=base;w,w1,w2,wp,wp1,wp2=tan
 uv=evaluate(u,w,ph,eta,[(),(0,),(1,),(2,)])
 a=uv[()]
 # derivative of velocity with actual material path, not Eulerian.
 lapu=evaluate(lap(u),None if w is None else lap(w),ph,eta,[(),(0,),(1,),(2,)])
 laput=evaluate(lap(u1),None if w1 is None else lap(w1),ph,eta,[()])[()]
 I3=range(3);oo=[(i,) for i in I3];oo2=[(i,j) for i in I3 for j in I3];oo3=[(i,j,k) for i in I3 for j in I3 for k in I3]
 ep=evaluate(p,wp,ph,eta,oo+oo2+oo3,True);ept=evaluate(p1,wp1,ph,eta,oo+oo2,True);eptt=evaluate(p2,wp2,ph,eta,oo,True)
 gp=[ep[(i,)] for i in I3];K=[[ep[tuple(sorted((i,j)))] for j in I3] for i in I3];K3=[[[ep[tuple(sorted((i,j,k)))] for k in I3] for j in I3] for i in I3]
 gpt=[ept[(i,)] for i in I3];Kt=[[ept[tuple(sorted((i,j)))] for j in I3] for i in I3];gptt=[eptt[(i,)] for i in I3]
 ap=vm(gp,-1);acc=va(ap,vm(lapu[()],nu));euler=evaluate(u1,w1,ph,eta,[()])[()];mat=va(euler,[sum(a[j]*uv[(j,)][i] for j in I3) for i in I3]);assert all(x.v.a<=y.v.b and y.v.a<=x.v.b and x.d.a<=y.d.b and y.d.a<=x.d.b for x,y in zip(mat,acc));ap1=vm(va(gpt,matv(K,a)),-1)
 ap2=vm(va(va(gptt,vm(matv(Kt,a),2)),va(tensorv(K3,a,a),matv(K,acc))),-1)
 acc1=va(ap1,vm(va(laput,[sum(a[j]*lapu[(j,)][i] for j in I3) for i in I3]),nu))
 return a,acc,acc1,ap,ap1,ap2
def jetv(x,x1,x2):return [J(a,b,c/2) for a,b,c in zip(x,x1,x2)]
def hjet(U):
 r=vd(U,U).sqroot();m=r*r/(r+1);return vm(U,m)
def dhjet(U,A):
 r=vd(U,U).sqroot();m=r*r/(r+1);mp=1-J(1)/((r+1)*(r+1));return va(vm(A,m),vm(U,mp*vd(U,A)/r))
def Ljet(n,v):return va(vm(v,F(1,4)),vm(n,3*vd(n,v)))
def outpair(z):return {'value':z.v.out(),'tangent':z.d.out()}
def audit(u,w,eps,shift,derivative=False):
 # derivative evaluated at epsilon=0; finite perturbation evaluated exactly at epsilon, not a difference approximation to derivative.
 base0=vadd(u,times(w,eps));nu=F(1,1000)
 assert all(dot(k,v)==Z for k,v in base0.items())
 for k,v in base0.items():assert base0[tuple(-x for x in k)]==tuple((z[0],-z[1]) for z in v)
 b,t=ns_jet(base0,nu,w if derivative else None)
 phY=[(F(1),F(0))]*3
 c=(1-eps*eps)/(1+eps*eps) if shift else F(1);ss=2*eps/(1+eps*eps) if shift else F(0);assert c*c+ss*ss==1
 phX=[I,(c,ss),(F(1),F(0))]
 eta=[F(0),F(2) if derivative and shift else F(0),F(0)]
 X=endpoint(b,t,phX,eta,nu);Y=endpoint(b,t,phY,[F(0)]*3,nu)
 U=jetv(*X[:3]);V=jetv(*Y[:3]);apU=jetv(*X[3:]);apV=jetv(*Y[3:])
 # Position time jet r=(X−Y)+(U−V)t+0.5(a_X−a_Y)t²
 la,lb=atan(eps,30) if shift else (F(0),F(0));r0=[D(PI/2),D(IV(2*la,2*lb),eta[1]),D(0)]
 r1=vs(X[0],Y[0]);r2=vs(X[1],Y[1]);r=jetv(r0,r1,r2);rho=vd(r,r).sqroot();n=[v/rho for v in r];d=vs(U,V);e=vs(hjet(U),hjet(V));Fp=vs(apU,apV);Ap=vs(dhjet(U,apU),dhjet(V,apV))
 f=vd(Ap,Ljet(n,d))+vd(e,Ljet(n,Fp))
 # independently expand exact signed triple product; isolate L′ and L″ contributions to f″.
 L=[[J(F(1,4) if i==j else 0)+3*n[i]*n[j] for j in range(3)] for i in range(3)]
 rot=D(0);nonrot=D(0)
 for A,V0 in ((Ap,d),(e,Fp)):
  for l in range(3):
   for j in range(3-l):
    k=2-l-j
    z=sum(A[ii].x[l]*L[ii][jj].x[j]*V0[jj].x[k]*2 for ii in range(3) for jj in range(3))
    if j:rot=rot+z
    else:nonrot=nonrot+z
 total=rot+nonrot;pp=2*f.x[2]
 assert total.v.a<=pp.v.b and pp.v.a<=total.v.b and total.d.a<=pp.d.b and pp.d.a<=total.d.b
 # Actual global H, full unforced pressure projection.
 N0=conv(base0,base0);P=sum(sum(t*t for t in k)*normdot(U,get(N0,k)) for k,U in base0.items());A2=sum(sum(t*t for t in k)**2*normdot(U,U) for k,U in base0.items())
 return {'H':str(P-nu*A2),'raw_f':outpair(f.x[0]),'raw_fprime':outpair(f.x[1]),'raw_fpp':outpair(pp),'fpp_rotation':outpair(rot),'fpp_nonrotation':outpair(nonrot),'nprime2':outpair(sum(n0.x[1]*n0.x[1] for n0 in n)),'rho':rho.x[0].v.out(),'mode_counts':[len(x) for x in b]}
# Finite directions with unit coefficient component L1 amplitude; pure pair shift separate.
DIR=[
 ('odd-y-cos-x',wave((1,0,0),(F(0),F(1),F(0)),'cos'),False,'odd-y'),
 ('odd-z-sin-x',wave((1,0,0),(F(0),F(0),F(1)),'sin'),False,'odd-z'),
 ('odd-y-sin-y',wave((0,1,0),(F(1),F(0),F(0)),'sin'),False,'odd-y'),
 ('mixed-xy',wave((1,1,0),(F(1,2),F(-1,2),F(0)),'cos'),False,'mixed'),
 ('mixed-yz',wave((0,1,1),(F(0),F(1,2),F(-1,2)),'sin'),False,'mixed'),
 ('mixed-xz',wave((1,0,1),(F(1,2),F(0),F(-1,2)),'cos'),False,'mixed'),
 ('mixed-2xy',wave((2,1,0),(F(1,3),F(-2,3),F(0)),'cos'),False,'mixed'),
 ('pair-only',{},True,'odd-y'),
 ('odd-y-with-pair',wave((1,0,0),(F(0),F(1),F(0)),'cos'),True,'odd-y'),
 ('mixed-xy-with-pair',wave((1,1,0),(F(1,2),F(-1,2),F(0)),'cos'),True,'mixed')]
def iv(x):return IV(F(x['bounds'][0]),F(x['bounds'][1]))
def record(u,direction,eps,base):
 name,w,shift,sym=direction;r=audit(u,w,eps,shift,False)
 r.update(direction=name,eps=str(eps),symmetry=sym,shift=shift)
 delta=iv(r['raw_fpp']['value'])-iv(base['raw_fpp']['value']);r['delta_fpp']=delta.out();r['change_per_abs_epsilon']=(delta/abs(eps)).out()
 return r
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--out',required=True);ap.add_argument('--direction');ap.add_argument('--panel-only',action='store_true');ap.add_argument('--aggregate');a=ap.parse_args();out=pathlib.Path(a.out);out.mkdir(parents=True,exist_ok=True)
 u=field((-1,-1,-1,-1),-1);base=audit(u,{},F(0),False);assert F(base['H'])==F(7781,16000)
 b0=iv(base['raw_f']['value']);assert b0.a<=F(533,72)<=b0.b
 (out/'base.json').write_text(json.dumps(base,indent=2));print('BASE',json.dumps(base),flush=True)
 tang=[];rows=[]
 if a.aggregate:
  for p0 in sorted(pathlib.Path(a.aggregate).rglob('panel.json')):
   rows.extend(json.loads(p0.read_text()));tang.extend(json.loads(p0.with_name('tangents.json').read_text()));assert json.loads(p0.with_name('base.json').read_text())==base
  assert len(rows)==len(DIR)*6 and len(tang)==len(DIR)
 for direction in ([] if a.aggregate else DIR):
  if a.direction and direction[0] not in a.direction.split(','):continue
  name,w,shift,sym=direction
  r=audit(u,w,F(0),shift,True);r.update(direction=name,symmetry=sym,shift=shift)
  if sym.startswith('odd'):assert iv(r['raw_fpp']['tangent']).a<=0<=iv(r['raw_fpp']['tangent']).b
  tang.append(r);print('TANGENT',json.dumps(r),flush=True)
  for eps in (F(1,100),F(-1,100),F(1,10000),F(-1,10000),F(1,1000000),F(-1,1000000)):
   row=record(u,direction,eps,base);rows.append(row);print('ROW',json.dumps(row),flush=True)
  if sym.startswith('odd'):
   for x,y in zip(rows[-6::2],rows[-5::2]):
    xx=iv(x['raw_fpp']['value']);yy=iv(y['raw_fpp']['value']);assert xx.a<=yy.b and yy.a<=xx.b
 (out/'tangents.json').write_text(json.dumps(tang,indent=2));(out/'panel.json').write_text(json.dumps(rows,indent=2))
 if a.panel_only:return
 n=len(rows);bits=(n-1).bit_length();N=n+bits;dom=[tuple(range(1,n+1))]
 for i in range(1,n+1):dom.extend((-i,(n+j+1)*(1 if ((i-1)>>j)&1 else -1)) for j in range(bits))
 fsign=lambda rr,k:rr[k]['value']['sign']
 queries={
 'positive_H_curvature_increase':lambda r:F(r['H'])>0 and r['delta_fpp']['sign']==1,
 'positive_H_curvature_decrease':lambda r:F(r['H'])>0 and r['delta_fpp']['sign']==-1,
 'curvature_sign_flip':lambda r:fsign(r,'raw_fpp')==-fsign(base,'raw_fpp'),
 'positive_rotation_curvature':lambda r:fsign(r,'fpp_rotation')==1,
 'negative_rotation_curvature':lambda r:fsign(r,'fpp_rotation')==-1,
 'nonzero_rotation_and_large_curvature_change':lambda r:iv(r['nprime2']['value']).a>0 and iv(r['change_per_abs_epsilon']).abslo()>1,
 }
 for name,query in queries.items():
  ids=[i+1 for i,r in enumerate(rows) if query(r)];gset=set(ids);cl=dom+[(-i,) for i in range(1,n+1) if i not in gset]
  cnf=out/(name+'.cnf');cert=out/(name+'.cert');cnf.write_text(f'p cnf {N} {len(cl)}\n'+''.join(' '.join(map(str,c))+' 0\n' for c in cl))
  result=subprocess.run([sys.executable,'runtime/core/run.py',str(cnf),str(cert),'--seconds','15','--audit-seconds','20','--mode','default'],text=True,capture_output=True,timeout=60)
  ans=json.loads(result.stdout);assert result.returncode==0 and ans['status']==('SAT' if ids else 'UNSAT')
  info=dict(query=name,qualifying=len(ids),status=ans['status'],native=ans,cnf_sha256=hashlib.sha256(cnf.read_bytes()).hexdigest(),certificate_sha256=hashlib.sha256(cert.read_bytes()).hexdigest())
  if ids:
   ss=cert.read_text().split();vals={int(s) for s in ss[1:] if int(s)}
   assert ss[0]=='v' and all((i in vals)!=(-i in vals) for i in range(1,N+1)) and all(any(v in vals for v in c) for c in cl)
   chosen=[i for i in vals if 0<i<=n];assert len(chosen)==1 and chosen[0] in gset
   r=rows[chosen[0]-1];direction=next(d for d in DIR if d[0]==r['direction']);w=record(u,direction,F(r['eps']),base);assert w==r and query(w);info['witness']=r
  print('CORE_RESULT',json.dumps(info),flush=True)
if __name__=='__main__':main()
