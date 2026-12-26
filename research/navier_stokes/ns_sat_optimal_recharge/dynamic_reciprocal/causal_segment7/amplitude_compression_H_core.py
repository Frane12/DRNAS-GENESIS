"""Actual periodic compression and amplitude A=rho*S derivative audit. Exact rational Fourier panel."""
from positive_H_geometric_growth_core import *
import math
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def vecadd(x,y):return tuple(a+b for a,b in zip(x,y))
def vecsub(x,y):return tuple(a-b for a,b in zip(x,y))
def vecmul(x,c):return tuple(a*c for a in x)
def root(x):
 a=math.isqrt(x.numerator);b=math.isqrt(x.denominator)
 return F(a,b) if a*a==x.numerator and b*b==x.denominator else None
def genphase(k,x):return phase(sum(a*b for a,b in zip(k,x)),1)
def evaluate(u,p,x):
 vals=[sums(mul(v[i],genphase(k,x)) for k,v in u.items()) for i in range(3)]
 pp=[sums(mul(mul(pv,scl(I,k[i])),genphase(k,x)) for k,pv in p.items()) for i in range(3)]
 lap=[sums(scl(mul(v[i],genphase(k,x)),-sum(k0*k0 for k0 in k)) for k,v in u.items()) for i in range(3)]
 assert all(v[1]==0 for v in vals+pp+lap)
 U=tuple(v[0] for v in vals);r=root(dot(U,U))
 if r is None or r==0:return None
 return dict(u=U,r=r,p=tuple(-v[0] for v in pp),lap=tuple(v[0] for v in lap))
def polarized(U,V,k,nu,W):
 R,S=U['r'],V['r'];u=U['u'];v=V['u'];m=dot(k,k);d=vecsub(u,v);beta=dot(d,k)/m
 if beta>=0:return None
 dp=vecsub(d,vecmul(k,beta));T=dot(dp,dp)
 ap=vecsub(U['p'],V['p']);av=vecmul(vecsub(U['lap'],V['lap']),nu);a=vecadd(ap,av)
 n=lambda r:r*r/(r+W)
 n1=lambda r:r*(r+2*W)/(r+W)**2
 H=vecsub(vecmul(u,n(R)),vecmul(v,n(S)));J=dot(H,d)
 B=F(1,4)*J+3*dot(H,k)*dot(d,k)/m;assert B>=0
 def Dh(U,z):
  r=U['r'];u=U['u'];return vecadd(vecmul(z,n(r)),vecmul(u,n1(r)*dot(u,z)/r))
 def force(pU,pV):
  a=vecsub(pU,pV);hd=vecsub(Dh(U,pU),Dh(V,pV))
  Jdot=dot(hd,d)+dot(H,a)
  Bdot=F(1,4)*Jdot+3*(dot(hd,k)*dot(d,k)+dot(H,k)*dot(a,k))/m
  return Jdot,Bdot
 JP,BP=force(U['p'],V['p']);JV,BV=force(vecmul(U['lap'],nu),vecmul(V['lap'],nu))
 # pi times angular derivative of polarized B, actual n rotation
 angle=6*(dot(H,dp)*dot(d,k)+dot(H,k)*T)/m
 # πρ² A′, πρ³ S′ and π² b′
 Alo,Ahi=interval((angle-4*beta*B,BP+BV))
 Slo,Shi=interval((angle-6*beta*B,BP+BV))
 blo,bhi=interval((4*beta*beta-4*T/m,-2*dot(a,k)/m))
 # independently rederive b′ directly using y=(π/2)k, b=-y·d/|y|²
 assert 4*beta*beta-4*T/m==8*beta*beta-4*dot(d,d)/m
 dr=dot(u,vecadd(U['p'],vecmul(U['lap'],nu)))/R
 ds=dot(v,vecadd(V['p'],vecmul(V['lap'],nu)))/S
 return dict(r=R,s=S,d=d,k=k,m=m,beta=beta,T=T,Hpair=H,J=J,B=B,JP=JP,JV=JV,BP=BP,BV=BV,angle=angle,Alo=Alo,Ahi=Ahi,Slo=Slo,Shi=Shi,blo=blo,bhi=bhi,dr=dr,ds=ds,qu_p=dot(ap,k),qu_v=dot(av,k),qu=dot(a,k),U=U,V=V,W=W,nu=nu)
def angles():
 # quarter-turn positions, all physical origin-based pairs within half box; translations vary starting x
 return [(x,y) for x,y in [((1,0,0),(0,0,0)),((1,1,0),(0,0,0)),((1,0,1),(0,0,0)),((1,1,1),(0,0,0)),((0,1,0),(0,0,0)),((0,0,1),(0,0,0)),((1,1,0),(0,1,0)),((1,0,1),(0,0,1)),((0,1,0),(1,0,0)),((0,0,1),(1,0,0)),((1,1,1),(1,0,0)),((2,0,0),(1,1,0)),((2,0,0),(1,0,1)),((1,1,0),(0,0,1)),((1,0,1),(0,1,0))]]
def genfield():
 for abc in it.product(range(-1,2),repeat=4):
  b,c,e,f=abc
  if not((b or c) and (e or f)):continue
  for h in (-2,-1,1,2):
   u,N,P,A2=shape(abc,h)
   if P<=0:continue
   yield abc,h,u,P,A2
def row_for(abc,h,u,P,A2,nu,W,x,y,ep=None):
 if ep is None:
  p=pressure(u);U,V=evaluate(u,p,x),evaluate(u,p,y)
 else:U,V=ep
 if U is None or V is None:return None
 k=vecsub(x,y);r=polarized(U,V,k,nu,W)
 if r is None:return None
 r.update(abc=abc,h=h,x=x,y=y,P=P,D=nu*A2,H=P-nu*A2,nu_critical=P/A2)
 return r
def axial_second(r):
 # true fixed cap axial second derivative from exact material jerk; q'' uses full pressure tangent
 assert r['k']==(1,0,0) and r['T']==0
 abc,h,nu,W=tuple(r['abc']),r['h'],r['nu'],r['W'];R,S=r['r'],r['s'];q=r['beta'];q1=r['qu'];a,b=r['dr'],r['ds']
 jU,jV=material_jerk(abc,h,nu);aa,bb=sum(jU),sum(jV);q2=aa-bb
 m=lambda v:v**3/(v+W)
 m1=lambda v:v*v*(2*v+3*W)/(v+W)**2
 m2=lambda v:2*v*(v*v+3*v*W+3*W*W)/(v+W)**3
 hh=m(R)-m(S);hp=m1(R)*a-m1(S)*b;hpp=m2(R)*a*a+m1(R)*aa-m2(S)*b*b-m1(S)*bb
 J=hh*q;J1=hp*q+hh*q1;J2=hpp*q+2*hp*q1+hh*q2
 assert J==r['J'] and J1==r['JP']+r['JV']
 # π²ρ² A″/(13/4), π³ b″
 A2lo,A2hi=interval((24*q*q*J,-8*q*J1-4*q1*J,J2));b2lo,b2hi=interval((-16*q*q*q,12*q*q1,-2*q2))
 r.update(q1=q1,q2=q2,A2lo=A2lo,A2hi=A2hi,b2lo=b2lo,b2hi=b2hi,J2=J2)
 return r
def grow(r):
 return r['H']>0 and r['Alo']>0 and r['blo']>0
def both(r):return grow(r) and r['dr']<0 and r['ds']<0
def forceopp(r):return both(r) and r['BP']<0 and r['BV']<0 and r['qu_p']>0 and r['qu_v']>0
def main():
 a=argparse.ArgumentParser();a.add_argument('--out');x=a.parse_args();rows=[];ranges=[];paircount=0
 # fresh finite pressure/geometry endpoints, use smaller fixed six ν fractions on all rational speed pairs.
 for abc,h,u,P,A2 in genfield():
  p=pressure(u);nmax=P/A2
  for x0,y0 in angles():
   ep=(evaluate(u,p,x0),evaluate(u,p,y0))
   if None in ep:continue
   k=vecsub(x0,y0)
   if dot(vecsub(ep[0]['u'],ep[1]['u']),k)>=0:continue
   paircount+=1
   for W in map(F,(1,2,4,8)):
    low=row_for(abc,h,u,P,A2,F(0),W,x0,y0,ep);high=row_for(abc,h,u,P,A2,nmax,W,x0,y0,ep)
    cp=lambda r:r['Alo']>0 and r['blo']>0 and r['dr']<0 and r['ds']<0 and r['BP']<0 and r['qu_p']>0
    if cp(low) and cp(high) and high['BV']<0 and high['qu_v']>0:ranges.append(dict(abc=abc,h=h,W=W,x=x0,y=y0,nu_critical=nmax,low=low,high=high))
    for f in (F(1,1000),F(1,100),F(1,10),F(1,2),F(9,10),F(99,100)):
     r=row_for(abc,h,u,P,A2,nmax*f,W,x0,y0,ep)
     # full material jerk for one canonical cap on axial promising rows; avoid repeated same jerk under cap variations
     if forceopp(r) and r['k']==(1,0,0) and r['T']==0 and W==1 and x0==(1,0,0) and y0==(0,0,0):r=axial_second(r)
     rows.append(r)
 queries={
  'simultaneous_b_amplitude_H_growth':grow,
  'simultaneous_b_amplitude_H_both_speeds_fall':both,
  'simultaneous_b_amplitude_H_forces_oppose':forceopp,
  'simultaneous_nonaxial_b_amplitude_H_forces_oppose':lambda r:forceopp(r) and r['T']>0,
  'simultaneous_nonaxial_angle_positive':lambda r:grow(r) and r['T']>0 and r['angle']>0,
  'simultaneous_nonaxial_angle_negative':lambda r:grow(r) and r['T']>0 and r['angle']<0,
  'simultaneous_axial_b_amplitude_convex':lambda r:forceopp(r) and r.get('A2lo',0)>0 and r.get('b2lo',0)>0,
  'simultaneous_axial_amplitude_convex_b_concave':lambda r:forceopp(r) and r.get('A2lo',0)>0 and r.get('b2hi',0)<0,
 }
 print('PAIR_COUNT',paircount,'ranges',len(ranges),'rows',len(rows),flush=True)
 for name,q in queries.items():
  good=[i+1 for i,r in enumerate(rows) if q(r)]
  print('PANEL',json.dumps({'query':name,'qualifying':len(good),'total':len(rows),'first':portable(rows[good[0]-1]) if good else None}),flush=True)
 g=[r for r in rows if forceopp(r)]
 if g:
  for name,key in [('largest_relative_A_growth',lambda r:r['Alo']/(4*(-r['beta'])*r['B'])),('largest_b_growth',lambda r:r['blo'])]:
   print('BEST',json.dumps({'key':name,'row':portable(max(g,key=key))}),flush=True)
 if not x.out:return
 out=pathlib.Path(x.out);out.mkdir(parents=True,exist_ok=True)
 (out/'rational_catalog.json').write_text(json.dumps(portable(rows),indent=2));(out/'continuous_viscosity_ranges.json').write_text(json.dumps(portable(ranges),indent=2))
 n=len(rows);bits=(n-1).bit_length();N=n+bits;domain=[tuple(range(1,n+1))]
 for i in range(1,n+1):domain.extend((-i,(n+j+1)*(1 if ((i-1)>>j)&1 else -1)) for j in range(bits))
 for name,q in queries.items():
  good=[i+1 for i,r in enumerate(rows) if q(r)];gset=set(good)
  clauses=domain+[(-i,) for i in range(1,n+1) if i not in gset]
  # independent linear-size row audit: at most one selector by binary bits; each row unit exclusion independently checked.
  assert set(-c[0] for c in clauses if len(c)==1)==set(range(1,n+1))-gset
  for i in range(1,n+1):
   vals={i}|{(n+j+1)*(1 if ((i-1)>>j)&1 else -1) for j in range(bits)}
   assert all(any(v in vals for v in c) for c in domain[1+(i-1)*bits:1+i*bits])
  cnf=out/(name+'.cnf');cert=out/(name+'.cert')
  cnf.write_text(f'p cnf {N} {len(clauses)}\n'+''.join(' '.join(map(str,c))+' 0\n' for c in clauses))
  result=subprocess.run([sys.executable,'runtime/core/run.py',str(cnf),str(cert),'--seconds','15','--audit-seconds','20','--mode','default'],text=True,capture_output=True,timeout=60)
  (out/(name+'.core.json')).write_text(result.stdout)
  ans=json.loads(result.stdout);assert result.returncode==0 and ans['status']==('SAT' if good else 'UNSAT'),(name,result.stdout,result.stderr)
  info=dict(query=name,qualifying=len(good),status=ans['status'],native=ans,cnf_sha256=hashlib.sha256(cnf.read_bytes()).hexdigest(),certificate_sha256=hashlib.sha256(cert.read_bytes()).hexdigest())
  if good:
   ss=cert.read_text().split();assert ss[0]=='v';vals={int(s) for s in ss[1:] if int(s)}
   assert all((i in vals)!=(-i in vals) for i in range(1,N+1));assert all(any(v in vals for v in c) for c in clauses)
   chosen=[i for i in vals if 0<i<=n];assert len(chosen)==1 and chosen[0] in good
   r=rows[chosen[0]-1];abc=tuple(r['abc']);u,N0,P,A2=shape(abc,r['h']);w=row_for(abc,r['h'],u,P,A2,r['nu'],r['W'],tuple(r['x']),tuple(r['y']))
   if 'q2' in r:w=axial_second(w)
   assert q(w);info['witness']=portable(w);(out/(name+'.witness.json')).write_text(json.dumps(portable(w),indent=2))
  print('CORE_RESULT',json.dumps(info),flush=True)
if __name__=='__main__':main()
