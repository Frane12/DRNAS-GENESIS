"""Actual local positive H full-pressure geometric storage derivatives; exact finite rational panel."""
from outer_pressure_hessian_core import *
def shape(abc,h):
 u=make(abc,h);N=conv(u)
 P=sum(sum(k0*k0 for k0 in k)*normdot(U,N.get(k,(Z,Z,Z))) for k,U in u.items())
 A2=sum(sum(k0*k0 for k0 in k)**2*normdot(U,U) for k,U in u.items())
 return u,N,P,A2
def pressure_t(u,w):
 # derivative of full quadratic Poisson source; independent check via conv tangent divergence.
 p0={}; Nt={}
 for k,U in u.items():
  for l,V in w.items():
   m=tuple(a+b for a,b in zip(k,l));a=dotk(k,V);b=dotk(l,U)
   p0[m]=add(p0.get(m,Z),scl(mul(a,b),-2))
   g=mul(I,scl(b,-1));h=mul(I,scl(a,-1))
   v=tuple(add(mul(g,v),mul(h,x)) for v,x in zip(V,U))
   Nt[m]=tuple(add(x,y) for x,y in zip(Nt.get(m,(Z,Z,Z)),v))
 assert p0.get((0,0,0),Z)==Z
 pt={k:scl(v,F(1,sum(x*x for x in k))) for k,v in p0.items() if any(k)}
 # N_t=-convection tangent; div N_t = ∆p_t; in Fourier i k·N_t=-|k|² p_t.
 for k,v in pt.items():
  assert mul(I,dotk(k,Nt[k]))==scl(v,-sum(x*x for x in k))
 return pt
def material_jerk(abc,h,nu):
 pointcache.clear();u,N,P,A2=shape(abc,h);p=pressure(u);w={}
 for k in set(u)|set(N)|set(p):
  w[k]=tuple(add(add(N.get(k,(Z,Z,Z))[i],mul(scl(I,-k[i]),p.get(k,Z))),scl(u.get(k,(Z,Z,Z))[i],-nu*sum(a*a for a in k))) for i in range(3))
 assert all(dotk(k,v)==Z for k,v in w.items())
 pt=pressure_t(u,w)
 def calc(j):
  U=point(u,j)[0];ptx=pgrad(pt,j);p11=hess(p,j,0,0)
  lwt=sum(point(w,j,(m,m))[0] for m in range(3)); lux=sum(point(u,j,(0,m,m))[0] for m in range(3));
  jp=-ptx-U*p11;jv=nu*(lwt+U*lux);return jp,jv
 return calc(1),calc(0)
def interval(terms):
 # exact alternating-series Machin rational π enclosure, standard pi=16atan(1/5)-4atan(1/239).
 def bounds(x,n):
  v=sum((-1)**k*x**(2*k+1)/F(2*k+1) for k in range(n))
  w=v+(-1)**n*x**(2*n+1)/F(2*n+1);return min(v,w),max(v,w)
 a,b=bounds(F(1,5),10);c,d=bounds(F(1,239),5)
 lo,hi=16*a-4*d,16*b-4*c
 anslo=anshi=F(0)
 for k,v in enumerate(terms):
  z1,z2=lo**k*v,hi**k*v;anslo+=min(z1,z2);anshi+=max(z1,z2)
 return anslo,anshi
def extend(r):
 abc=tuple(r['abc']);h=r['h'];nu=r['nu'];jU,jV=material_jerk(abc,h,nu)
 R,S=r['r'],r['s'];q=r['q'];a,b=r['U']['a'],r['V']['a'];aa,bb=sum(jU),sum(jV);qp=r['qd'];qpp=aa-bb
 m=lambda v:v**3/(v+1)
 m1=lambda v:v*v*(2*v+3)/(v+1)**2
 m2=lambda v:2*v*(v*v+3*v+3)/(v+1)**3
 hh=m(R)-m(S);hp=m1(R)*a-m1(S)*b;hpp=m2(R)*a*a+m1(R)*aa-m2(S)*b*b-m1(S)*bb
 J=hh*q;Jp=hp*q+hh*qp;Jpp=hpp*q+2*hp*qp+hh*qpp
 assert Jp==r['ex']['dstock']
 # scaled pi rho³/K S' and pi² rho³/K S'', K=13/4
 d1=interval((-6*q*J,Jp))
 d2=interval((48*q*q*J,-12*q*Jp-6*qp*J,Jpp))
 r.update(jU=jU,jV=jV,qdd=qpp,J=J,Jp=Jp,Jpp=Jpp,S1lo=d1[0],S1hi=d1[1],S2lo=d2[0],S2hi=d2[1])
 return r
def choose_data():
 for abc in it.product(range(-1,2),repeat=4):
  b,c,e,f=abc
  if not((b or c) and(e or f)):continue
  for h in (-2,-1,1,2):
   R,S=4+c+f+h,4+b+e
   if not 0<R<S:continue
   u,N,P,A2=shape(abc,h)
   if P>0:yield abc,h,P/A2
def geom_adverse(r):
 return r['rank'] and r['H']>0 and r['q']<0 and r['qp']>0 and r['qv']>0 and r['ex']['P']<0 and r['ex']['Vforce']<0 and r['ex']['Dlo']>0
def main():
 a=argparse.ArgumentParser();a.add_argument('--out');x=a.parse_args()
 rows=[];ranges=[];multipliers=(F(1,1000),F(1,100),F(1,10),F(1,2),F(9,10),F(99,100))
 for abc,h,nmax in choose_data():
  rs=[metrics2(abc,h,nmax*m) for m in multipliers]
  # endpoint ν=0,ν=critical: exact affine criteria excluding H and strictly positive qv/negative Vforce at ν=0.
  x0=metrics2(abc,h,F(0));x1=metrics2(abc,h,nmax)
  cp=lambda r:r['qp']>0 and r['qd']>0 and r['ex']['P']<0 and r['ex']['Dlo']>0 and r['U']['a']<0 and r['V']['a']<0
  if cp(x0) and cp(x1) and x1['qv']>0 and x1['ex']['Vforce']<0:
   ranges.append(dict(abc=abc,h=h,nu_critical=nmax,low=x0,high=x1))
  for r in rs:
   r['nu_critical']=nmax
   if geom_adverse(r):r=extend(r)
   rows.append(r)
 def adverse(r):return geom_adverse(r)
 def both(r):return adverse(r) and r['U']['a']<0 and r['V']['a']<0
 queries={
  'geometry_only_positive_H':adverse,
  'geometry_only_positive_H_both_speeds_decline':both,
  'geometry_positive_H_convex_growth':lambda r:both(r) and r['S2lo']>0,
  'geometry_positive_H_concave_growth':lambda r:both(r) and r['S2hi']<0,
  'geometry_positive_H_qdd_reaccelerates':lambda r:both(r) and r['qdd']<0,
  'geometry_positive_H_qdd_decelerates':lambda r:both(r) and r['qdd']>0,
  'geometry_positive_H_unweighted_growth_control':lambda r:both(r) and r['Jp']>0,
 }
 print('RANGES',json.dumps(portable(ranges)),flush=True)
 for name,q in queries.items():
  good=[i+1 for i,r in enumerate(rows) if q(r)]
  print('PANEL',json.dumps({'query':name,'qualifying':len(good),'total':len(rows),'first':portable(rows[good[0]-1]) if good else None}),flush=True)
 g=[r for r in rows if both(r)]
 for name,key in [('largest_S1_per_geom',lambda r:r['S1lo']/(-6*r['q']*r['J'])),('largest_relative_H',lambda r:r['H']/r['P']),('largest_S2_lower',lambda r:r['S2lo'])]:
  if g:print('BEST',json.dumps({'key':name,'row':portable(max(g,key=key))}),flush=True)
 if not x.out:return
 out=pathlib.Path(x.out);out.mkdir(parents=True,exist_ok=True)
 (out/'rational_catalog.json').write_text(json.dumps(portable(rows),indent=2));(out/'continuous_viscosity_ranges.json').write_text(json.dumps(portable(ranges),indent=2))
 n=len(rows);bits=(n-1).bit_length();N=n+bits;domain=[tuple(range(1,n+1))]
 for i in range(1,n+1):domain.extend((-i,(n+j+1)*(1 if ((i-1)>>j)&1 else -1)) for j in range(bits))
 for name,q in queries.items():
  good=[i+1 for i,r in enumerate(rows) if q(r)];gset=set(good)
  clauses=domain+[(-i,) for i in range(1,n+1) if i not in gset]
  for i in range(1,n+1):
   vals={i}|{-j for j in range(1,n+1) if j!=i}|{(n+j+1)*(1 if ((i-1)>>j)&1 else -1) for j in range(bits)}
   assert all(any(v in vals for v in c) for c in clauses)==(i in gset)
  cnf=out/(name+'.cnf');cert=out/(name+'.cert')
  cnf.write_text(f'p cnf {N} {len(clauses)}\n'+''.join(' '.join(map(str,c))+' 0\n' for c in clauses))
  result=subprocess.run([sys.executable,'runtime/core/run.py',str(cnf),str(cert),'--seconds','10','--audit-seconds','20','--mode','default'],text=True,capture_output=True,timeout=40)
  (out/(name+'.core.json')).write_text(result.stdout)
  ans=json.loads(result.stdout);assert result.returncode==0 and ans['status']==('SAT' if good else 'UNSAT'),(name,result.stdout,result.stderr)
  info=dict(query=name,qualifying=len(good),status=ans['status'],native=ans,cnf_sha256=hashlib.sha256(cnf.read_bytes()).hexdigest(),certificate_sha256=hashlib.sha256(cert.read_bytes()).hexdigest())
  if good:
   ss=cert.read_text().split();assert ss[0]=='v';vals={int(s) for s in ss[1:] if int(s)}
   assert all((i in vals)!=(-i in vals) for i in range(1,N+1));assert all(any(v in vals for v in c) for c in clauses)
   chosen=[i for i in vals if 0<i<=n];assert len(chosen)==1 and chosen[0] in good
   r=rows[chosen[0]-1];w=extend(metrics2(tuple(r['abc']),r['h'],r['nu']));assert q(w)
   info['witness']=portable(w);(out/(name+'.witness.json')).write_text(json.dumps(portable(w),indent=2))
  print('CORE_RESULT',json.dumps(info),flush=True)
if __name__=='__main__':main()
