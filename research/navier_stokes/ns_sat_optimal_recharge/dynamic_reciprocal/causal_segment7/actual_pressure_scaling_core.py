"""Exact rational local pressure scaling selector; NOT continuum SAT."""
from fractions import Fraction as F
import argparse, json, pathlib, subprocess,sys
def add(a,b):return(a[0]+b[0],a[1]+b[1])
def mul(a,b):return(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def scl(a,c):return(a[0]*c,a[1]*c)
Z=(F(0),F(0));I=(F(0),F(1))
def sums(a):
 r=Z
 for v in a:r=add(r,v)
 return r
def dot(k,v):return sums(scl(a,b) for a,b in zip(v,k))
def exact_pressure():
 u={}
 for axis,b,c in [(1,0,-1),(2,1,1)]:
  for m,C in [(0,(F(2),F(0))),(1,(F(b,2),F(-c,2))),(-1,(F(b,2),F(c,2)))]:
   for sign in (-1,1):
    k=[m,0,0];k[axis]=sign;v=[scl(C,F(1,2)),Z,Z];v[axis]=scl(C,F(-m*sign,2))
    if any(z!=Z for z in v):u[tuple(k)]=tuple(v)
 assert all(dot(k,v)==Z for k,v in u.items())
 p={}
 for k,U in u.items():
  for l,V in u.items():
   m=tuple(a+b for a,b in zip(k,l));p[m]=add(p.get(m,Z),scl(mul(dot(k,V),dot(l,U)),-1))
 assert p[(0,0,0)]==Z
 p={k:scl(v,F(1,sum(j*j for j in k))) for k,v in p.items() if any(k)}
 def phase(k,j):return [(F(1),F(0)),I,(F(-1),F(0)),(F(0),F(-1))][(k*j)%4]
 def vel(j):return tuple(sums(mul(v[i],phase(k[0],j)) for k,v in u.items()) for i in range(3))
 def grad(j):return tuple(sums(mul(mul(scl(I,k[i]),v),phase(k[0],j)) for k,v in p.items()) for i in range(3))
 assert vel(1)==((F(4),F(0)),Z,Z) and vel(0)==((F(5),F(0)),Z,Z)
 assert grad(1)==((F(34,15),F(0)),Z,Z) and grad(0)==((F(-2,3),F(0)),Z,Z)
 return F(-34,15),F(2,3)
def row(m,ap,av):
 # Dyadic lambda=2^(4m), alpha=3/4; fixed W=1,c_*rel=1.
 lam=2**(4*m); r,s=F(4*lam),F(5*lam); M=r+s; d=r-s; K=F(13,4)
 h=lambda r:r**3/(r+1)
 dh=lambda r:r*r*(2*r+3)/(r+1)**2
 a,b=ap*lam**3,av*lam**3
 B=K*(h(r)-h(s))*d
 Bp=K*((dh(r)*a-dh(s)*b)*d+(h(r)-h(s))*(a-b))
 C=(r*r+s*s)*F(1,2**(3*m));v=1-(C/(B+C))**2
 # Scaled point factor, not integrated region; pair/radial/time Jacobian lambda^-5.
 pressure=F(1,lam**5)*v*Bp
 exposure=F(27*2**(6*m),lam**5)*v
 assert B>0 and pressure>0 and exposure>0
 return dict(m=m,lambda_=lam,pressure=pressure,exposure=exposure,ratio=pressure/exposure)
def main():
 p=argparse.ArgumentParser();p.add_argument('--out',required=True);a=p.parse_args();out=pathlib.Path(a.out);out.mkdir(parents=True,exist_ok=True)
 ap,av=exact_pressure();rows=[row(m,ap,av) for m in range(16)]
 assert rows[-1]['ratio']>10**10
 (out/'rational_rows.json').write_text(json.dumps([{k:str(v) for k,v in r.items()} for r in rows],indent=2))
 n=len(rows);bits=(n-1).bit_length();N=n+bits;domain=[tuple(range(1,n+1))]
 for i in range(1,n+1):domain.extend((-i,(n+j+1)*(1 if ((i-1)>>j)&1 else -1)) for j in range(bits))
 for name,query in [('large_ratio',lambda r:r['ratio']>10**10),('negative_pressure',lambda r:r['pressure']<0)]:
  good=[i+1 for i,r in enumerate(rows) if query(r)];clauses=domain+[(-i,) for i in range(1,n+1) if i not in good]
  for i in range(1,n+1):
   vals={i}|{-j for j in range(1,n+1) if j!=i}|{(n+j+1)*(1 if ((i-1)>>j)&1 else -1) for j in range(bits)}
   assert all(any(v in vals for v in c) for c in clauses)==(i in good)
  cnf=out/(name+'.cnf');cert=out/(name+'.cert')
  cnf.write_text(f'p cnf {N} {len(clauses)}\n'+''.join(' '.join(map(str,c))+' 0\n' for c in clauses))
  result=subprocess.run([sys.executable,'runtime/core/run.py',str(cnf),str(cert),'--seconds','15','--audit-seconds','20','--mode','default'],text=True,capture_output=True,timeout=60)
  (out/(name+'.core.json')).write_text(result.stdout)
  ans=json.loads(result.stdout);assert result.returncode==0 and ans['status']==('SAT' if good else 'UNSAT')
  if good:
   ss=cert.read_text().split();assert ss[0]=='v';vals={int(s) for s in ss[1:] if int(s)}
   assert all((i in vals)!=(-i in vals) for i in range(1,N+1)) and all(any(v in vals for v in c) for c in clauses)
   chosen=[i for i in range(1,n+1) if i in vals];assert len(chosen)==1 and query(row(chosen[0]-1,ap,av))
  print('CORE_RESULT',json.dumps(dict(query=name,qualifying=len(good),status=ans['status'],native=ans)),flush=True)
if __name__=='__main__':main()
