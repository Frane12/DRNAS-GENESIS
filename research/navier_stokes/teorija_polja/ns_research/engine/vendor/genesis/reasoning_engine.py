"""GENESIS 0.25: finite exact proof portfolio for rational polynomials."""
import argparse,hashlib,itertools,json,math,time
from pathlib import Path
from fractions import Fraction
import sympy as s
from universal_engine import canonical,lyap,pd,encode

def digest(t):return hashlib.sha256(json.dumps(t,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def rat(v):
 if type(v) not in (int,str) or len(str(v))>80:raise ValueError('rational coefficient')
 return s.Rational(str(Fraction(str(v))))
def symbols(n):
 if type(n)!=int or not 1<=n<=3:raise ValueError('dimension 1..3')
 return s.symbols('x:'+str(n))
def poly(terms,x):
 if len(terms)>128:raise ValueError('too many terms')
 out=0
 for c,e in terms:
  if len(e)!=len(x) or any(type(i)!=int or i<0 for i in e) or sum(e)>8:raise ValueError('degree')
  out+=rat(c)*math.prod(v**i for v,i in zip(x,e))
 return s.Poly(out,*x)
def enc(p):return [[str(c),list(e)] for e,c in p.terms() if c]
def box(b,n):
 if len(b)!=n:raise ValueError('box')
 b=[tuple(map(rat,row)) for row in b]
 if any(len(row)!=2 or row[0]>=row[1] for row in b):raise ValueError('box')
 return b
class Budget:
 def __init__(self,seconds,steps):self.deadline=time.monotonic()+seconds;self.left=steps;self.work=0
 def tick(self):
  if self.left<=0 or time.monotonic()>self.deadline:raise TimeoutError
  self.left-=1;self.work+=1

def bernstein(p,b):
 x=p.gens;D=[int(p.degree(v)) if not p.is_zero else 0 for v in x]
 q=s.Poly(p.as_expr().subs({v:l+(h-l)*v for v,(l,h) in zip(x,b)},simultaneous=True),*x)
 return min(sum(c*math.prod(s.Rational(math.comb(i,j),math.comb(d,j)) for i,j,d in zip(k,e,D)) for e,c in q.terms() if all(i>=j for i,j in zip(k,e))) for k in itertools.product(*(range(d+1) for d in D)))
def prove(p,b,B,depth=0):
 B.tick();x=p.gens
 # nonnegative even monomials on arbitrary real boxes
 if all(c>=0 and all(i%2==0 for i in e) for e,c in p.terms()):return {'op':'even_monomials'}
 # extract nonnegative factors and certify remaining factors recursively (no need for this for witnesses)
 if depth==0:
  c,fs=s.factor_list(p.as_expr(),*x)
  if c>0 and any(e>=2 for _,e in fs):
   residual=s.Poly(c*math.prod(f for f,e in fs if e%2),*x)
   factors=[enc(s.Poly(f,*x)) for f,e in fs for _ in range(e//2)]
   r=prove(residual,b,B,depth+1)
   if r and r['op']!='witness':return {'op':'square_factor','factors':factors,'residual':enc(residual),'proof':r}
 # witness first at center and vertices
 for pt in [tuple((l+h)/2 for l,h in b),*itertools.product(*b)]:
  if p.eval(dict(zip(x,pt)))<0:return {'op':'witness','point':list(map(str,pt))}
 if bernstein(p,b)>=0:return {'op':'bernstein'}
 if depth>=12:return None
 axis=max(range(len(x)),key=lambda i:b[i][1]-b[i][0]);l,h=b[axis];m=(l+h)/2
 children=[]
 for sub in [(l,m),(m,h)]:
  bb=list(b);bb[axis]=sub;r=prove(p,bb,B,depth+1)
  if r and r['op']=='witness':return r
  children.append(r)
 if all(children):return {'op':'split','axis':axis,'children':children}
 return None

def nonlinear(t,B):
 x=symbols(t['n']);n=len(x);f=[poly(p,x) for p in t['field']];r=rat(t['radius']);zero=dict.fromkeys(x,0)
 if len(f)!=n or r<=0 or any(p.eval(zero)!=0 for p in f):raise ValueError('equilibrium or radius')
 J=s.Matrix([p.as_expr() for p in f]).jacobian(x).subs(zero);X=s.Matrix(x)
 # exact quadratic Lyapunov synthesis or diagonal energy
 for method in ['identity','linearized_lyapunov']:
  B.tick();P=s.eye(n) if method=='identity' else lyap(J)
  if P is None or not pd(P):continue
  L=s.Poly(-(2*X.T*P*s.Matrix([p.as_expr() for p in f]))[0],*x)
  # Use norm bound: |x^e| <= radius^(degree-2) * ||x||^2 on symmetric box.
  Qmat=s.hessian(L.as_expr(),x).subs(zero)/2
  tail=sum(abs(c)*r**(sum(e)-2) for e,c in L.terms() if sum(e)>2)
  for epsilon in [s.Rational(1,2**k) for k in range(0,17)]:
   if pd(Qmat-(tail+epsilon)*s.eye(n)):
    return {'status':'CERTIFIED_LOCAL_ASYMPTOTIC','method':method,'P':encode(P),'epsilon':str(epsilon),'tail':str(tail)}
 return {'status':'UNKNOWN'}

def algebra(t,B):
 x=symbols(t['n']);ps=[poly(p,x) for p in t['equations']]
 if not 1<=len(ps)<=8:raise ValueError('equations')
 for degree in range(5):
  B.tick();exps=[e for e in itertools.product(range(degree+1),repeat=len(x)) if sum(e)<=degree]
  multiples=[s.Poly(math.prod(v**k for v,k in zip(x,e))*p.as_expr(),*x) for p in ps for e in exps]
  mons=sorted(set().union(*(set(p.monoms()) for p in multiples),{(0,)*len(x)}));A=s.Matrix([[p.coeff_monomial(e) for p in multiples] for e in mons]);b=s.Matrix([int(not any(e)) for e in mons]);sol=s.linsolve((A,b))
  if sol==s.EmptySet:continue
  v=next(iter(sol));free=set().union(*(z.free_symbols for z in v));v=[z.subs(dict.fromkeys(free,0)) for z in v]
  return {'status':'CERTIFIED_INCONSISTENT','method':'macaulay_combination','multipliers':[enc(s.Poly(sum(v[i*len(exps)+j]*math.prod(a**k for a,k in zip(x,e)) for j,e in enumerate(exps)),*x)) for i in range(len(ps))]}
 return {'status':'UNKNOWN'}

def linear(t,B):
 B.tick();A,d,l=canonical(t['system']);n=A.rows;I=s.eye(n)
 if d=='discrete':
  if (A+I).det()==0:return {'status':'CERTIFIED_NOT_STRICTLY_STABLE','method':'minus_one'}
  A=(A-I)*(A+I).inv()
 c=A.charpoly().all_coeffs();H=s.Matrix(n,n,lambda i,j:c[2*j-i+1] if 0<=2*j-i+1<=n else 0);m=[H[:i,:i].det() for i in range(1,n+1)]
 return {'status':'CERTIFIED_STABLE' if all(v>0 for v in m) else 'CERTIFIED_NOT_STRICTLY_STABLE','method':'routh_hurwitz','coefficients':list(map(str,c)),'minors':list(map(str,m))}

def run(t,seconds=20,budget=2000):
 B=Budget(seconds,budget);out={'task_sha256':digest(t)}
 try:
  kind=t['kind']
  if kind=='nonnegative':
   x=symbols(t['n']);p=poly(t['polynomial'],x);b=box(t['box'],len(x));proof=prove(p,b,B)
   res={'status':'UNKNOWN'} if proof is None else {'status':'CERTIFIED_COUNTEREXAMPLE' if proof['op']=='witness' else 'CERTIFIED_NONNEGATIVE','proof':proof}
  elif kind=='nonlinear':res=nonlinear(t,B)
  elif kind=='algebra':res=algebra(t,B)
  elif kind=='linear':res=linear(t,B)
  else:res={'status':'UNKNOWN_UNSUPPORTED'}
 except TimeoutError:res={'status':'UNKNOWN_BUDGET'}
 except (ValueError,TypeError,KeyError,ZeroDivisionError,IndexError):res={'status':'UNKNOWN_DOMAIN'}
 return dict(out,**res,work=B.work)

def main():
 p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--seconds',type=float,default=20);p.add_argument('--budget',type=int,default=2000);p.add_argument('--audit');a=p.parse_args();t=json.loads(Path(a.task).read_text())
 if a.audit:
  from audit_reasoning import verify
  ok=verify(t,json.loads(Path(a.audit).read_text()));print(json.dumps({'accepted':ok}));return 0 if ok else 1
 print(json.dumps(run(t,a.seconds,a.budget),indent=2));return 0
if __name__=='__main__':raise SystemExit(main())
