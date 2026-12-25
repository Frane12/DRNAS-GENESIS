"""Exact material axial chord anisotropic pressure average and its derivative.
All Fourier modes of full unforced NS tangent and pressure tangent retained.
Finite selector native CORE; no CDCL or continuum UNSAT."""
from axial_reflection_recharge_core import *
import random,hashlib
def field(abc,h):
 b,c,e,f=abc;u={}
 for axis,bb,cc in [(1,b,c),(2,e,f)]:
  for m,C in [(0,(F(2),F(0))),(1,(F(bb,2),F(-cc,2))),(-1,(F(bb,2),F(cc,2)))]:
   for s in (-1,1):
    k=[m,0,0];k[axis]=s;v=[scl(C,F(1,2)),Z,Z];v[axis]=scl(C,F(-m*s,2))
    if any(z!=Z for z in v):u[tuple(k)]=tuple(v)
 for m,i,j in it.product((-1,1),repeat=3):
  C=(F(0),F(-m*h,2));u[(m,i,j)]=(scl(C,F(1,4)),scl(C,F(-m*i,8)),scl(C,F(-m*j,8)))
 return u
def get(u,k):return u.get(k,(Z,Z,Z))
def plus(A,B):
 o={}
 for k in set(A)|set(B):
  v=tuple(add(a,b) for a,b in zip(get(A,k),get(B,k)))
  if any(z!=Z for z in v):o[k]=v
 return o
def conv(A,B):
 N={}
 for k,U in A.items():
  for l,V in B.items():
   m=tuple(a+b for a,b in zip(k,l));g=scl(mul(I,dot(l,U)),-1)
   if g!=Z:N[m]=tuple(add(a,mul(g,v)) for a,v in zip(get(N,m),V))
 return {k:v for k,v in N.items() if any(z!=Z for z in v)}
def pressure(N):
 p={}
 for k,v in N.items():
  kk=sum(i*i for i in k)
  if kk:
   z=scl(mul((F(0),F(-1)),dot(k,v)),F(1,kk))
   if z!=Z:p[k]=z
 return p
def projected(N):
 out={}
 for k,v in N.items():
  kk=sum(i*i for i in k);d=dot(k,v);z=tuple(add(v[i],scl(d,F(-k[i],kk) if kk else 0)) for i in range(3))
  if any(w!=Z for w in z):out[k]=z
 assert all(dot(k,v)==Z for k,v in out.items())
 return out
def lap(A):return {k:tuple(scl(z,-sum(i*i for i in k)) for z in v) for k,v in A.items()}
def axis(A,scalar=False):
 out={}
 for k,v in A.items():
  z=scl(v,F(-k[0]*k[0])+F(sum(i*i for i in k),3)) if scalar else v[0]
  out[k[0]]=add(out.get(k[0],Z),z)
 return {k:v for k,v in out.items() if v!=Z}
def der(a):return {k:mul(scl(I,k),v) for k,v in a.items() if k}
def prod(a,b):
 z={}
 for k,v in a.items():
  for l,w in b.items():z[k+l]=add(z.get(k+l,Z),mul(v,w))
 return z
def val(a,j):
 z=sums(mul(v,phase(k,j)) for k,v in a.items());assert z[1]==0;return z[0]
def avg(a):
 c=a.get(0,Z);assert c[1]==0
 v=sums(mul(a0,mul((F(0),F(-1,k)),add(phase(k,1),(F(-1),F(0))))) for k,a0 in a.items() if k)
 assert v[1]==0
 return [c[0],2*v[0],F(0)]
def padd(*args):return [sum(a[i] if i<len(a) else 0 for a in args) for i in range(max(map(len,args)))]
def pmul(a,b):
 z=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):z[i+j]+=x*y
 return trim(z)
def scale(a,x):return [v*x for v in a]
def trim(a):
 a=list(a)
 while len(a)>1 and a[-1]==0:a.pop()
 return a
def arctan(x,n):
 s=sum((-1)**i*x**(2*i+1)/F(2*i+1) for i in range(n));t=s+(-1)**n*x**(2*n+1)/F(2*n+1)
 return min(s,t),max(s,t)
l,h=arctan(F(1,5),40);a,b=arctan(F(1,239),20);pi=(16*l-4*b,16*h-4*a);piinv=(1/pi[1],1/pi[0])
def interval(p):
 s=[(min(v*piinv[0]**i,v*piinv[1]**i),max(v*piinv[0]**i,v*piinv[1]**i)) for i,v in enumerate(p)]
 return sum(a for a,b in s),sum(b for a,b in s)
def sign(p):
 lo,hi=interval(p);return 1 if lo>0 else -1 if hi<0 else 0 if all(v==0 for v in p) else None
def pack(p):return dict(poly=p,exact=interval(p),preview=[float(x) for x in interval(p)],sign=sign(p))
def analyze(abc,h,nu=F(1,1000)):
 base=row(tuple(abc),h,nu)
 if not base:return None
 u=field(abc,h);N=conv(u,u);p=pressure(N);fN=projected(N);fV=lap(u)
 # Full actual material derivative of pressure via Eulerian p_t. q_t=-div N_t, including all generated modes.
 nN=plus(conv(fN,u),conv(u,fN));nV=plus(conv(fV,u),conv(u,fV));ptN=pressure(nN);ptV=pressure(nV)
 C=axis(p,True);U=axis(u);s=der(U);C0=avg(C)
 E0=avg(axis(ptN,True));EV=avg(axis(ptV,True));E=padd(E0,scale(EV,nu))
 A=avg(prod(U,der(C)));S=avg(s);SC=avg(prod(s,C));cov=padd(SC,scale(pmul(S,C0),-1))
 material=padd(E,A);total=padd(material,cov)
 # independent exact moving endpoint identity: derivative mean = avg K_t + [u K]/ell - avg K*[u]/ell
 flux=[F(0),2*(val(U,1)*val(C,1)-val(U,0)*val(C,0))]
 assert trim(padd(A,SC))==trim(flux)
 assert trim(total)==trim(padd(E,flux,scale(pmul(S,C0),-1)))
 assert trim(S)==[F(0),2*base['q']]
 # Independent pressure trace chord identity from original K Hessian and full G diagonal.
 Bc=abc[0]+abc[2];Cs=abc[1]+abc[3]+h
 def sq(a,b):return [F(a*a+b*b,2),2*a*b]
 qmean=padd(sq(-Bc,Cs),sq(abc[0],-abc[1]-F(h,2)),sq(abc[2],-abc[3]-F(h,2)))
 expected=padd([F(0),-2*base['qp']],scale(qmean,F(1,3)))
 assert trim(C0)==trim(expected)
 # exact affine viscosity a′(ν)=base+nν, all positive-H ν range checked by endpoint interpolation
 aff=padd(E0,A,cov);coef=EV;nucrit=base['P']/(base['D']/nu) if nu and base['P']>0 else None
 return dict(abc=abc,h=h,nu=nu,H=base['H'],q=base['q'],qp=base['qp'],db_num_lo=base['db_num_lo'],full=base['full'],soft=base['soft'],nucrit=nucrit,
             modes=[len(u),len(N),len(fN),len(nN),len(nV)],a=pack(C0),Eulerian=pack(E),Eulerian_inviscid=pack(E0),Eulerian_visc=pack(scale(EV,nu)),transport=pack(A),covariance=pack(cov),material=pack(material),a_prime=pack(total),endpoint_flux=pack(flux),stretch_mean=pack(S),affine_a_prime=[aff,coef])
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--out',required=True);x=ap.parse_args();out=pathlib.Path(x.out);out.mkdir(parents=True,exist_ok=True)
 prior=json.loads(pathlib.Path(__file__).with_name('exact_40_intrinsic_axial_chord_audit.json').read_text())['rows'];rows=[]
 seen=set()
 for r in prior:
  q0=analyze(tuple(r['abc']),r['h']);assert q0 and q0['H']>0 and q0['q']<0
  assert q0['a']['sign']==1 and trim(q0['a']['poly'])==trim([F(v) for v in r['aniso']['poly']])
  q0['family']='prior40';rows.append(q0);seen.add((tuple(r['abc']),r['h']))
 # independent broader deterministic sample: existing rational symmetry family; do not preselect signs of a′
 rng=random.Random(20261225);pool=list(it.product(range(-3,4),repeat=4));rng.shuffle(pool)
 for abc in pool[:200]:
  for h in [rng.choice([-5,-4,-3,-2,-1,1,2,3,4,5])]:
   if (abc,h) in seen:continue
   q0=analyze(abc,h)
   if q0 and q0['H']>0 and q0['q']<0:
    q0['family']='additional';rows.append(q0);seen.add((abc,h))
 queries={
 'prior40_a_positive_derivative_positive':lambda r:r['family']=='prior40' and r['a']['sign']==1 and r['a_prime']['sign']==1,
 'prior40_a_positive_derivative_nonnegative':lambda r:r['family']=='prior40' and r['a']['sign']==1 and r['a_prime']['sign'] in (0,1),
 'broader_a_positive_derivative_positive':lambda r:r['a']['sign']==1 and r['a_prime']['sign']==1,
 'broader_a_positive_derivative_negative':lambda r:r['a']['sign']==1 and r['a_prime']['sign']==-1,
 'positive_derivative_negative_Eulerian':lambda r:r['a']['sign']==1 and r['a_prime']['sign']==1 and r['Eulerian']['sign']==-1,
 'positive_derivative_negative_material':lambda r:r['a']['sign']==1 and r['a_prime']['sign']==1 and r['material']['sign']==-1,
 'positive_derivative_pressure_and_compression_support':lambda r:r['a']['sign']==1 and r['a_prime']['sign']==1 and r['qp']<0 and r['db_num_lo']>0 and r['full']['Bp']>0 and r['full']['Bprime']>0,
 }
 (out/'rational_catalog.json').write_text(json.dumps(portable(rows),indent=2))
 counts={key:{str(s):sum(r[key]['sign']==s for r in rows if r['family']=='prior40') for s in [-1,0,1,None]} for key in ['a','Eulerian','transport','covariance','material','a_prime']}
 print('COUNTS',json.dumps(dict(prior=40,additional=len(rows)-40,signs=counts)),flush=True)
 strongest=max([r for r in rows if r['a']['sign']==1],key=lambda r:r['a_prime']['exact'][0]);print('STRONGEST',json.dumps(portable(strongest)),flush=True)
 n=len(rows);bits=(n-1).bit_length();N=n+bits;dom=[tuple(range(1,n+1))]
 for i in range(1,n+1):dom.extend((-i,(n+j+1)*(1 if ((i-1)>>j)&1 else -1)) for j in range(bits))
 for name,query in queries.items():
  good=[i+1 for i,r in enumerate(rows) if query(r)];gset=set(good);clauses=dom+[(-i,) for i in range(1,n+1) if i not in gset]
  assert set(-c[0] for c in clauses if len(c)==1)==set(range(1,n+1))-gset
  cnf=out/(name+'.cnf');cert=out/(name+'.cert');cnf.write_text(f'p cnf {N} {len(clauses)}\n'+''.join(' '.join(map(str,c))+' 0\n' for c in clauses))
  result=subprocess.run([sys.executable,'runtime/core/run.py',str(cnf),str(cert),'--seconds','15','--audit-seconds','20','--mode','default'],text=True,capture_output=True,timeout=60)
  ans=json.loads(result.stdout);assert result.returncode==0 and ans['status']==('SAT' if good else 'UNSAT'),(name,ans)
  info=dict(query=name,qualifying=len(good),total=n,status=ans['status'],native=ans,cnf_sha256=hashlib.sha256(cnf.read_bytes()).hexdigest(),certificate_sha256=hashlib.sha256(cert.read_bytes()).hexdigest())
  if good:
   ss=cert.read_text().split();assert ss[0]=='v';vals={int(s) for s in ss[1:] if int(s)}
   assert all((i in vals)!=(-i in vals) for i in range(1,N+1)) and all(any(v in vals for v in cl) for cl in clauses)
   ci=[i for i in vals if 0<i<=n];assert len(ci)==1 and ci[0] in good
   r=rows[ci[0]-1];w=analyze(tuple(r['abc']),r['h'],r['nu']);w['family']=r['family'];assert query(w);info['witness']=portable(w)
  print('CORE_RESULT',json.dumps(info),flush=True)
if __name__=='__main__':main()
