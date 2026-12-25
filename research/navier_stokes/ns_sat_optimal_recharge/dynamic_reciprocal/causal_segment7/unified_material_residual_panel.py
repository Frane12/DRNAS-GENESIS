import itertools as it, fractions, json, pathlib, subprocess, sys, argparse, hashlib
F=fractions.Fraction
Z=(F(0),F(0)); I=(F(0),F(1))
def add(a,b):return(a[0]+b[0],a[1]+b[1])
def mul(a,b):return(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def scl(a,c):return(a[0]*c,a[1]*c)
def sums(a):
 r=Z
 for v in a:r=add(r,v)
 return r
def dotk(k,u):return sums(scl(a,b) for a,b in zip(u,k))
def coeff(a,b,c):return {0:(F(a),F(0)),1:(F(b,2),F(-c,2)),-1:(F(b,2),F(c,2))}
def field(f,g):
 u={}
 for axis,A in [(1,f),(2,g)]:
  for m,C in A.items():
   for sign in (-1,1):
    k=[m,0,0];k[axis]=sign
    v=[scl(C,F(1,2)),Z,Z];v[axis]=scl(C,F(-m*sign,2))
    if any(x!=Z for x in v):u[tuple(k)]=tuple(v)
 assert all(dotk(k,v)==Z for k,v in u.items())
 return u
def pressure(u):
 q={}
 for k,U in u.items():
  for l,V in u.items():
   m=tuple(a+b for a,b in zip(k,l));v=scl(mul(dotk(k,V),dotk(l,U)),-1)
   q[m]=add(q.get(m,Z),v)
 assert q.get((0,0,0),Z)==Z
 return {k:scl(v,F(1,sum(x*x for x in k))) for k,v in q.items() if any(k)}
def phase(m,quarter):return [(F(1),F(0)),I,(F(-1),F(0)),(F(0),F(-1))][(m*quarter)%4]
def pgrad(p,j):
 out=[sums(mul(mul(scl(I,k[i]),v),phase(k[0],j)) for k,v in p.items()) for i in range(3)]
 assert all(v[1]==0 for v in out) and out[1]==Z and out[2]==Z
 return out[0][0]
def p1_independent(f,g,j):
 def diff(a,n=1):return {k:mul(v,scl(I,k)) if n==1 else scl(v,-k*k) for k,v in a.items()}
 def product(a,b):
  r={}
  for k,v in a.items():
   for l,w in b.items():r[k+l]=add(r.get(k+l,Z),mul(v,w))
  return r
 def combine(*args):
  r={}
  for a,c in args:
   for k,v in a.items():r[k]=add(r.get(k,Z),scl(v,c))
  return r
 fp,gp=diff(f),diff(g)
 A,B,C,D=product(fp,fp),product(f,diff(f,2)),product(gp,gp),product(g,diff(g,2))
 qs=[(0,combine((A,1),(B,1),(C,1),(D,1))),(4,combine((A,1),(B,-1))),(4,combine((C,1),(D,-1))),(2,combine((product(fp,gp),2)))]
 out=sums(mul(mul(scl(I,F(k,k*k+n)),v),phase(k,j)) for n,q in qs for k,v in q.items() if k*k+n)
 assert out[1]==0
 return out[0]
def metrics(abc,nu):
 b,c,e,f=abc; Fm=coeff(2,b,c);Gm=coeff(2,e,f);u=field(Fm,Gm);p=pressure(u)
 pu,pv=pgrad(p,1),pgrad(p,0)
 assert pu==p1_independent(Fm,Gm,1) and pv==p1_independent(Fm,Gm,0)
 R,S=F(4+c+f),F(4+b+e)
 q=R-S; h=R*R-S*S; K=F(13,4)
 # gradient columns at actual axial endpoints U,V; off-axis entries vanish
 as_=(-b-e,b,e);bs=(c+f,-c,-f)
 G=sum(2*ki*mi*(R*a-S*z)*(a-z)+K*q*mi*(a*a-z*z) for ki,mi,a,z in zip((K,F(1,4),F(1,4)),(2,1,1),as_,bs))
 P=-K*(2*(R*pu-S*pv)*q+h*(pu-pv))
 Cpi=-6*q*F(5,4)*h*q
 Gamma=sum(K*q*mi*(a*a-z*z) for mi,a,z in zip((2,1,1),as_,bs)); loss=sum(ki*mi*q*q*F((a+z)**2,4)/(R+S) for ki,mi,a,z in zip((K,F(1,4),F(1,4)),(2,1,1),as_,bs)); V=-nu*(Gamma-loss)
 # local source multiplied by rho^3 * pi, bound pi by rigorous 3 < pi < 22/7
 ca=P+V; l=min(3*ca,F(22,7)*ca)+Cpi; hhi=max(3*ca,F(22,7)*ca)+Cpi
 rank=any(k[0] and k[1] for k in u) and any(k[0] and k[2] for k in u)
 return dict(abc=abc,nu=str(nu),R=str(R),S=str(S),q=str(q),pU=str(pu),pV=str(pv),G=str(G),P=str(P),V=str(V),Cpi=str(Cpi),L=str(l),U=str(hhi),rank3=rank,modes=len(u),p_modes=len(p),compression=q<0,pressure_negative=P<0,pressure_positive=P>0,visc_positive=V>0,visc_negative=V<0,joint_positive=l>0,joint_negative=hhi<0)
def main():
 a=argparse.ArgumentParser();a.add_argument('--out');x=a.parse_args()
 rows=[metrics(abc,nu) for abc in it.product(range(-1,2),repeat=4) for nu in (F(1,10),F(1))]
 queries={'joint_positive_despite_both_losses':lambda r:r['rank3'] and r['compression'] and r['joint_positive'] and r['pressure_negative'] and r['visc_negative'], 'joint_positive_compression_all3':lambda r:r['rank3'] and r['compression'] and r['joint_positive'] and r['pressure_positive'] and r['visc_positive'],
 'joint_positive_compression_negative_pressure':lambda r:r['rank3'] and r['compression'] and r['joint_positive'] and r['pressure_negative'],
 'joint_positive_compression_negative_viscosity':lambda r:r['rank3'] and r['compression'] and r['joint_positive'] and r['visc_negative'],
 'joint_negative_compression':lambda r:r['rank3'] and r['compression'] and r['joint_negative']}
 for name,query in queries.items():
  good=[i+1 for i,r in enumerate(rows) if query(r)]
  print('PANEL',json.dumps({'query':name,'qualifying':len(good),'total':len(rows),'first':rows[good[0]-1] if good else None}),flush=True)
 if not x.out:return
 out=pathlib.Path(x.out);out.mkdir(parents=True,exist_ok=True)
 (out/'rational_catalog.json').write_text(json.dumps(rows,indent=2))
 CORE=pathlib.Path('runtime/core/run.py');assert CORE.is_file()
 n=len(rows)
 for name,query in queries.items():
  good=[i+1 for i,r in enumerate(rows) if query(r)]
  clauses=[tuple(range(1,n+1))]+[(-i,-j) for i in range(1,n+1) for j in range(i+1,n+1)]+[(-i,) for i in range(1,n+1) if i not in good]
  # independent one-hot domain audit: each possible row satisfies iff predicate exactly.
  for i in range(1,n+1):
   assert all(any(v==i if v>0 else -v!=i for v in c) for c in clauses)==(i in good)
  cnf=out/(name+'.cnf');cert=out/(name+'.cert')
  cnf.write_text(f'p cnf {n} {len(clauses)}\n'+''.join(' '.join(map(str,c))+' 0\n' for c in clauses))
  result=subprocess.run([sys.executable,str(CORE),str(cnf),str(cert),'--seconds','10','--audit-seconds','20','--mode','default'],text=True,capture_output=True,timeout=40)
  (out/(name+'.core.json')).write_text(result.stdout);(out/(name+'.stderr')).write_text(result.stderr)
  ans=json.loads(result.stdout);assert result.returncode==0 and ans['status']==('SAT' if good else 'UNSAT'),(name,result.stdout,result.stderr)
  if not good:
   print('CORE_RESULT',json.dumps({'query':name,'qualifying':0,'status':'UNSAT','native':ans,'cnf_sha256':hashlib.sha256(cnf.read_bytes()).hexdigest(),'certificate_sha256':hashlib.sha256(cert.read_bytes()).hexdigest()}),flush=True)
   continue
  ss=cert.read_text().split();assert ss[0]=='v';vals={int(s) for s in ss[1:] if int(s)}
  assert all((i in vals)!=(-i in vals) for i in range(1,n+1));assert all(any(v in vals for v in c) for c in clauses)
  chosen=[i for i in vals if i>0];assert len(chosen)==1 and chosen[0] in good
  w=metrics(tuple(rows[chosen[0]-1]['abc']),F(rows[chosen[0]-1]['nu']));assert query(w)
  (out/(name+'.witness.json')).write_text(json.dumps(w,indent=2))
  print('CORE_RESULT',json.dumps({'query':name,'qualifying':len(good),'status':'SAT','native':json.loads(result.stdout),'witness':w,'cnf_sha256':hashlib.sha256(cnf.read_bytes()).hexdigest(),'certificate_sha256':hashlib.sha256(cert.read_bytes()).hexdigest()}),flush=True)
if __name__=='__main__':main()
