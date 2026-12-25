#!/usr/bin/env python3
"""Finite exact SAT probe of scalar-balanced positive-stretch fixed support.
Every generated Fourier output, no Galerkin mask, no continuum UNSAT claim.
Two independent integer-complex contractions (advection vs rotational).
Native DRNAS CORE only; separately compare exact finite truth set and certificates."""
from pathlib import Path
from fractions import Fraction as F
import argparse, itertools as it, json, hashlib, subprocess, sys
ROOT=Path(__file__).resolve().parents[5]
CORE=ROOT/'runtime/core/run.py'
ZERO=(0,0); VZERO=(ZERO,)*3
def ga(a,b):return (a[0]+b[0],a[1]+b[1])
def gs(a,b):return (a[0]*b,a[1]*b)
def gm(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def gi(a):return (-a[1],a[0])
def gn(a):return (a[1],-a[0])
def gc(a):return (a[0],-a[1])
def va(a,b):return tuple(ga(x,y) for x,y in zip(a,b))
def dotk(k,v):
 z=ZERO
 for ki,vi in zip(k,v):z=ga(z,gs(vi,ki))
 return z
def cross(a,b):
 return tuple(ga(gm(a[(i+1)%3],b[(i+2)%3]),gs(gm(a[(i+2)%3],b[(i+1)%3]),-1)) for i in range(3))
def plus(a,b):return tuple(x+y for x,y in zip(a,b))
def km(k):return tuple(-x for x in k)
def k2(k):return sum(x*x for x in k)
def coeff(r,i=(0,0,0)):return tuple(zip(r,i))
def proj_num(raw):
 out={}
 for k,v in raw.items():
  n=k2(k)
  if not n:
   assert v==VZERO
   continue
  d=dotk(k,v);z=tuple(ga(gs(x,n),gs(d,-ki)) for x,ki in zip(v,k))
  assert dotk(k,z)==ZERO
  if z!=VZERO:out[k]=z # denominator exactly |k|²
 return out
def b_advection(u):
 r={}
 for p,U in u.items():
  for q,V in u.items():
   k=plus(p,q);w=tuple(gn(gm(dotk(q,U),v)) for v in V)
   r[k]=va(r.get(k,VZERO),w)
 return proj_num(r)
def b_rotation(u):
 omega={k:tuple(gi(x) for x in cross(tuple((j,0) for j in k),v)) for k,v in u.items()}
 r={}
 for p,U in u.items():
  for q,W in omega.items():
   k=plus(p,q);r[k]=va(r.get(k,VZERO),cross(U,W))
 return proj_num(r)
def inner_num(u,b,k):
 return sum(gm(gc(a),c)[0] for a,c in zip(u[k],b.get(k,VZERO)))
def metrics(u,b):
 energy_nl=sum((F(inner_num(u,b,k),k2(k)) for k in u),F(0))
 assert energy_nl==0
 P=sum(inner_num(u,b,k) for k in u)
 norm=lambda v:sum(a*a+c*c for a,c in v)
 E=F(sum(norm(v) for v in u.values()),2)
 Z=sum(k2(k)*norm(v) for k,v in u.items())
 A=sum(k2(k)**2*norm(v) for k,v in u.items())
 return E,Z,A,P
def determinant(a,b,c):
 return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
def phase_states(r1,r2):
 return [VZERO]+[tuple(gm((x,y),(q,0)) for q in r) for r in (r1,r2) for x,y in ((1,0),(-1,0),(0,1),(0,-1))]
def amplitude_states(v):return [VZERO,v,tuple(gs(x,-1) for x in v)]
def panels():
 abc=[(1,0,0),(0,2,0),(1,2,0)]
 yield 'triad_phase_polarization_729',abc,[phase_states((0,0,1),(0,1,0)),phase_states((1,0,0),(0,0,1)),phase_states((0,0,1),(2,-1,0))]
 ks=abc+[(0,0,1),(1,0,1),(0,2,1),(1,2,1),(2,0,1)]
 vv=[coeff((0,0,1)),coeff((1,0,0)),coeff((0,0,0),(0,0,-1)),
     coeff((1,0,0),(0,1,0)),coeff((1,0,-1),(0,1,0)),
     coeff((1,0,0),(0,1,-2)),coeff((2,-1,0),(1,0,-1)),
     coeff((1,0,-2),(0,1,0))]
 yield 'rank3_6mode_729',ks[:6],[amplitude_states(v) for v in vv[:6]]
 yield 'rank3_8mode_6561',ks,[amplitude_states(v) for v in vv]
def make_u(ks,states,choice):
 u={}
 for k,options,i in zip(ks,states,choice):
  v=options[i];assert dotk(k,v)==ZERO
  if v!=VZERO:u[k]=v;u[km(k)]=tuple(gc(x) for x in v)
 return u
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write_cnf(path,n,clauses):
 clauses=sorted(set(clauses),key=lambda c:(len(c),c))
 path.write_text(f'p cnf {n} {len(clauses)}\n'+''.join(' '.join(map(str,c))+' 0\n' for c in clauses))
 return clauses
def main(args):
 assert CORE.is_file(),CORE
 out=Path(args.out);out.mkdir(parents=True,exist_ok=True)
 summary=[]
 for name,ks,states in panels():
  folder=out/name;folder.mkdir()
  assert all(dotk(k,v)==ZERO for k,opts in zip(ks,states) for v in opts)
  index={k:i for i,k in enumerate(ks)}
  index.update({km(k):i for i,k in enumerate(ks)})
  nom=list(index)
  deps={}
  for p in nom:
   for q in nom:
    k=plus(p,q)
    deps.setdefault(k,set()).update([index[p],index[q]])
  for k,i in index.items():deps.setdefault(k,set()).add(i)
  variables=[];n=0;domain=[]
  for opts in states:
   vv=list(range(n+1,n+1+len(opts)));n+=len(vv);variables.append(vv)
   domain.append(tuple(vv))
   domain.extend((-a,-b) for a,b in it.combinations(vv,2))
  nonzero=[tuple(-v[0] for v in variables)]
  choices=list(it.product(*(range(len(x)) for x in states)))
  # Source constraints come from exact advection. Independent reference from rotation.
  # Off-support clauses depend only on the interacting input mode-state variables
  # plus possible receiver activation; no whole-row insertion for this constraint.
  closed_clauses=set();positive_clauses=[];rank_clauses=[];ref=[];masks=[0]*(n+1)
  for j,choice in enumerate(choices):
   select=[variables[i][c] for i,c in enumerate(choice)]
   for v in select:masks[v]|=1<<j
   u=make_u(ks,states,choice)
   a=b_advection(u);b=b_rotation(u);assert a==b,(name,choice)
   E,Z,A,P=metrics(u,a);Eb,Zb,Ab,Pb=metrics(u,b)
   assert (E,Z,A,P)==(Eb,Zb,Ab,Pb)
   active=[k for k in ks if k in u]
   three=any(determinant(*k)!=0 for k in it.combinations(active,3))
   off=sorted(k for k in a if k not in u)
   for k in off:
    closed_clauses.add(tuple(-select[i] for i in sorted(deps[k])))
   if P<=0:positive_clauses.append(tuple(-v for v in select))
   if not three:rank_clauses.append(tuple(-v for v in select))
   ref.append(dict(choice=choice,nonzero=bool(u),Ppositive=Pb>0,closed=not any(k not in u for k in b),rank3=three,P=Pb,E=str(Eb),Z=Zb,A=Ab,off_count=len(off)))
  queries=[
   ('positive_scalar_balance', ['nonzero','Ppositive'],positive_clauses),
   ('closed_support_nonzero', ['nonzero','closed'],list(closed_clauses)),
   ('positive_and_closed', ['nonzero','Ppositive','closed'],positive_clauses+list(closed_clauses))]
  if len(ks)>3:
   queries += [('positive_rank3', ['nonzero','Ppositive','rank3'],positive_clauses+rank_clauses),('positive_rank3_closed',['nonzero','Ppositive','rank3','closed'],positive_clauses+rank_clauses+list(closed_clauses))]
  (folder/'domain.json').write_text(json.dumps(dict(k=ks,states=states,onehot=variables,scope='finite periodic Fourier polynomial and central narrow-packet necessary test only'),indent=2))
  (folder/'independent_reference.json').write_text(json.dumps(ref,separators=(',',':')))
  total=(1<<len(choices))-1
  for query,required,extra in queries:
   cnf=folder/(query+'.cnf');cert=folder/(query+'.cert')
   clauses=write_cnf(cnf,n,domain+nonzero+extra)
   mask=total
   for c in clauses:
    m=0
    for v in c:m|=masks[v] if v>0 else total^masks[-v]
    mask&=m
   expected_mask=sum(1<<j for j,x in enumerate(ref) if all(x[k] for k in required))
   assert mask==expected_mask,(name,query)
   expected_count=expected_mask.bit_count()
   row=dict(panel=name,query=query,variables=n,clauses=len(clauses),exact_rows=len(ref),expected_models=expected_count,expected='SAT' if expected_count else 'UNSAT',cnf_sha256=digest(cnf),independent_bitset_equivalence=True)
   r=subprocess.run([sys.executable,str(CORE),str(cnf),str(cert),'--seconds',str(args.seconds),'--audit-seconds','45','--mode','default'],text=True,capture_output=True,timeout=args.seconds+55)
   (folder/(query+'.core.json')).write_text(r.stdout);(folder/(query+'.stderr')).write_text(r.stderr)
   assert r.returncode==0,(name,query,r.stderr,r.stdout)
   ans=json.loads(r.stdout);status=ans.get('status','UNKNOWN')
   row['native_status']=status;row['native_certificate_kind']=ans.get('certificate');row['solve_s']=ans.get('solve_s');row['audit_s']=ans.get('audit_s')
   if status=='SAT':
    assert expected_count
    ss=cert.read_text().split();assert ss[0]=='v'
    vals={int(v) for v in ss[1:] if int(v)!=0}
    assert all((i in vals) != (-i in vals) for i in range(1,n+1)),vals
    assert all(any(v in vals for v in c) for c in clauses)
    choice=tuple(next(i for i,v in enumerate(vv) if v in vals) for vv in variables)
    u=make_u(ks,states,choice);b=b_rotation(u);E,Z,A,P=metrics(u,b)
    exact=ref[choices.index(choice)]
    assert all(exact[k] for k in required)
    scalar_nu=F(P,1)/(A+F(Z*Z,1)/(2*E)) if P>0 else None
    if scalar_nu is not None:
     a=scalar_nu*Z/E
     assert P-scalar_nu*A==a*Z/2
    witness=dict(choice=choice,E=str(E),Z=Z,A=A,P=P,scalar_balanced_nu=str(scalar_nu),full_active=list(u),generated_outside=[k for k in b if k not in u],full_output_numerator={str(k):v for k,v in b.items()},projection_denominator='|k|^2',all_original_clauses_checked=True)
    (folder/(query+'.witness.json')).write_text(json.dumps(witness,indent=2))
    row['witness']=witness
   elif status=='UNSAT':
    assert expected_count==0
   elif status not in ('UNKNOWN','TIMEOUT','AUDIT_LIMIT','PROVED','THEOREM_APPLIED'):
    raise AssertionError((name,query,ans))
   if cert.exists():row['certificate_sha256']=digest(cert)
   summary.append(row)
   print('CORE_RESULT',json.dumps({k:v for k,v in row.items() if k!='witness'}),flush=True)
   (out/'summary.json').write_text(json.dumps(dict(results=summary,universal_regularity='OPEN',scope='finite Fourier support test only; no full continuous profile or arbitrary time history certified'),indent=2))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--out',required=True);p.add_argument('--seconds',type=int,default=30);main(p.parse_args())
