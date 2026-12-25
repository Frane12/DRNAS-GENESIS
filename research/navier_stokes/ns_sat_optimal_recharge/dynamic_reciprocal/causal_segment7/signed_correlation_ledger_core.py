"""Exact Fraction tests for scalar signed correlation ledger; selector CNF only."""
from fractions import Fraction as F
import argparse, json, pathlib, subprocess, sys
def verify(n):
 A=2**n;dt=F(1,4**n);z0=F(A);z1=2*z0;nu=F(1)
 ez=dt*(z1+z0)/2;cost=2*nu*ez
 slope=(z1-z0)/dt
 j=slope*(1/(2*z0*z0)-1/(2*z1*z1))
 assert cost*j==F(9,8)
 # four subintervals: exact correlation, weighted stock and energy integral.
 C=[F(0),F(0),F(1),F(0),F(0)]; S=[A*v for v in C]
 zz=[z0+(z1-z0)*F(i,4) for i in range(5)]
 dL=[2*nu*dt/4*(zz[i]+zz[i+1])/2 for i in range(4)]
 dS=[S[i+1]-S[i] for i in range(4)]
 dR=[s+l for s,l in zip(dS,dL)]
 assert sum(dL)==cost and sum(dS)==0 and sum(dR)==cost
 assert sum(max(F(0),C[i+1]-C[i]) for i in range(4))==1
 assert sum(max(F(0),s) for s in dS)==A
 assert sum(dR[:2])-sum(dL[:2])==A
 exposure=sum(dt/4*(S[i]+S[i+1])/2 for i in range(4))
 w=dt
 assert exposure==F(1,4*A) and w*sum(abs(s) for s in dS)==F(2,A)
 return dict(n=n,energy=cost,jplus=j,prefix_peak=F(A),weighted_abs=w*sum(abs(s) for s in dS),exposure=exposure)
def main():
 p=argparse.ArgumentParser();p.add_argument('--out',required=True);p.add_argument('--no-core',action='store_true');a=p.parse_args()
 out=pathlib.Path(a.out);out.mkdir(parents=True,exist_ok=True)
 rows=[verify(n) for n in range(64)]
 assert sum(r['energy'] for r in rows)<6 and sum(r['weighted_abs'] for r in rows)<4 and sum(r['exposure'] for r in rows)<F(1,2)
 (out/'rational_rows.json').write_text(json.dumps([{k:str(v) for k,v in r.items()} for r in rows],indent=2))
 print('EXACT_RATIONAL_ROWS',len(rows),flush=True)
 if a.no_core:return
 # Native CORE as independently verified finite selector regression, not arithmetic proof or infinite theorem.
 n=len(rows);bits=(n-1).bit_length();N=n+bits
 domain=[tuple(range(1,n+1))]
 for i in range(1,n+1):
  domain.extend((-i,(n+j+1)*(1 if ((i-1)>>j)&1 else -1)) for j in range(bits))
 for name,query in [('large_peak_small_episode',lambda r:r['prefix_peak']>=2**32 and r['energy']<=F(3,2**32)),('impossible_negative_energy',lambda r:r['energy']<0)]:
  good=[i+1 for i,r in enumerate(rows) if query(r)]
  clauses=domain+[(-i,) for i in range(1,n+1) if i not in good]
  # Check every one-hot assignment and attached exact arithmetic row.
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
   chosen=[i for i in range(1,n+1) if i in vals];assert len(chosen)==1 and query(verify(chosen[0]-1))
  print('CORE_RESULT',json.dumps(dict(query=name,qualifying=len(good),status=ans['status'],native=ans)),flush=True)
if __name__=='__main__':main()
