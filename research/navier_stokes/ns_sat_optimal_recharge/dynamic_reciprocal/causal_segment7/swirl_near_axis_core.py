import json,pathlib,subprocess,sys,hashlib
from fractions import Fraction as F
rows=json.loads(pathlib.Path(sys.argv[1]).read_text()); out=pathlib.Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
assert len(rows)==48
# Exact interval bounds using only 3<pi<22/7. Q0 lower/upper conservative.
def good(r):
 l,e=F(r['lambda']),F(r['eps'])
 assert F(r['H'])==F(1,2)-F(1,1000)*(F(219,16)+l*l+e*e/2)
 assert F(r['pU'][0][0])==F(2,3) and F(r['pV'][0][0])==0
 assert F(r['pU'][1][0])==4*e/5 and F(r['pV'][1][0])==-4*e/5
 lo=F(13,4)-F(6,3)-F(2,9)
 hi=F(13,4)-F(42,22)
 omega=2*l*l/3
 lower=omega-hi-4*e*e/9
 upper=omega-lo
 assert (lower>0)==(l>=2) and (upper<0)==(l<2)
 return lower>0
queries={
'zero_angle_rotation_dominates':lambda r:good(r) and F(r['eps'])==0 and F(r['H'])>0,
'near_axis_rotation_dominates':lambda r:good(r) and 0<F(r['eps'])<=F(1,100) and F(r['H'])>0,
'asymmetric_rotation_dominates':lambda r:good(r) and F(r['eps'])>=F(1,2) and F(r['H'])>0,
'no_rotation_domination_if_lambda_ge2':lambda r:not good(r) and F(r['lambda'])>=2,
}
n=len(rows);bits=(n-1).bit_length();N=n+bits;dom=[tuple(range(1,n+1))]
for i in range(1,n+1):dom.extend((-i,(n+j+1)*(1 if ((i-1)>>j)&1 else -1)) for j in range(bits))
for name,fun in queries.items():
 ids=[i+1 for i,r in enumerate(rows) if fun(r)];gset=set(ids);cl=dom+[(-i,) for i in range(1,n+1) if i not in gset]
 cnf=out/(name+'.cnf');cert=out/(name+'.cert');cnf.write_text(f'p cnf {N} {len(cl)}\n'+''.join(' '.join(map(str,c))+' 0\n' for c in cl))
 res=subprocess.run([sys.executable,'runtime/core/run.py',str(cnf),str(cert),'--seconds','15','--audit-seconds','20','--mode','default'],text=True,capture_output=True,timeout=60)
 ans=json.loads(res.stdout);assert res.returncode==0 and ans['status']==('SAT' if ids else 'UNSAT')
 info=dict(query=name,qualifying=len(ids),status=ans['status'],native=ans,cnf_sha256=hashlib.sha256(cnf.read_bytes()).hexdigest(),certificate_sha256=hashlib.sha256(cert.read_bytes()).hexdigest())
 if ids:
  ss=cert.read_text().split();vals={int(s) for s in ss[1:] if int(s)}
  assert ss[0]=='v' and all((i in vals)!=(-i in vals) for i in range(1,N+1)) and all(any(v in vals for v in c) for c in cl)
  chosen=[i for i in vals if 0<i<=n];assert len(chosen)==1 and chosen[0] in gset and fun(rows[chosen[0]-1]);info['witness']=rows[chosen[0]-1]
 print('CORE_RESULT',json.dumps(info),flush=True)
