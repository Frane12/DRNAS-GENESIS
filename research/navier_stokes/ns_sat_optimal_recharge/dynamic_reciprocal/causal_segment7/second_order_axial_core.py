import json,pathlib,subprocess,sys,hashlib
from fractions import Fraction as F
rows=json.loads(pathlib.Path(sys.argv[1]).read_text()); out=pathlib.Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
assert len(rows)==40
def atan(x,n):
 s=sum(((-1)**i*x**(2*i+1)/F(2*i+1) for i in range(n)),F(0));t=s+(-1)**n*x**(2*n+1)/F(2*n+1);return min(s,t),max(s,t)
a=atan(F(1,5),8);b=atan(F(1,239),4);assert F(333,106)<16*a[0]-4*b[1] and 16*a[1]-4*b[0]<F(355,113)
lo,hi=F(113,355),F(106,333)
def bound(poly):
 a=b=F(0)
 for n,c in poly.items():
  A,B=c*lo**int(n),c*hi**int(n);a+=min(A,B);b+=max(A,B)
 return a,b
def row(r):
 q,f,j=F(r['q']),F(r['qprime']),F(r['qsecond'])
 assert F(r['U']['j'])-F(r['V']['j'])==j
 assert F(r['U']['a'])-F(r['V']['a'])==f
 assert F(r['soft']['parts']['p'][0])+F(r['soft']['parts']['v'][0])==F(r['soft']['Bp'])
 r=dict(r);r['bp']=bound({1:-2*f,2:4*q*q});r['bpp']=bound({1:-2*j,2:12*q*f,3:-16*q**3});r['Sprime']=bound({k:F(v) for k,v in r['soft']['raw']['Sprime'].items()})
 return r
rows=[row(r) for r in rows]
active=lambda r:F(r['H'])>0 and r['bp'][0]>0 and r['Sprime'][0]>0
queries={'positive_S_and_b_and_negative_curvature':lambda r:active(r) and r['bpp'][1]<0,
'positive_S_and_b_and_positive_curvature':lambda r:active(r) and r['bpp'][0]>0,
'negative_curvature_nonpositive_critical_stock':lambda r:F(r['H'])>0 and r['bpp'][1]<0 and r['Sprime'][1]<=0,
'indeterminate_curvature':lambda r:r['bpp'][0]<=0<=r['bpp'][1]}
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
 print('CORE_RESULT',json.dumps(info,default=str),flush=True)
