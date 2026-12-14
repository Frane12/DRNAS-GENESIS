"""Independent rational product-clock application and archive structural/sample replay.
Run: python check49.py [directory containing audit49_<id>.zip]
No new DNS, no independent full Fourier residual reconstruction.
"""
from fractions import Fraction as F
from math import factorial,isqrt
import json,sys,hashlib,zipfile
from pathlib import Path
D=10**18
p,ph,nu,A=F(333,106),F(355,113),F(2,25),F(1,5)
def rootup(x):return F(isqrt(x.numerator*D*D//x.denominator)+1,D)
def up(x):return F(-(-x.numerator*D//x.denominator),D)
d=F(13,4); z=F(3,2)/d
exp_hi=sum((-z)**k/F(factorial(k)) for k in range(19))
B=2*A*A*F(3,2)**3*(2*ph/d)*rootup(2*ph/d)*exp_hi/d**2
U=up(F(7,2)*A*A*ph*rootup(ph)+B)
G=up(F(20,3)*A*A*ph*rootup(ph)+(7/d-3/d**2)*B)
W=U*G; C4=1/(72900*p*p); Wcrit=F(256,27)*nu**4/C4
amax=F(767,1000); assert W*(amax/A)**4 < Wcrit
checks=0
for n in range(1,201):
 theta=F(n,50); t0=max(F(1),3*theta/4)
 for j in range(1,101):
  t=F(j,10)+1
  assert theta*t**3-t**4-1 <= theta*t0**3-t0**4-1
  checks+=1
w=F(999,1000)*(2*nu)**4*(2*p)**2
r=F(9,8)**8; delta=F(16,9)
assert r*w<W and C4*r*w/nu**4 < (2-delta)**4
assert w/(2*p)**2 < (2*nu)**4
assert 9-delta*9/2==1 and -9+delta*9/2*F(9,8)==0
assert 9*(1-F(8,9))==1 and -1+F(9,8)*F(8,9)==0
T=U*U/(4*nu*w*r); assert T<32
out={'clock':{'U_upper':str(U),'G_upper':str(G),'W_upper':str(W),'Wcrit_lower':str(Wcrit),'A_max':str(amax),'W_at_Amax_over_Wcrit_upper':float(W*(amax/A)**4/Wcrit),'target':str(w),'r':str(r),'delta':str(delta),'theta4_at_rw_upper':str(C4*r*w/nu**4),'time_upper_exact':str(T),'time_upper_decimal':float(up(T)),'safe_time':32,'rational_scalar_controls':checks,'identity_coefficient_defect':0}}
base=Path(sys.argv[1]) if len(sys.argv)>1 else Path('/mnt/data')
expected={16743435000:'b902e8a54b1e07354154d0557fe97b6ed786d23ae161d77d51712b1cdb2d68c1',16742560255:'f29603b13b037f8969f0a5d48e54a0c1a700802dc62f2f87e75856d94baf4fc9',16739319862:'16deb86528b1cad940f2f60a1e99b8054ee6290d649a608892d6f9d022604ff7',16739608310:'802d1a7d6f3c73e221468f51dc91a691b9653b99a9aab9cc84f0261cb597ef87',16737629962:'5c2de0bf1e05f4d8f1ee07a97be960df6ab920f5549479a5bab60dc148501a53',16732671973:'44685758f9459d90842f45c020aa942431a1c5f8c242992428fe7764930b57cd',16731691031:'a4db5cabbb00f4f051ccfc88ffc6c126a80ec14e4a71bf13527938df393cade7'}
raw_expected={16743435000:'96c7c7f76be2250b6b5991a1b43273cbf46fbe62b01c457782458b4298da05b6',16742560255:'f7c9b95232349b72b1f37d5304bba71eca8d6d426a52a5cdee867e564af7a4da',16739319862:'a666c127c2f64015af332f04c6110002d48d811a3beb2adbe88a31f36635ff5c'}
archives={}; hs=[]; samples={}
for i,digest in expected.items():
 path=base/f'audit49_{i}.zip'; raw=path.read_bytes(); assert hashlib.sha256(raw).hexdigest()==digest
 with zipfile.ZipFile(path) as zz:
  assert zz.testzip() is None
  archives[str(i)]={'zip_sha256':digest,'members':{n:hashlib.sha256(zz.read(n)).hexdigest() for n in zz.namelist()}}
  if i in raw_expected:
   data=zz.read(zz.namelist()[0]); assert hashlib.sha256(data).hexdigest()==raw_expected[i]; x=json.loads(data)
   parts=x['parts']; tr=x['trace']; rows=x['rows']; n=len(tr); assert F(x['through'])==F(n,parts)
   assert rows[0]['start']=='1519b11ea71239940b371530d73e72601a846a18bf633481e99b7b9d30598198'
   assert all(a['end']==b['start'] for a,b in zip(rows,rows[1:]))
   assert all(row['j']==k+1 for k,row in enumerate(rows)); assert len(x['support'])==x['budget']
   assert F(x['h'])==F(25,576) and x['case']['seed']==417150 and F(x['case']['nu'])==F(1,200)
   for k,t in enumerate(tr):
    assert (t['cell'],t['index'])==(k//parts+1,k%parts+1)
    assert 0<=F(t['a'])<=F(t['A']) and 0<=F(t['b'])<=F(t['B'])<F(t['R'])
   neg=next((k for k,t in enumerate(tr) if F(t['hi'])>=0),n)
   assert F(x['negative'])==F(neg,parts)
   assert F(x['time'])==F(n,parts)*F(x['h']) and F(x['negative_time'])==F(neg,parts)*F(x['h'])
   assert x['failed']==[n//parts+1,n%parts+1] and F(x['terminal_b'])==F(tr[-1]['b'])
   hs.append({'id':i,'budget':x['budget'],'parts':parts,'trace_records':n,'through':x['through'],'negative':x['negative'],'time':float(F(x['time']))})
  elif 'exposure_samples.json' in zz.namelist():
   x=json.loads(zz.read('exposure_samples.json')); s=json.loads(zz.read('summary.json')); assert len(x)==97
   samples[(s['n'],s['refine'])]=x
keys=['rho','F','Drho','Fplus_local','Fminus_local','Dmag','Ddir','weighted_full_positive']
def diff(a,b,k):return max(abs(x[k]-y[k]) for x,y in zip(a,b))/max(1e-8,max(abs(y[k]) for y in b))
def trap(t,v):return sum((b-a)*(x+y)/2 for a,b,x,y in zip(t,t[1:],v,v[1:]))
a,b,c=[samples[k] for k in [(96,1),(96,2),(128,1)]]
assert all([x['t'] for x in y]==[x['t'] for x in c] for y in (a,b))
ex=[]
for k,x in samples.items():
 t=[r['t'] for r in x]; rho=[r['Z']/r['E'] for r in x]; I=trap(t,[r['F']/r['E'] for r in x]); Ip=trap(t,[r['Fplus_local']/r['E'] for r in x]); Im=trap(t,[r['Fminus_local']/r['E'] for r in x])
 ex.append({'n':k[0],'refine':k[1],'samples':len(x),'max_F_split_defect':max(abs(r['F']-(r['Fplus_local']-r['Fminus_local'])) for r in x),'max_D_split_defect':max(abs(r['D']-r['Dmag']-r['Ddir']) for r in x),'max_rho_defect':max(abs(r['rho']-rr) for r,rr in zip(x,rho)),'rho_change':rho[-1]-rho[0],'signed_integral':I,'positive_integral':Ip,'negative_integral':Im,'trapezoid_defect':abs(rho[-1]-rho[0]-I),'positive_F_samples':sum(r['F']>0 for r in x)})
out.update(archives=archives,H12=hs,exposure=ex,coupling_space={k:diff(a,c,k) for k in keys},coupling_time={k:diff(a,b,k) for k in keys})
print(json.dumps(out,indent=2));Path(__file__).with_name('summary49.json').write_text(json.dumps(out,indent=2)+'\n')
