import sys,json,pathlib,zipfile,io,hashlib
from fractions import Fraction as F
data=pathlib.Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(data).hexdigest()=="4124799a41823d55902322216213498017430ddb203e349c53732cc9e47e10e6"
z=zipfile.ZipFile(io.BytesIO(data));raw=z.read('rational_catalog.json');catalog=json.loads(raw)
selected=[x for x in catalog if F(x['H'])>0 and F(x['q'])<0 and F(x['qp'])<0 and F(x['db_num_lo'])>0 and all(F(x[k][v])>0 for k in ('full','soft') for v in ('Bp','Bprime','Bnu'))]
assert len(selected)==40
def at(x,n):
 s=sum((-1)**i*x**(2*i+1)/F(2*i+1) for i in range(n));t=s+(-1)**n*x**(2*n+1)/F(2*n+1)
 return min(s,t),max(s,t)
a,b=at(F(1,5),40);c,d=at(F(1,239),20)
pl,ph=16*a-4*d,16*b-4*c
lo,hi=1/ph,1/pl
def add(*args):return [sum(a[i] if i<len(a) else 0 for a in args) for i in range(max(map(len,args)))]
def mul(a,x):return [F(y)*x for y in a]
def square(a,b):return [F(a*a+b*b,2),F(2*a*b),F(0)]
def interval(p):
 s=[(min(v*lo**i,v*hi**i),max(v*lo**i,v*hi**i)) for i,v in enumerate(p)]
 return sum(a for a,b in s),sum(b for a,b in s)
def pack(p):return dict(poly=[str(x) for x in p],preview=[float(x) for x in interval(p)])
rows=[]
for i,x in enumerate(selected):
 b,c,e,f=x['abc'];h=x['h'];Bc=b+e;Cs=c+f+h;q=Cs-Bc;assert q==F(x['q'])
 g1=square(-Bc,Cs);g2=square(b,-c-F(h,2));g3=square(e,-f-F(h,2));diff=square(b-e,-c+f)
 b2=[F(0),F(0),F(4*q*q)];var=add(g1,mul(b2,-1));neg=add(mul(var,F(1,2)),mul(diff,F(1,6)))
 aniso=add([F(0),-2*F(x['qp']),F(0)],mul(add(g1,g2,g3),F(1,3)))
 visc=[F(0),2*F(x['nu'])*(F(x['lapU'])-F(x['lapV'])),F(0)]
 lhs=add(b2,[F(0),-2*F(x['qd']),F(0)])
 rhs=add(mul(b2,F(1,2)),mul(neg,-1),aniso,mul(visc,-1))
 assert lhs==rhs,(lhs,rhs)
 lb,ub=interval(b2);ln,un=interval(neg)
 ratio=[ln/ub,un/lb]
 assert ratio[0]>1 and interval(aniso)[0]>0 and interval(visc)[1]<0 and interval(lhs)[0]>0
 rows.append(dict(index=i,abc=x['abc'],h=h,q=q,b2=pack(b2),variance=pack(var),diff_square=pack(diff),negative=pack(neg),aniso=pack(aniso),visc=pack(visc),bprime=pack(lhs),negative_over_b2=[float(y) for y in ratio],ratio_exact=[str(v) for v in ratio]))
print(json.dumps(dict(catalog_sha=hashlib.sha256(raw).hexdigest(),rows=rows),separators=(',',':')))
