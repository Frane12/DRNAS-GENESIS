"""EXIT65: full R3 moment bounds, interval-supported, not formal verification."""
import sys,json
from pathlib import Path
from fractions import Fraction
import sympy as sp
from mpmath import iv
iv.dps=35
I=iv.mpf
U=lambda x:x.b
def minup(xs):return min([U(x) for x in xs],key=float)
x=sp.Matrix(sp.symbols('x y z'));e=[sp.eye(3)[:,i] for i in range(3)]
cs=[sp.Matrix([0,0,0]),sp.Matrix([1,0,0]),sp.Matrix([0,1,1])]
B,V=sp.symbols('B V');pairs=[]
for i in range(3):
 for j in range(i,3):
  def q(i,j,b):
   d=(cs[i]-cs[j])*V
   return x.cross(x.dot(d.cross(e[i]))*((b*x-d).cross(e[j]))+V*((e[i].cross(x)).cross(e[j])))
  qij=q(i,j,B)+(q(j,i,1-B) if i!=j else sp.zeros(3,1));polys=[]
  for v in qij:
   pp=sp.Poly(v,*list(x),B,V);co={}
   for exp,c in pp.terms():co.setdefault(exp[:3],[]).append((exp[3],exp[4],int(c)))
   polys.append(co)
  pairs.append((i,j,polys))
terms={}
for gi,(_,_,pg) in enumerate(pairs):
 for hi,(_,_,ph) in enumerate(pairs[:gi+1]):
  d={}
  for a,b in zip(pg,ph):
   for m,cm in a.items():
    for n,cn in b.items():
     ex=tuple(p+q for p,q in zip(m,n));sg=(-1)**sum(n)
     for pb,pv,c in cm:
      for qb,qv,cc in cn:
       key=(ex,pb,pv,qb,qv);d[key]=d.get(key,0)+sg*c*cc
  terms[gi,hi]=[(ex,pb,pv,qb,qv,c) for (ex,pb,pv,qb,qv),c in d.items() if c]
SIG=[I(1),I(1),I(3)/2];C=[[int(t) for t in c] for c in cs];nu=I(2)/25
def gram_data(t):
 b=[s*s+2*nu*t for s in SIG];data=[]
 for i,j,p in pairs:
  ll=b[i]+b[j];v=1/ll;beta=b[i]*v;dc=[C[i][k]-C[j][k] for k in range(3)]
  amp=(I(1)/5)**2*SIG[i]**3*SIG[j]**3*v**I('1.5')*iv.exp(-sum(a*a for a in dc)*v/2)
  center=[(b[j]*C[i][k]+b[i]*C[j][k])*v for k in range(3)]
  data.append((b[i]*b[j]*v,center,amp,[I(1),beta,beta**2],[I(1),v,v**2]))
 return data
def gram(data,alpha):
 total=I(0)
 for (g,h),ts in terms.items():
  bg,cg,ag,bp,vp=data[g];bh,ch,ah,bq,vq=data[h];d=bg+bh-2*alpha
  assert d.a>0
  dc=[cg[k]-ch[k] for k in range(3)];ms=[]
  for z in dc:
   mm=[I(1),z/d]
   for j in range(1,6):mm.append(z/d*mm[-1]-j/d*mm[-2])
   ms.append(mm)
  p=I(0);bymom={}
  for ex,b1,v1,b2,v2,c in ts:
   bymom[ex]=bymom.get(ex,I(0))+c*bp[b1]*vp[v1]*bq[b2]*vq[v2]
  for ex,v in bymom.items():p+=v*ms[0][ex[0]]*ms[1][ex[1]]*ms[2][ex[2]]
  total+=(1 if g==h else 2)*ag*ah*d**I('-1.5')*iv.exp(-sum(z**2 for z in dc)/(2*d))*p
 assert total.b>=0
 return U(total)
def heat_mom(t):
 out=[]
 for j in range(3):
  moment=[iv.sqrt(8/iv.pi),I(3),8*iv.sqrt(2/iv.pi)][j]
  out.append(U(sum((I(1)/5)*s**3*(s*s+2*nu*t)**(-I(j+4)/2)*iv.pi/4*moment for s in SIG)))
 return out
def make_grams(n):
 arr=[];alphas=[I('0.2'),I('0.3'),I('0.4')]
 for i in range(n):
  l=I(12)*i/(5*n);h=I(12)*(i+1)/(5*n);t=I([l.a,h.b]);data=gram_data(t)
  row=[gram(data,a) for a in alphas];arr.append(row)
  if i%20==0:print('GRAM',i,'/',n,flush=True)
 return alphas,arr
def main(n=120):
 alphas,grams=make_grams(n);dt=I(12)/(5*n)
 pref=[1/iv.sqrt(2),1/(2*iv.sqrt(2)),3/(4*iv.sqrt(2))]
 cf=[[[U(iv.sqrt(pref[j]*(alpha+2*nu*dt*age)**(-I(2*j+1)/2))) for age in range(n)] for alpha in alphas] for j in range(3)]
 sg=[[U(iv.sqrt(g)) for g in row] for row in grams];d1=[];H=[]
 for i in range(n):
  H.append(heat_mom(dt*i))
  d1.append([U(dt*sum(minup([sg[k][a]*cf[j][a][max(0,i-k-1)] for a in range(len(alphas))]) for k in range(i+1))) for j in range(3)])
 kap=U(1/iv.sqrt(2*iv.exp(1)*nu))
 w=[U(2*iv.sqrt(dt))]+[U(2*dt/(iv.sqrt(dt*k)+iv.sqrt(dt*(k-1)))) for k in range(1,n)]
 def heat_convolve(fs,i):return U(kap*sum(w[i-k]*fs[k] for k in range(i+1)))
 D=[];Z=[];Y=[];F=[];gam=[];fD=[[],[]];fZ=[[],[]];fY=[];intD=[I(0),I(0)];intZ=I(0);intY=I(0)
 for i in range(n):
  h0,h1,h2=H[i];d0,d_1,d_2=d1[i]
  fD[0].append(U(h0*d0+d0*d0/2));fD[1].append(U(h1*d0+h0*d_1+d0*d_1))
  intD[0]=U(intD[0]+dt*(h1*d0+h0*d_1+d0*d_1))
  intD[1]=U(intD[1]+dt*(h2*d0+2*h1*d_1+h0*d_2+d0*d_2+d_1*d_1))
  D.append([minup([intD[j],heat_convolve(fD[j],i)]) for j in range(2)])
  e0,e1=D[i]
  fZ[0].append(U(h0*e0));fZ[1].append(U(h1*e0+h0*e1));intZ=U(intZ+dt*(h1*e0+h0*e1));Z.append([minup([intZ,heat_convolve(fZ[0],i)]),heat_convolve(fZ[1],i)])
  z0,z1=Z[i];fY.append(U(d0*e0+h0*z0));intY=U(intY+dt*(d0*e1+d_1*e0+h1*z0+h0*z1));Y.append(minup([intY,heat_convolve(fY,i)]));y0=Y[i];v0=U(h0+d0+e0+z0)
  F.append(U(e0**2/2+(d0+e0)*z0+z0**2/2+v0*y0+y0**2/2))
  aa=nu-I(1)/2*I('0.0015')-I('0.0001');gam.append(U((v0+y0)**2/(4*aa)))
 def rational(x):
  sign,man,ex,bc=x._mpi_[1];return Fraction((-1 if sign else 1)*man)*(Fraction(2)**ex)
 def ceilstr(x):
  q=rational(x)*10**12;m=-(-q.numerator//q.denominator);return f'{m//10**12}.{m%10**12:012d}'
 rows=[]
 for i in range(n):
  rows.append(dict(t_end=ceilstr(dt*(i+1)),H=[ceilstr(x) for x in H[i]],d1=[ceilstr(x) for x in d1[i]],d2=[ceilstr(x) for x in D[i]],z=[ceilstr(x) for x in Z[i]],y=ceilstr(Y[i]),F=ceilstr(F[i]),gamma_old=ceilstr(gam[i]),G_alpha=[ceilstr(x) for x in grams[i]]))
 intF=U(dt*sum(F));intG=U(dt*sum(gam));out=dict(n=n,A=.2,nu=.08,T=2.4,method='full R3 interval-supported Gram + heat convolution; not formally verified',int_F_upper=ceilstr(intF),int_Gamma_old_upper=ceilstr(intG),last=rows[-1],rows=rows)
 Path(__file__).with_name(f'bound_{n}.json').write_text(json.dumps(out,indent=2));print(json.dumps({k:v for k,v in out.items() if k!='rows'},indent=2),flush=True)
if __name__=='__main__':main(int(sys.argv[1]) if len(sys.argv)>1 else 120)
