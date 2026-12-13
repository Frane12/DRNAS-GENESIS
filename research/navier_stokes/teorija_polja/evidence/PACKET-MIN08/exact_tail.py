"""Independent exact rational Fourier audit for the 2D3C full NS subclass."""
from fractions import Fraction as Q
import json,argparse
from pathlib import Path
ZERO=(Q(0),Q(0))
def ca(a,b):return(a[0]+b[0],a[1]+b[1])
def cm(a,b):return(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def add(*fs):
 r={}
 for f in fs:
  for k,v in f.items():r[k]=ca(r.get(k,ZERO),v)
 return {k:v for k,v in r.items() if v!=ZERO}
def scale(f,c):return {k:(c*v[0],c*v[1]) for k,v in f.items()}
def mul(a,b):
 r={}
 for k,v in a.items():
  for l,w in b.items():
   j=tuple(x+y for x,y in zip(k,l));r[j]=ca(r.get(j,ZERO),cm(v,w))
 return {k:v for k,v in r.items() if v!=ZERO}
def d(f,j):return {k:cm(v,(0,k[j])) for k,v in f.items()}
def lap(f):return {k:cm(v,(-sum(x*x for x in k),0)) for k,v in f.items()}
def sine(k):return {k:(Q(0),-Q(1,2)),tuple(-x for x in k):(Q(0),Q(1,2))}
def cosine(k):return {k:(Q(1,2),Q(0)),tuple(-x for x in k):(Q(1,2),Q(0))}
def avg(f):
 z=f.get((0,0),ZERO);assert z[1]==0;return z[0]
def prod(*fs):
 r=fs[0]
 for f in fs[1:]:r=mul(r,f)
 return avg(r)
def run(k,nu):
 U=sine((0,1));W=add(sine((1,0)),scale(mul(cosine((1,0)),U),-1),scale(sine((k,0)),Q(1,k*k)))
 Ut=scale(lap(U),nu);Wt=add(scale(mul(U,d(W,0)),-1),scale(lap(W),nu))
 E=(prod(U,U)+prod(W,W))/2
 G=sum(prod(d(f,j),d(f,j)) for f in (U,W) for j in (0,1))
 P=sum(prod(lap(f),lap(f)) for f in (U,W))
 I=-prod(d(U,1),d(W,0),d(W,1))
 Ip=-sum((prod(d(Ut,1),d(W,0),d(W,1)),prod(d(U,1),d(Wt,0),d(W,1)),prod(d(U,1),d(W,0),d(Wt,1))))
 Pp=2*sum(prod(lap(f),lap(ft)) for f,ft in ((U,Ut),(W,Wt)))
 assert (E,G,P,I,Ip,Pp)==(Q(5,8)+Q(1,4*k**4),Q(3,2)+Q(1,2*k*k),Q(5,2),Q(1,4),Q(5,16)-nu+Q(1,4*k*k),Q(3,2)-6*nu-nu*k*k)
 b=(I-nu*P)/G**2;c=E*b/nu;A=E**2*(Ip-nu*Pp)/(nu**2*G**3)
 assert c>0
 # For the fixed nu=1/100 and k>=3, exact bounds follow from the
 # closed formulas: E>=5/8, G<=14/9, Ip-nu*Pp>=nu² k².
 if nu==Q(1,100) and k>=3:
  lower=Q(5,8)**2/Q(14,9)**3
  assert A>=lower*k*k
  assert c<=Q(25,4)
 return dict(k=k,**{name:str(val) for name,val in dict(E=E,G=G,P=P,I=I,Iprime=Ip,Pprime=Pp,b=b,c=c,A=A,cdot=A-4*c*c).items()},A_float=float(A),c_float=float(c))
if __name__=="__main__":
 p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
 rows=[run(k,Q(1,100)) for k in (3,6,12,24,48,96,192,384,768,1536,3072)]
 (a.out/"exact.json").write_text(json.dumps(rows,indent=2));print(json.dumps(rows),flush=True)
 assert Q(rows[-1]["A"])>1000*Q(rows[0]["A"])
