"""Exact arithmetic in Q(A,i), A²=25/87, A>0. No spectral cut."""
from fractions import Fraction as F
import json
A2=F(25,87);nu=F(1,50)
zr=(F(0),F(0));zc=(zr,zr)
def ra(a,b):return (a[0]+b[0],a[1]+b[1])
def rn(a):return (-a[0],-a[1])
def rs(a,x):return(a[0]*x,a[1]*x)
def rm(a,b):return(a[0]*b[0]+A2*a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def ca(a,b):return(ra(a[0],b[0]),ra(a[1],b[1]))
def cs(a,x):return(rs(a[0],x),rs(a[1],x))
def cm(a,b):return(ra(rm(a[0],b[0]),rn(rm(a[1],b[1]))),ra(rm(a[0],b[1]),rm(a[1],b[0])))
def ci(a):return(rn(a[1]),a[0])
def put(out,k,i,c):
 if c==zc:return
 if k not in out:out[k]=[zc,zc,zc]
 out[k][i]=ca(out[k][i],c)
def lin(*pairs):
 out={}
 for s,u in pairs:
  for k,a in u.items():
   for i,x in enumerate(a):put(out,k,i,cs(x,s))
 return {k:a for k,a in out.items() if any(x!=zc for x in a)}
def L(u):return {k:[cs(x,sum(q*q for q in k)) for x in a] for k,a in u.items()}
def conv(u,v):
 out={}
 for p,a in u.items():
  for q,b in v.items():
   d=zc
   for i in range(3):d=ca(d,cs(a[i],q[i]))
   if d==zc:continue
   k=tuple(p[i]+q[i] for i in range(3))
   for i in range(3):
    if b[i]!=zc:put(out,k,i,ci(cm(d,b[i])))
 return {k:a for k,a in out.items() if any(x!=zc for x in a)}
def proj(u):
 out={}
 for k,a in u.items():
  m=sum(x*x for x in k);d=zc
  for i in range(3):d=ca(d,cs(a[i],k[i]))
  out[k]=[ca(a[i],cs(d,-F(k[i],m))) if m else a[i] for i in range(3)]
 return {k:a for k,a in out.items() if any(x!=zc for x in a)}
def B(u,v):return lin((-1,proj(conv(u,v))))
def inner(u,v):
 out=zr
 for k,a in u.items():
  if k not in v:continue
  for i in range(3):
   b=v[k][i];out=ra(out,ra(rm(a[i][0],b[0]),rm(a[i][1],b[1])))
 return out
u={}
for i in range(3):
 j=(i+1)%3;k=(i+2)%3
 for s in [-1,1]:
  a=[0,0,0];a[k]=s;put(u,tuple(a),i,(zr,(F(0),-F(s,2))))
  a=[0,0,0];a[j]=s;put(u,tuple(a),i,((F(0),F(1,2)),zr))
  for t in [-1,1]:
   a=[0,0,0];a[j]=3*s;a[k]=2*t;put(u,tuple(a),i,(zr,(F(0),-F(s,5))))
N=B(u,u);v=lin((1,N),(-nu,L(u)));Np=lin((1,B(v,u)),(1,B(u,v)));J=lin((1,Np),(-nu,L(v)));Npp=lin((1,B(J,u)),(2,B(v,v)),(1,B(u,J)));K=lin((1,Npp),(-nu,L(J)))
Z=inner(L(u),u);Y=rs(inner(L(u),v),2);Yp=rs(ra(inner(L(v),v),inner(L(u),J)),2);Ypp=rs(ra(rs(inner(L(v),J),3),inner(L(u),K)),2)
Ppp=ra(ra(inner(L(J),N),rs(inner(L(v),Np),2)),inner(L(u),Npp));App=rs(ra(inner(L(v),L(v)),inner(L(u),L(J))),2)
vals=dict(U=inner(u,u),Z=Z,Y=Y,Yp=Yp,Ypp=Ypp,Ypp_P=rs(Ppp,2),Ypp_viscosity=rs(App,-2*nu));assert ra(vals['Ypp_P'],vals['Ypp_viscosity'])==Ypp
print(json.dumps({k:[str(x) for x in v] for k,v in vals.items()},indent=2))
