"""CORE exact rational four-label full-NS initial jet; no Stokes approximation.
Run ν=1 symbolic rational checks. Any ν>0 by same Hermite construction."""
import sympy as s
import json
from pathlib import Path
x=s.symbols('x');v1=s.Matrix([1,-1,0]);v2=s.Matrix([1,1,-2]);v3=s.Matrix([1,1,1])
w=[v1+2*v3,-v1+2*v3,v2+3*v3,-v2+3*v3]
a=[v1-s.Rational(5,6)*v3,-v1-s.Rational(5,6)*v3,s.Rational(1,3)*v2-s.Rational(5,9)*v3,-s.Rational(1,3)*v2-s.Rational(5,9)*v3]
ar=[-v1+s.Rational(1,6)*v3,v1+s.Rational(1,6)*v3,-s.Rational(1,3)*v2+s.Rational(1,9)*v3,s.Rational(1,3)*v2+s.Rational(1,9)*v3]
G=sum((z*z.T for z in w),s.zeros(3))/8
def sym(m):return (m+m.T)/2
def check(a):
 B=sum((sym(z*y.T) for z,y in zip(w,a)),s.zeros(3))/4
 I=sum(((z.dot(y)/z.dot(z))*z*z.T for z,y in zip(w,a)),s.zeros(3))/4
 O=B-I
 def diag(M):return [(z.T*M*z)[0]/z.dot(z) for z in [v1,v2,v3]]
 A=s.Matrix([[s.diff(x**j,x,d).subs(x,i) for j in range(12)]for i in range(1,5) for d in (0,1,2)])
 assert A.det()!=0
 P=[]
 for k in range(3):
  b=[]
  for z,y in zip(w,a):
   Sw=s.Matrix([z[1]*z[2],z[0]*z[2],z[0]*z[1]])
   b+=[z[k],0,y[k]-Sw[k]]
  z=A.inv()*s.Matrix(b);P.append(s.expand(sum(z[j]*x**j for j in range(12))))
 for i in range(1,5):
  z=s.Matrix([p.subs(x,i) for p in P]);Sw=s.Matrix([z[1]*z[2],z[0]*z[2],z[0]*z[1]]);lap=s.Matrix([s.diff(p,x,2).subs(x,i) for p in P])
  assert z==w[i-1] and Sw+lap==a[i-1]
 return dict(m_prime=[str(z.dot(y)) for z,y in zip(w,a)],G=str(G),G_eigen=list(map(str,diag(G))),B=str(B),fixed_diag=list(map(str,B.diagonal())),principal=list(map(str,diag(B))),intensity_principal=list(map(str,diag(I))),angle_principal=list(map(str,diag(O))),I=str(I),O=str(O),hermite_rank=A.rank(),scalar_vorticity_polys=list(map(str,P)))
r=dict(forward=check(a),reverse=check(ar),nu=1,construction="u=(∫G(z) dz, ∫H(x) dx, ∫F(y)dy); curl of compact cutoff times polynomial potential equals u near labels. Actual a=Sω+νΔω at t0. Strict sign persists for smooth local full NS.")
(Path(__file__).parent/'exact_intensity_angle.json').write_text(json.dumps(r,indent=2))
for k in ('forward','reverse'):print(k,{z:r[k][z] for z in ['m_prime','G_eigen','fixed_diag','principal','intensity_principal','angle_principal','hermite_rank']})
