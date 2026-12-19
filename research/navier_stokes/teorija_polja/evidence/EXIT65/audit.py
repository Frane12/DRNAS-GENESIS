"""Rational replay of positive scalar comparator and independent H1 bound."""
from fractions import Fraction as R
from math import isqrt, factorial
from pathlib import Path
import json
p=Path(__file__).parent
rows=json.loads((p/'bound_120.json').read_text())['rows']; dt=R(1,50); nu=R(2,25); b=R(3,2000); eta=R(1,10000); a=nu-b/2-eta
def up(x,d=10**15):return R(-(-x.numerator*d//x.denominator),d)
def sqrtup(x,d=10**15):return R(isqrt(x.numerator*d*d//x.denominator)+1,d)
def expup(x,n=20):
 assert 0<=x<n+2
 term=R(1);s=term
 for k in range(1,n+1):term*=x/k;s+=term
 return s+term*x/(n+1)/(1-x/(n+2))
def comparator(A):
 r=A/R(1,5);assert 0<=r<=1
 E=R(0);first=None;out=[];intF=R(0);intG=R(0)
 for i,row in enumerate(rows):
  H=R(row['H'][0])*r; B=R(row['d1'][0])*r*r;D=R(row['d2'][0])*r**3;Z=R(row['z'][0])*r**4;Y=R(row['y'])*r**5; M=H+B+D+Z
  F=up(D*D/2+(B+D)*Z+Z*Z/2+M*Y+Y*Y/2); G=up((M+Y)**2/(4*a));intF+=F*dt;intG+=G*dt
  E=up(expup(G*dt)*(E+F*dt))
  if E>=b and first is None:first=i
  out.append([str((i+1)*dt),float(E),float(F),float(G)])
 return dict(A=float(A),integral_F_upper=float(intF),integral_G_upper=float(intG),Y_T=float(E),certified_prefix=float((first if first is not None else len(rows))*dt),first_failed_panel=(first+1 if first is not None else None),trace=out)
piu=R(355,113);pil=R(333,106);d=R(13,4);A=R(1,5)
x=R(3)/(2*d);en=sum((-x)**k/R(factorial(k)) for k in range(13));assert 0<x<1
B=2*A*A*R(3,2)**3*(2*piu/d)*sqrtup(2*piu/d)*en/d**2
U0=up(R(7,2)*A*A*piu*sqrtup(piu)+B);G0=up(R(20,3)*A*A*piu*sqrtup(piu)+(7/d-3/d**2)*B)
nc=R(5375,100000);assert nc**4*3**9*pil**4>16
Amax=R(279,1000);assert nc**4*U0*G0*(Amax/A)**4<nu**4
th=R(716,1000);assert nc**4*U0*G0< (th*nu)**4
G24=up(G0/(1+2*nu*(1-th)*G0/U0*R(12,5)))
threshold=(2*nu)**4*(2*pil)**2
T=(U0*G0/threshold-1)*U0/(2*nu*(1-th)*G0)
T_safe=R(T.numerator//T.denominator+1)
assert U0*G0/(1+2*nu*(1-th)*G0/U0*T_safe)<threshold
h=dict(U0_upper=float(U0),G0_upper=float(G0),UG_upper=float(U0*G0),C_upper=float(nc),A_family_certified=float(Amax),theta_A02_upper=float(th),G_24_upper=float(G24),elementary_chi_exit_T=float(T_safe))
vals=[comparator(R(x)) for x in ['0.05','0.06','0.07','0.08','0.09','0.1','0.12','0.15','0.2']]
res=dict(H1=h,comparators=vals);(p/'audit.json').write_text(json.dumps(res,indent=2));print(json.dumps(dict(H1=h,comparators=[{k:v for k,v in x.items() if k!='trace'} for x in vals]),indent=2))
