"""Exact rational Fourier-splitting energy restart for SYNTHESIS49.
No DNS, no finite-mode approximation, no numerical PDE residual.
Python standard library only. Rational bounds, upward rounding at 10^-12.
"""
from fractions import Fraction as F
import json
from pathlib import Path
p,ph=F(333,106),F(355,113)
nu,A=F(2,25),F(1,5)
U0=F(823,1000); G0=F(1566,1000)
# The two rational upper moment bounds are imported from check49.py/summary.json.
assert F(822877022875173007,10**18)<U0
assert F(1565871544135550137,10**18)<G0
Wcrit=691200*p*p*nu**4
assert U0*G0<Wcrit
# Orthogonal Gaussian vector potential axes, and symmetrized projected convection.
B=F(732,1000); c=F(3175,100000)
assert B*B>A*A*(2+F(27,8)**2)
assert 4*c*c*(2*p)**3>1
w=F(999,1000)*(2*nu)**4*(2*p)**2
r=F(9,8)**8
assert w*r/(72900*p*p*nu**4)<F(2,9)**4
assert w/(2*p)**2<(2*nu)**4
assert w<Wcrit
scale=10**12

def up(x): return F(-(-x.numerator*scale//x.denominator),scale)

def run(c,steps=80):
 u,I=U0,F(0); dt=F(1,4); rows=[]; total=0
 for n in range(1,steps+1):
  I+=dt*u
  coeff=4*ph*(B+c*I)**2/5
  best,cut=u,F(0)
  for j in range(1,101):
   R=F(j,100); L=coeff*R**5; x=2*nu*R*R*dt
   # e^(-x) <= 1-x+x^2/2 (Taylor remainder negative for x>=0).
   if L<u:
    candidate=L+(u-L)*(1-x+x*x/2)
    if candidate<best: best,cut=candidate,R
   total+=1
  new=up(best)
  assert new<=u
  u=new
  bound=n*dt+u*u/(4*nu*w*r)
  rows.append({'t':str(n*dt),'U_upper':str(u),'integral_U_upper':str(I),'cutoff':str(cut),'exit_upper':str(bound),'exit_decimal':float(bound)})
 return {'checks':total,'rows':rows,'best':min(rows,key=lambda a:F(a['exit_upper']))}

sharp=run(c); baseline=run(2*c)
assert F(sharp['best']['exit_upper'])<23
assert F(baseline['best']['exit_upper'])<24
summary={'scope':'analytic R3 bounds conditional on stated initial data and proven SYNTHESIS48/49 lemmas; no DNS','U0':str(U0),'G0':str(G0),'w':str(w),'r':str(r),'B':str(B),'c':str(c),'old_safe_time':32,'symmetrized':sharp,'unsymmetrized_control':baseline}
Path(__file__).with_name('results53.json').write_text(json.dumps(summary,indent=2)+'\n')
print('sym',sharp['best'],'control',baseline['best'],'rational cutoff evaluations',sharp['checks']+baseline['checks'])
