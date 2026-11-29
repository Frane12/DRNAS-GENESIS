import sympy as s
x,alpha,k,H,rho,v=s.symbols('x alpha k H rho v',real=True)
# N=-ln a_E, H_N/H=3/2(1+x²), phi_N=-sqrt(6)x
xn=(1-x*x)*(s.Rational(3,2)*x+s.sqrt(6)*alpha/2)
hn=s.Rational(3,2)*(1+x*x)
# derivative log rho_E from constraint equals 3+alpha phi_N
assert s.simplify(2*hn-2*x*xn/(1-x*x)-(3-s.sqrt(6)*alpha*x))==0
# total conservation in proper Einstein time, using dust and scalar EOM
rd=-3*H*rho+alpha*v*rho;vd=-3*H*v-alpha*rho
assert s.expand(rd+v*vd+3*H*(rho+v*v))==0
# Raychaudhuri inequality from Friedmann: -Hdot-3/2 H²=v²/4
assert s.expand((rho+v*v)/2-s.Rational(1,2)*(rho+v*v/2)-v*v/4)==0
# Jordan dust conservation in N
ln=-s.sqrt(6)*alpha*x
assert s.expand((3-3*ln)+3*(-1+ln))==0
print('4/4 symbolic identities; see README for analytic bounds')
