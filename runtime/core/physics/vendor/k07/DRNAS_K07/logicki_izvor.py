"""Reproducible input-removal test, using the saved K06 central branch."""
from pathlib import Path
from math import log, pi, sqrt
import sys,json
from scipy.optimize import brentq

here=Path(__file__).resolve().parent
archive=here/'DRNAS_K06'
sys.path.insert(0,str(archive))
import ew
import istrazivac as k

W,Z=k.W,k.Z
cos2=(W/Z)**2
sin2=1-cos2
A=sqrt(2)*W**2*sin2/pi
lep=[0,k.me,0,k.mm,0,k.mtau]
quarks=[.0013,.0028,.62,.055,k.mt,2.85]
rho,rem=ew.coefficients(W,Z,125.09,lep,quarks)
coeff={
 'leptons':sum(k.closed(m) for m in lep if m),
 'hadrons':k.hadron_kernel(9),
 'rho':-cos2/sin2*rho,
 'finite_rem':rem
}
K=sum(coeff.values())
xs=.1179/(1+.1179*(23/3)/(2*pi)*log(k.mt/Z))/pi
B=cos2/sin2*3*k.mt**2/(8*sqrt(2)*pi**2)*(2.8599*xs+14.594*xs**2)
tau=k.tau
def gf(a,t):return k.gf(a)*sqrt(tau/t)
def residual(a,t):
    F=gf(a,t)
    return a*(1+a*K+F*B)-A*F
def predict(t):
    return 1/brentq(lambda a:residual(a,t),.003,.015,xtol=1e-17)
def counterfactual(inv):
    a=1/inv
    # Solve the K06 equation algebraically for F, then the measured-lifetime relation for t.
    F=a*(1+a*K)/(A-a*B)
    t=tau*(k.gf(a)/F)**2
    assert abs(residual(a,t))<1e-15 and abs(predict(t)-inv)<1e-10
    return {'inverse_alpha':inv,'GF_GeV_minus2':F,'tau_microseconds':1e6*t}
central=predict(tau);alpha=1/central
reference=json.loads((archive/'rezultati.json').read_text())['models']['Q2=9,QCD=2']['inverse']
assert abs(central-reference)<1e-10
F=gf(alpha,tau);tree=1/(A*F)
budget={'tree_at_fixed_solution_GF':tree,**{p:tree*alpha*c for p,c in coeff.items()},'top_QCD':tree*F*B}
assert abs(sum(budget.values())-central)<1e-10
raw_tree=1/brentq(lambda a:a-A*gf(a,tau),.003,.015)
# Bound d ln(tau)/da throughout the whole root bracket. The other terms are strictly negative.
phase=1-8*(k.me/k.mm)**2-12*(k.me/k.mm)**4*log((k.me/k.mm)**2)+8*(k.me/k.mm)**6-(k.me/k.mm)**8
d=(pi**2-25/4)/(2*pi)
upper=.015
bound=d/(phase-d*upper)-2/upper
assert bound<0 and K>0 and B>0 and A-upper*B>0
scales=[.99,1,1.01]
data={'central':central,'independent_replay_from_archive':reference,'raw_tree_self_consistent':raw_tree,
      'A':A,'K':K,'B':B,'monotonic_log_derivative_upper_bound':bound,'additive_budget':budget,
      'lifetimes_at_fixed_masses':[counterfactual(v) for v in [130.,central,140.]],
      'forward_variations':[{'tau_scale':s,'inverse_alpha':predict(tau*s)} for s in scales]}
(here/'rezultati_K07.json').write_text(json.dumps(data,indent=2)+'\n')
print(json.dumps(data,indent=2))
