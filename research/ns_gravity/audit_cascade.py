"""NS-GRAV-17: exact balance-only countermodel; not a Navier–Stokes solution."""
import json, random
from fractions import Fraction as Q
import sympy as S
def check(ok,msg):
    if not ok: raise RuntimeError(msg)
s=S.symbols('s', real=True)
nu,k,c,E0=S.symbols('nu k c E0', positive=True)
w=3*s*s-2*s**3
W=S.integrate(w,(s,0,s))
check(S.expand(W-s**3+s**4/2)==0,'phase integral')
check(w.subs(s,0)==0 and w.subs(s,1)==1 and S.diff(w,s).subs(s,0)==0 and S.diff(w,s).subs(s,1)==0,'phase endpoints')
check(S.simplify(w+w.subs(s,1-s))==1,'phase symmetry')
E=E0*S.exp(-2*c*(s+3*W)); ddt=lambda f:S.diff(f,s)*nu*k*k/c
lo=E*(1-w); hi=E*w
flux=E*(S.diff(w,s)*nu*k*k/c+6*nu*k*k*w*(1-w))
check(S.simplify(ddt(lo)+flux+2*nu*k*k*lo)==0,'low shell')
check(S.simplify(ddt(hi)-flux+8*nu*k*k*hi)==0,'high shell')
check(S.simplify(ddt(E)+2*nu*k*k*(lo+4*hi))==0,'total energy')
check(S.simplify(E.subs({s:1,c:S.log(2)/5})/E0)==S.Rational(1,2),'energy contraction')
check(S.simplify(flux.subs(s,0))==0 and S.simplify(flux.subs(s,1))==0,'flux endpoints')
check(S.expand(S.diff(w,s)-6*s*(1-s))==0,'positive phase rate')
check(S.expand(w-s*s*(3-2*s))==0 and S.expand(1-w-(1-s)**2*(1+2*s))==0,'phase nonnegativity')
a,b,lam,mu,pi=S.symbols('a b lam mu pi', real=True)
check(S.expand(pi-lam*a-mu*b+lam*(a+b)-(pi-(mu-lam)*b))==0,'filter remainder')
rng=random.Random(1706)
for i in range(1000):
    m=rng.randrange(0,20); n=rng.randrange(m+2,m+40); es=[Q(rng.randrange(100),rng.randrange(1,30)) for _ in range(n+1)]; rates=[Q(rng.randrange(-20,21),rng.randrange(1,10)) for _ in es]; v=Q(rng.randrange(1,10),rng.randrange(1,50)); rates[0]=-sum(rates[1:]); tail=sum(es[m+1:]); z=sum(j*es[j] for j in range(m+1,n+1)); flux0=sum(rates[m+1:]); r=2*v*sum((j-m-1)*es[j] for j in range(m+1,n+1))
    check(r>=0 and flux0-2*v*z+2*v*(m+1)*tail==flux0-r,'rational filter identity')
rows=[]
for n in range(13):
    rows.append(dict(n=n,normalized_time=str(1-Q(1,4**n)),energy=str(Q(1,2**n)),enstrophy=str(2**n),dissipated_energy=str(1-Q(1,2**n))))
print(json.dumps({'exact_cascade':'PASS','stage_energy_ratio':'1/2','stage_enstrophy_ratio':'2','normalized_total_time':'4*log(2)/(15*nu)','rational_tail_controls':1000,'stages':rows,'navier_stokes_solution':False,'nhc_certificate':False},indent=2))
