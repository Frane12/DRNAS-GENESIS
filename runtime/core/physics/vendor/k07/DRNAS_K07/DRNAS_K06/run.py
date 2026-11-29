import json,math
from scipy.optimize import brentq
from pathlib import Path
import ew
import istrazivac as k
base=Path(__file__).parent
z=91.1875; ab=1/137.0359895
w=z*math.sqrt((1+math.sqrt(1-4*math.pi*ab/(math.sqrt(2)*1.16637e-5*z*z)))/2)
lep=[0,.00051099907,0,.105658389,0,1.77705]
quark=[.062,.083,1.5,.215,175.,4.7]
rho,rem=ew.coefficients(w,z,150,lep,quark)
bench={'w':w,'rho':rho*ab,'rem':rem*ab,'reference_rho':.012013822484982,'reference_rem':.011412292032499}
assert abs(bench['rho']-bench['reference_rho'])<1e-11 and abs(bench['rem']-bench['reference_rem'])<1e-11
print(bench)
def predict(W=k.W,Z=k.Z,mt=k.mt,T=9,order=0,hshift=0):
    lep=[0,k.me,0,k.mm,0,k.mtau]
    # Fixed illustrative light quark masses at EW scale; top pole mass.
    quark=[.0013,.0028,.62,.055,mt,2.85]
    rho,rem=ew.coefficients(W,Z,125.09,lep,quark)
    # Timelike leptonic coefficient at the specified Z, independently of global K05 variables.
    def pol(m):
        r=(m/Z)**2;b=math.sqrt(1-4*r)
        return (-8/3+b*b+b*(3-b*b)/2*(2*math.log1p(b)-math.log(4*r)))/(3*math.pi)
    c=W**2/Z**2
    coeff=sum(pol(m) for m in lep if m)+k.hadron_kernel(T)-c/(1-c)*rho+rem
    coeff+=hshift
    alpha_s=.1179/(1+.1179*(23/3)/(2*math.pi)*math.log(mt/Z))
    xs=alpha_s/math.pi
    qcd_factor=(2.8599*xs if order>=1 else 0)+(14.594*xs**2 if order>=2 else 0)
    def equation(a):
        tree=math.sqrt(2)*k.gf(a)*W**2*(1-c)/math.pi
        correction=c/(1-c)*3*k.gf(a)*mt**2/(8*math.sqrt(2)*math.pi**2)*qcd_factor
        return a*(1+a*coeff+correction)-tree
    a=brentq(equation,.003,.015,xtol=1e-16)
    return {'inverse':1/a,'rho':a*rho,'rem':a*rem,'delta_plus_ew':a*coeff,'delta_plus_top_qcd':c/(1-c)*3*k.gf(a)*mt**2/(8*math.sqrt(2)*math.pi**2)*qcd_factor}
cases={f'Q2={t},QCD={o}':predict(T=t,order=o) for t in (4,9,12) for o in (0,1,2)}
# Local propagation of the five correlated coefficients, at the fixed matching point.
import numpy as np
x=9.;num=.1030*x+.0413*x*x;den=1+2.102*x+.352*x*x-.00294*x**3
gradient=np.array([x/den,x*x/den,-num*x/den**2,-num*x*x/den**2,-num*x**3/den**2])
corr=np.array([[1,.609665,.754960,.539387,-.499537],[.609665,1,.952117,.990155,-.886127],[.754960,.952117,1,.908230,-.761368],[.539387,.990155,.908230,1,-.928354],[-.499537,-.886127,-.761368,-.928354,1]])
g=gradient*np.array([.0015,.0018,.043,.018,.00027])
dK=4*math.pi*math.sqrt(g@corr@g)
spread=lambda kw:(predict(order=2,**kw[0])['inverse']-predict(order=2,**kw[1])['inverse'])/2
unc={'W_only_u':spread([{'W':k.W+.0133},{'W':k.W-.0133}]),'lattice_pade_only_u':spread([{'hshift':dK},{'hshift':-dK}])}
print(cases,unc)
(base/'rezultati.json').write_text(json.dumps({'benchmark':bench,'models':cases,'partial_sensitivities':unc},indent=2))
