import json
from pathlib import Path
root=Path(__file__).resolve().parent
cat=json.loads((root/'catalog84.json').read_text())
rules=[
('oscillator','E_n=hbar*omega*(n+s)','fixed oscillator spectrum; s is a common shift','Does not establish absolute vacuum energy'),
('statistical_physics','p_n(E_n+C)=p_n(E_n)','C independent of n; normalized canonical distribution at T>0','A parameter-dependent common shift can affect generalized forces'),
('statistical_physics','<E>=hbar*omega*(s+1/expm1(hbar*omega/kT))','oscillator, canonical ensemble','The zero-point term is not radiated thermal energy'),
('vacuum','u_0(s,p)=hbar*c*Gamma(4/p)/(2*pi^2*p*s^4)','free electromagnetic modes, regulator exp(-(s*k)^p), p>0','Regulated absolute density depends on regulator; no gravitational prediction'),
('casimir','t=pi*s/a; R_p(x)=exp(-x^p)','ideal parallel perfect conductors; T=0; fixed physical cutoff s','Not a model of finite real conductivity'),
('casimir','E*a^3/(hbar*c)=pi^2/2*(sum_prime int_n^infty q^2*R_p(t*q)dq-int_0^infty q^3*R_p(t*q)dq)','two transverse polarizations except one at n=0; same bulk regulator; ideal plates','Finite cutoff difference is not universal'),
('casimir','P*a^4/(hbar*c)=-pi^2/2*(sum n^3*R_p(t*n)-int_0^infty q^3*R_p(t*q)dq)','pressure from derivative at fixed physical s; same premises','Differentiating at fixed dimensionless t at nonzero cutoff changes result'),
('symbolic','sum_{n>=1} n^3*q^n=q*(1+4*q+q^2)/(1-q)^4','|q|<1; apply q*d/dq three times to q/(1-q)','Finite part alone not a general proof of regulator independence'),
('casimir','lim_{t->0}(sum n^3*exp(-t*n)-6/t^4)=1/120','exponential regulator; analytic expansion','Not a Yang-Mills gap bound'),
('casimir','P_ideal=-pi^2*hbar*c/(240*a^4)','zero temperature infinite perfect parallel conductors','No universal formula for arbitrary geometry/materials'),
('transfer','I=int_0^infty x^3/(exp(x)-1) dx; P_ideal*a^4/(hbar*c)=-I/(16*pi^2)','Planck and ideal Lifshitz kernels; changes of variables','Common integral does not prove shared microscopic thermal mechanism'),
('transfer','P_ideal(a)=-u_blackbody(T_star); T_star=hbar*c/(2*a*kB)','ideal zero-T Casimir pressure and 3D thermal photon energy density','T_star is a mathematical scale, not physical temperature of vacuum; thermal pressure=u/3'),
('numerics','fit y(t)=b0+sum b_j*t^j; rank by training leave-one-out','restricted candidate exponents 1..6; holdout smaller t','Numerical extrapolation is not rigorous continuum proof')]
for i,(g,f,r,b) in enumerate(rules,1):cat.append(dict(id=f'YM85-{i:02d}',group=g,formula=f,requires=r,forbidden_inference=b,status='IMPLEMENTED',source='YM85 vacuum85.py / README_YM85.md'))
(root/'catalog85.json').write_text(json.dumps(cat,ensure_ascii=False,indent=2)+'\n')
print(len(cat))
