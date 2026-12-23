from fractions import Fraction as F
import sympy as s
checks={}
r,d,k=s.symbols('r d k',positive=True)
checks['radial_convolution_integral']=s.integrate(4*s.pi*r*r/(r*r+d*d)**2,(r,0,s.oo))==s.pi**2/d
x=s.symbols('x',positive=True)
checks['parameter_integral']=s.integrate(1/s.sqrt(x*(1-x)),(x,0,1))==s.pi
checks['fourier_constant']=s.simplify(s.pi**3/(2*s.pi)**3)==F(1,8)
checks['force_enstrophy_constant']=F(1,8)*4==F(1,2)
checks['tail_constant']=2*F(1,8)*4==1
checks['M_transfer_exponent']=-F(4,3)*F(1,4)-F(2,3)==-1
checks['Z_transfer_exponent']=-F(2,3)*F(1,4)+F(3,4)+F(2,3)==F(5,4)
checks['M_visc_exponent']=-F(4,3)*F(1,2)-F(1,3)==-1
checks['Z_visc_exponent']=-F(2,3)*F(1,2)+F(1,2)+F(1,3)==F(1,2)
checks['transfer_Holder']=F(1,4)+F(3,4)==1
checks['visc_Holder']=F(1,2)+F(1,2)==1
checks['unweighted_energy_clock_dyadic_sum']=sum(F(1,2**n) for n in range(20))<2
checks['occupation_cost_dyadic_sum']=sum(F(2**n,2**(2*n)) for n in range(20))<2
checks['threshold_cost_variation_power']=-1-F(1,2)==-F(3,2)
for name,ok in checks.items():print(name, 'PASS' if ok else 'FAIL')
assert all(checks.values()),checks
print(f'{len(checks)}/{len(checks)} exact algebra checks PASS (not PDE proof)')
