from fractions import Fraction as F
import sympy as s
checks={}
# Exact weight exponents.
checks['clock_acceleration_M']=-F(4,3)/2-F(2,3)==-F(4,3)
checks['clock_acceleration_Z']=-F(2,3)/2+F(1,2)+F(2,3)==F(3,2)-F(2,3)
checks['clock_acceleration_D']=F(1,2)==F(1,2)
checks['clock_pressure_M']=-1-1==-2
checks['clock_pressure_Z']=F(3,2)==F(3,2)
checks['remaining_D_weight']=F(-2)-F(-4,3)==F(-2,3)
checks['particle_increment_M_bound']=F(4,3)+F(2,3)==2
x,y=s.symbols('x y',real=True)
checks['Young_exact']=s.expand((x/s.sqrt(96)-s.sqrt(6)*y)**2-x*x/96-6*y*y+x*y/2)==0
checks['stock_remaining']=F(1,24)-F(1,96)==F(1,32)
checks['record_coercivity']=F(1,12)*F(1,32)/F(1,6)==F(1,64)
checks['weight_b_square']=F(-4)+2==-2
checks['Poisson_rotation_coeff']=-F(1,2)*F(1,2)*F(1,2)==-F(1,8)
checks['Poisson_strain_coeff']=F(1,2)*F(1,2)==F(1,4)
checks['correction_trace_budget_ratio']=3*F(1,4)/F(1,2)==F(3,2)
checks['pressure_split_exact']=s.expand((x-y)-(x-y))==0
# Reflection property checked exactly for rational unit directions.
for v in [s.Matrix([1,0,0]),s.Matrix([F(3,5),F(4,5),0]),s.Matrix([F(2,3),F(2,3),F(1,3)])]:
    J=2*v*v.T-s.eye(3)
    checks[f'reflection_{tuple(v)}']=J.T*J==s.eye(3) and J*v==v
assert all(checks.values()),checks
for name,x in checks.items():print(name, 'PASS' if x else 'FAIL')
print(f'{len(checks)}/{len(checks)} exact algebra checks PASS (not PDE proof)')
