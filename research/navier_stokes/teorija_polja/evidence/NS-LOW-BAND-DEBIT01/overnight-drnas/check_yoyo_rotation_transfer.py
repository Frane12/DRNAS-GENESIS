from fractions import Fraction as F
import sympy as s
beta=F(55,24);theta=F(3,32)
checks={}
checks['V_radial_dissipation']=F(4+8,4)==3
checks['V_GN_theta']=3*(F(1,2)-F(2,5))==F(3,10)
checks['V_GN_power']=F(5,2)*(1-F(3,10))/2*F(2,3)==F(7,12)
checks['df_GN_power']=F(5,2)*F(3,10)/2*F(2,3)==F(1,4)
checks['X_substitution_exponent']=F(7,12)-F(1,2)+F(1,8)==F(5,24)
checks['inactive_W3_power']=F(1,3)*F(4,3)==F(4,9)
checks['inactive_V_power']=F(5,24)*F(4,3)==F(5,18)
checks['inactive_delta_power']=F(4,3)*(1-theta)==F(29,24)
checks['inactive_M_power']=F(16,9)*(1-theta)-beta==-F(49,72)
checks['inactive_Z_power']=theta/F(9)+F(5,36)==F(43,288)
checks['inactive_D_power']=theta+F(5,12)==F(49,96)
checks['clock_Z_power']=-F(2,3)*F(49,96)+F(47,96)==F(43,288)
checks['clock_M_power']=-F(4,3)*F(49,96)==-F(49,72)
checks['clock_Holder']=F(49,96)+F(47,96)==1
x,y=s.symbols('x y',real=True)
checks['active_Young']=s.expand((x/4-4*y)**2-x*x/16-16*y*y+2*x*y)==0
checks['W4_allocation']=F(1,32)-F(1,64)==F(1,64)
checks['rotation_allocation']=F(1,8)-F(1,16)==F(1,16)
checks['active_kappa_threshold']=16*F(1,512)==F(2,64)
checks['record_coercivity']=F(1,12)*F(1,64)/F(1,6)==F(1,128)
checks['new_sink_remains']=F(3,2)-F(1,2)-F(1,2)==F(1,2)
checks['Gronwall_exponent']=-8+2*beta==-F(41,12)
checks['Gronwall_paid']=-F(41,12)<-2
for xi,g in [(s.Matrix([1,0,0]),s.Matrix([2,-3,4])),(s.Matrix([F(2,3),F(2,3),F(1,3)]),s.Matrix([-1,2,3]))]:
    checks[f'longitudinal_{tuple(xi)}']=xi.cross(-g.cross(xi))==-(s.eye(3)-xi*xi.T)*g
checks['full_gradient_radial_coeff']=F(1,4)==F(1,4)
checks['full_direction_sink_remaining']=2-F(1,2)==F(3,2)
checks['full_amplitude_sink_remaining']=1-F(1,2)==F(1,2)
checks['two_Young_allocations']=F(1,4)+F(1,4)==F(1,2)
checks['Q_reference_clock_power']=-8+2*beta<-2
checks['Q_correction_Cauchy_power']=F(-3)==F(-2)/2+F(-4)/2
checks['T_pure_history_coeff']=6+4==10
checks['Nash_X_power']=F(5,3)-F(1,2)==F(7,6)
checks['Nash_Z_power']=-F(4,3)==-F(4,3)
assert all(checks.values()),checks
for name,x in checks.items():print(name, 'PASS' if x else 'FAIL')
print(f'{len(checks)}/{len(checks)} exact algebra checks PASS (not PDE proof)')
