from fractions import Fraction as F
import sympy as s
checks={}
beta=F(35,16); theta=F(1,4)
checks['Nash_X_exponent']=F(5,24)*F(6,7)+F(1,4)==F(3,7)
checks['Nash_Z_exponent']=F(5,24)*F(8,7)==F(5,21)
checks['Young_conjugates']=F(3,7)+F(4,7)==1
checks['inactive_W3_power']=F(1,3)*F(7,4)==F(7,12)
checks['inactive_Z_power']=F(5,21)*F(7,4)==F(5,12)
checks['interpolated_delta_power']=F(7,4)*(1-theta)==F(21,16)
checks['interpolated_M_power']=F(7,3)*(1-theta)-beta==-F(7,16)
checks['interpolated_D_power']=F(21,16)*theta==F(21,64)
checks['interpolated_Z_power']=F(5,12)+F(7,48)*theta==F(29,64)
checks['weighted_AD_M_power']=-F(4,3)*F(21,64)==-F(7,16)
checks['weighted_AD_Z_power']=-F(2,3)*F(21,64)+F(43,64)==F(29,64)
checks['Holder']=F(21,64)+F(43,64)==1
checks['strain_Bg_energy_power']=5*F(2,7)==F(10,7)
checks['new_g_exp']=-8+2*beta==-F(29,8)
checks['mixed_g_exp']=-8+2*beta+F(10,7)==-F(123,56)
checks['mixed_g_finite']=-F(123,56)<-2
checks['mixed_correction_power']=-3+F(5,7)==-F(16,7)
checks['mixed_correction_Cauchy']=2*(-F(16,7)+1)==-F(18,7)
checks['T_two_adaptive']=-4+F(10,7)==-F(18,7)<-2
checks['T_three_adaptive_not_paid']=-4+F(15,7)==-F(13,7)>-2
checks['four_Young_allocations']=4*F(1,8)==F(1,2)
checks['retained_X']=F(3,2)-F(1,2)-F(1,2)==F(1,2)
checks['retained_direction']=2-F(1,2)==F(3,2)
# Symbolic local compact-solenoidal negative control.
x,y,z,b,r=s.symbols('x y z b r',real=True, nonzero=True)
xyz=s.Matrix([x,y,z])
u=s.Matrix([-x-r*y/2,-y+r*x/2,2*z+b*y*y/2])
def curl(v): return s.Matrix([s.diff(v[2],y)-s.diff(v[1],z),s.diff(v[0],z)-s.diff(v[2],x),s.diff(v[1],x)-s.diff(v[0],y)])
def origin(v): return v.subs({x:0,y:0,z:0})
grad=u.jacobian(xyz); S=(grad+grad.T)/2; om=curl(u); G=om.jacobian(xyz)
checks['jet_divergence']=s.trace(grad)==0
checks['jet_vorticity']=origin(om)==s.Matrix([0,0,r])
checks['jet_S']=origin(S)==s.diag(-1,-1,2)
G0=origin(G);S0=origin(S);o0=origin(om)
alpha=(om.T*S*om)[0]/om.dot(om)
checks['jet_alpha']=s.simplify(origin(alpha))==2
checks['jet_grad_alpha']=s.simplify(origin(s.Matrix([s.diff(alpha,q) for q in xyz])))==s.zeros(3,1)
checks['jet_Q']=s.simplify(sum(G0[i,j]*origin(s.diff(S[i,k],xyz[j]))*o0[k] for i in range(3) for j in range(3) for k in range(3)))==0
checks['jet_T']=s.expand(6*4*s.trace(S0*G0*G0.T)-4*8*s.trace(G0*G0.T))==-56*b*b
lin=u.subs(b,0); quad=u-lin
checks['vector_potential_lin']=s.simplify(curl(-xyz.cross(lin)/3)-lin)==s.zeros(3,1)
checks['vector_potential_quad']=s.simplify(curl(-xyz.cross(quad)/4)-quad)==s.zeros(3,1)
assert all(checks.values()),checks
for name,x in checks.items():print(name, 'PASS' if x else 'FAIL')
print(f'{len(checks)}/{len(checks)} exact algebra/jet checks PASS (not PDE proof)')
