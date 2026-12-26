from fractions import Fraction as F
import sympy as s
checks={}
# Powers from angular-volume estimates, exact rational exponents.
checks["pressure_critical_angular_power"]=4*F(3,4)==3
checks["pressure_block_total_power"]=F(3,2)+F(3,2)-3==0
checks["pressure_disparate_ratio_power"]=F(3,2)>0
checks["pressure_cap_below_lambda"]=2*F(3,2)==3
checks["pressure_angular_large_cap_constant"]=F(8,3)<=16*F(1,2)**2
checks["pressure_geometric_tail_ratio"]=s.simplify(1/(2**s.Rational(3,2)))<1
checks["pressure_scale_clock"]=F(-4,3)+F(1,3)+1==0
checks["forcing_angle_squared_power"]=2*F(1,4)==F(1,2)
checks["forcing_schur_Q_power"]=F(3,2)-2*F(1,4)==1
checks["forcing_symbol_total_power"]=F(3,2)-2*F(1,4)+1==2
checks["forcing_relative_order"]=all(j-1+2==j+1 for j in range(6))
checks["reference_diffusion_reserve"]=1-4*F(1,8)==F(1,2)
checks["low_output_exponent_Q"]=F(2,3)*F(3,2)==1
checks["low_output_exponent_lambda"]=F(1,3)*F(3,2)==F(1,2)
checks["low_output_matrix_Q_boundary"]=F(2,3)*F(3,2)-1==0
# Exact cross-product identity on integer vectors (no float angles).
for p,q in [((1,2,3),(4,-1,2)),((1,0,0),(-2,1,0)),((2,3,1),(3,2,-1))]:
    p,q=s.Matrix(p),s.Matrix(q); k=p+q
    checks[f"cross_identity_{tuple(p)}_{tuple(q)}"]=p.cross(q)==p.cross(k)
assert all(checks.values()),checks
for name,x in checks.items():print(f"{name}: PASS")
print(f"{len(checks)}/{len(checks)} exact algebra/exponent checks PASS (not PDE proof)")
