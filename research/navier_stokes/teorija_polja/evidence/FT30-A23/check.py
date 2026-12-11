"""A23: rational proof of capacity for the explicit Gaussian NS family."""
from fractions import Fraction as Q
import json
N=2000
S=10**14
PI_LO=Q(314,100)
PI_HI=Q(22,7)
def floor_grid(q): return Q(q.numerator*S//q.denominator,S)
def ceil_grid(q): return -floor_grid(-q)
def capacity(delta,cap,upper=False):
    assert 0<=delta<1 and 0<cap<=1-delta
    pi=PI_LO if upper else PI_HI
    h=cap/N
    acc=Q(0)
    for i in range(N):
        x=(i if upper else i+1)*h
        g=6*(1-delta-x)/(1-delta+(3*pi-1)*x)
        acc+=(ceil_grid if upper else floor_grid)(h*g)
    return acc
cases=[(Q(1,100),Q(4,5),Q(5,2)),(Q(1,10),Q(1,2),Q(2)),(Q(1,10),Q(1,5),Q(1)),(Q(1,100),Q(4,5),Q(13,5))]
rows=[]
for d,c,a in cases:
    low=capacity(d,c); budget=a*a/6
    rows.append(dict(delta=str(d),cap=str(c),a_over_nu=str(a),capacity_lower=str(low),budget=str(budget),margin=str(low-budget),passed=low>budget,capacity_lower_float=float(low),margin_float=float(low-budget),integrated_gradient_error_upper=float(c/d)))
assert [r['passed'] for r in rows]==[True,True,True,False]
assert Q(rows[0]['margin'])>Q(8,1000)
upper=capacity(Q(0),Q(1),True)
assert upper < Q(13,5)**2/6
assert PI_LO*Q(5,2)/4>1
perturbations=[]
for a,x0 in [(Q(5,2),Q(1,1000)),(Q(12,5),Q(1,100)),(Q(2),Q(3,100))]:
    d,c=(Q(1,10),Q(1,2)) if a==2 else (Q(1,100),Q(4,5))
    low=capacity(d,c)-6*x0; budget=a*a/6
    assert low>budget
    perturbations.append(dict(a_over_nu=str(a),x0_over_nu=str(x0),delta=str(d),cap=str(c),capacity_lower=str(low),margin=str(low-budget),margin_float=float(low-budget)))
out=dict(rows=rows,perturbations=perturbations,capacity_upper_no_reserve=str(upper),capacity_upper_no_reserve_float=float(upper),negative_budget=str(Q(13,5)**2/6),initial_norm_over_nu_interval=[str(PI_LO*Q(5,2)/4),str(PI_HI*Q(5,2)/4)],grid=N,rounding_denominator=S,scope='explicit radial Gaussian vector-potential family on R3; no arbitrary-data theorem; failed gate is not blow-up')
if __name__=='__main__': print(json.dumps(out,indent=2))
