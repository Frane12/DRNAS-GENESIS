"""A24: rational two-packet capacity; full R3 Fourier residual upper bound."""
from fractions import Fraction as Q
import json
def calculate(r,d,x0=Q(1,1000),n=4000):
    delta=Q(1,100); c=Q(4,5); C=1-delta
    def g(x): return 1/(Q(1,12)+Q(11,7)*x/(C-x))
    h=(c-x0)/n
    cap=sum((int(h*g(x0+i*h)*10**15)*Q(1,10**15) for i in range(1,n+1)),Q(0))
    D=d*d/4
    base=(2*r)**2/6
    cross=Q(41,2)*r*r/D**3
    cost=base+12*cross
    return dict(r=str(r),distance=str(d),x0=str(x0),capacity=str(cap),base=str(base),cross=str(cross),cost=str(cost),margin=str(cap-cost),passed=cap>cost,capacity_float=float(cap),cost_float=float(cost),margin_float=float(cap-cost))
if __name__=='__main__':
    rows=[calculate(Q(7,5),Q(10)),calculate(Q(57,40),Q(12)),calculate(Q(57,40),Q(10)),calculate(Q(7,5),Q(6)),calculate(Q(3,2),Q(12))]
    assert [r['passed'] for r in rows]==[True,True,False,False,False],rows
    print(json.dumps(rows,indent=2))
