"""Independent exact integration using closed Newton-Cotes (degree <= 5).
Shares schema validation and encoding only, not solver's pulse antiderivative.
"""
from fractions import Fraction as Q
from causal_memory import load_task,encode

def shape_at(x,a,b,shape):
    if not a<x<b:return Q(0)
    if shape=='box':return Q(1)
    return 30*(x-a)**2*(b-x)**2/(b-a)**4

def quad(x,ab,shape):
    a,b=ab;end=min(x,b)
    if end<=a:return Q(0)
    if shape=='box':return end-a
    h=(end-a)/4
    return (end-a)*sum(w*shape_at(a+i*h,a,b,shape) for i,w in enumerate((7,32,12,32,7)))/90

def audit(t,certificate,budget=2000):
    try:
        p,e=load_task(t,budget);rows=[];channels=sorted({x[0] for x in p})
        for name,u,v in e:
            memory={c:Q(0) for c in channels};density=memory.copy();parts=[]
            for c,ab,cd,A,shape in p:
                term=A*quad(u,ab,shape)*quad(v,cd,shape)/4
                memory[c]+=term;density[c]+=A*shape_at(u,*ab,shape)*shape_at(v,*cd,shape);parts.append(str(term))
            rows.append({'event':name,'memory':{c:str(memory[c]) for c in channels},'local_density':{c:str(density[c]) for c in channels},'pulse_contributions':parts})
        return certificate==encode(t,rows)
    except (ValueError,TypeError,KeyError,ArithmeticError):return False
