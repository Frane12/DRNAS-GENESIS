"""Deterministic capacity/rounding regression; not a PDE certificate."""
from array import array
import ctypes as C
from fractions import Fraction as F
from itertools import product, islice
from math import cos, pi, isqrt
from pathlib import Path

N=128; T=2**20
# This table is only for the synthetic test; production uses rational cosines().
trig=array('q', [round(T*cos(2*pi*k/N)) for k in range(N)])
fn=C.CDLL(str(Path(__file__).resolve().with_name('cube.so'))).cube
fn.argtypes=(C.c_void_p,C.c_int,C.c_void_p,C.c_void_p); fn.restype=C.c_int

def call(a,n):
    out=array('q',[0]*3)
    code=fn(a.buffer_info()[0],n,trig.buffer_info()[0],out.buffer_info()[0])
    return code,(out[1]<<60)+out[0]

L=(1+F(2,T))**21
for n in (4096,5120,6144):
    m=max(4096,n)
    delta=(L-1)*(2**41+2*m)+L*(2*m+2*N**3)
    assert L*(2**41+2*m+2*N**3)<2**42
    # Distinct legal modes, positive coefficients close to the L1 cap.
    # The exact modulus is maximized at zero by the triangle inequality.
    value=(2**41)//n
    a=array('q')
    for k in islice(product(range(-63,64),repeat=3),n):
        a.extend((*k,value,0,0,0,0,0))
    assert len(a)==9*n
    code,top=call(a,n)
    assert code==0,(n,code)
    expected=n*value
    assert top>=expected**2
    assert isqrt(top)-expected<=3*delta+1
    print('CUBE_CAPACITY_PASS',n,'amplitude_bound',float(L*(2**41+2*m+2*N**3)), 'max_integer_excess',isqrt(top)-expected,flush=True)
assert call(array('q'),6145)[0]==1
assert call(array('q'),0)[0]==1
assert call(array('q',[0,0,0,2**41,0,0,0,0,0]),1)[0]==4
assert call(array('q',[0,0,0,2**40+1,0,0,0,0,0,1,0,0,2**40+1,0,0,0,0,0]),2)[0]==5
print('CUBE_GUARDS_PASS')
