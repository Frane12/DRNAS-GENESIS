"""LYAP05: exact finite-jet counterexamples and Fourier pressure identities.
Standalone prototype; no integrated DRNAS/NHC execution.
All computations below use exact fractions or SymPy rational arithmetic.
"""
from fractions import Fraction as Q
from math import comb
from time import perf_counter
import sympy as s

def coeff(m,j):
    return Q((-1)**abs(j)*comb(2*m,m-j),2**m) if abs(j)<=m else Q(0)

def finite_jet(m):
    # f_m(t)=(1-cos(t))^m. Its complex Fourier coefficients are coeff(m,j).
    # f'_m(t)=sum_{j=1}^m b_j sin(jt).
    b={j:-2*j*coeff(m,j) for j in range(1,m+1)}
    hxy=2*sum((b[i]*b[j]*i*j/Q(i*i+j*j) for i in b for j in b),Q(0))
    # Verify via complex Fourier coefficients, independently of the sine expression.
    source={ (i,j,0): -2*i*j*coeff(m,i)*coeff(m,j)
             for i in range(-m,m+1) for j in range(-m,m+1) if i and j }
    Hxy=sum((-Q(k[0]*k[1],sum(t*t for t in k))*v for k,v in source.items()),Q(0))
    assert Hxy==hxy>0
    norm_f=sum(v*v for v in source.values())
    norm_h0=sum(v*v*sum((Q(int(i==j),3)-Q(k[i]*k[j],sum(t*t for t in k)))**2
                          for i in range(3) for j in range(3)) for k,v in source.items())
    assert norm_h0==Q(2,3)*norm_f
    # Direct symbolic check of matching jets through order 2m-1.
    t=s.symbols('t',real=True)
    # Binomial expansion of (1-cos t)^m, with leading term t^(2m)/2^m.
    if m<=4:
        g=(1-s.cos(t))**m
        assert s.series(g,t,0,2*m+1).removeO()==t**(2*m)/2**m
    return hxy,norm_f,norm_h0

def main():
    start=perf_counter()
    for m in range(1,9):
        h,f,n=finite_jet(m)
        print(f'm={m}, matched order={2*m-1}, Hxy={h} ({float(h):.9g}), Parseval=PASS')
    # Independently check generic trace-free symmetric matrix identity.
    a,b,c,d,e=s.symbols('a b c d e',real=True)
    D=s.Matrix([[a,c,d],[c,b,e],[d,e,-a-b]])
    B=D*D-s.trace(D*D)*s.eye(3)/3
    assert s.expand(s.trace(B*B)-s.trace(D*D)**2/6)==0
    print('trace-free strain identity: PASS')
    # Generic Fourier multiplier identity: Frobenius norm squared of P-I/3.
    k=s.Matrix(s.symbols('kx ky kz',real=True)); M=s.eye(3)/3-k*k.T/k.dot(k)
    assert s.simplify(s.trace(M*M)-s.Rational(2,3))==0
    print('generic Fourier multiplier identity: PASS')
    print(f'elapsed={perf_counter()-start:.6f}s')
if __name__=='__main__':main()
