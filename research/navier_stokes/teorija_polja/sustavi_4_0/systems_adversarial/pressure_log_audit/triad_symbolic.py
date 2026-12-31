"""Universal cubic integration identities on an arbitrary solenoidal Fourier triad."""
from itertools import permutations
from pathlib import Path
import json
import sympy as s
P=s.Matrix(s.symbols('p0:3'));Q=s.Matrix(s.symbols('q0:3'));R=-P-Q
a=s.Matrix(s.symbols('a0:3'));b=s.Matrix(s.symbols('b0:3'));c=s.Matrix(s.symbols('c0:3'))
ks=[P,Q,R]; vs=[P.cross(a),Q.cross(b),R.cross(c)]
I=s.I
def strain(k,v):return I*(v*k.T+k*v.T)/2
def cross_matrix(v):return s.Matrix([[0,-v[2],v[1]],[v[2],0,-v[0]],[-v[1],v[0],0]])
def ip(A,B):return sum(A[i,j]*B[i,j] for i in range(3) for j in range(3))
T0=H0=P0=s.Integer(0)
for i,j,l in permutations(range(3)):
    wi=I*ks[i].cross(vs[i]); wj=I*ks[j].cross(vs[j]); wl=I*ks[l].cross(vs[l])
    Y=strain(ks[l],wl);S=strain(ks[j],vs[j]);U=cross_matrix(vs[i]); T=(U*S+(U*S).T)/2
    H=(vs[i]*wj.T+wj*vs[i].T)/2-(vs[i].dot(wj)/3)*s.eye(3)
    T0+=ip(Y,T);H0+=ip(Y,H);P0+=(wi.T*S*wl)[0]
assert s.expand(T0+5*P0/4)==0
assert s.expand(H0+P0/2)==0
out={'triad_tensor_T':'PASS','triad_tensor_H':'PASS',
     'convention':'k=p+q+r=0, each Fourier amplitude is k cross a',
     'verification':'generic symbolic wavevectors and transverse amplitudes, all six ordered contributions'}
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
print(out)
