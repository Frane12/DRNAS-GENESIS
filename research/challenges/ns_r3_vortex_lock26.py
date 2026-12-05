"""LOCK26: exact vortex-stretching geometry and local-budget algebra.
No Navier-Stokes time integration or independent continuum proof checking.
"""
import json
from fractions import Fraction as F
from random import Random
import sympy as s

# Differentiate the Biot-Savart kernel directly, rather than assuming a sign.
x,y,z=s.symbols('x y z', real=True)
a1,a2,a3,b1,b2,b3=s.symbols('a1 a2 a3 b1 b2 b3', real=True)
r=s.Matrix([x,y,z]); a=s.Matrix([a1,a2,a3]); b=s.Matrix([b1,b2,b3]); r2=r.dot(r)
K=b.cross(r)/r2**s.Rational(3,2) # 4*pi times the velocity kernel
J=K.jacobian([x,y,z])
num=s.expand(s.simplify((a.T*J*a)[0]*r2**s.Rational(5,2)))
assert s.expand(num-3*a.dot(r)*a.cross(r).dot(b))==0
# Symmetric gradient's contact term cancels under contraction.
C=b.cross(r).jacobian([x,y,z]); assert C+C.T==s.zeros(3)
# Two equal inter-axis angles and the same separation, opposite signed contributions.
e=s.Matrix([s.Rational(3,5),0,s.Rational(4,5)]); xi=s.Matrix([0,0,1])
eta1=s.Matrix([0,s.Rational(3,5),s.Rational(4,5)])
eta2=s.Matrix([0,-s.Rational(3,5),s.Rational(4,5)])
phase=lambda v:s.simplify(xi.dot(e)*xi.cross(e).dot(v))
assert phase(eta1)==s.Rational(36,125) and phase(eta2)==-phase(eta1)
assert xi.cross(eta1).dot(xi.cross(eta1))==xi.cross(eta2).dot(xi.cross(eta2))
assert phase(xi)==phase(-xi)==0
# Constant-curl, locally rigid rotations have no self stretching.
for vv in (a,b):
    vel=vv.cross(r)/2
    curl=s.Matrix([s.diff(vel[2],y)-s.diff(vel[1],z),s.diff(vel[0],z)-s.diff(vel[2],x),s.diff(vel[1],x)-s.diff(vel[0],y)])
    assert curl==vv and s.trace(vel.jacobian([x,y,z]))==0
    assert (vel.jacobian([x,y,z])+vel.jacobian([x,y,z]).T)==s.zeros(3)

# Integrability and Hölder exponents used in the time budget.
t,B=s.symbols('t B', positive=True)
assert s.integrate(4*s.pi*t**(-4),(t,B,s.oo))==4*s.pi/(3*B**3)
assert s.integrate(t**(-s.Rational(20,21)),(t,0,1))==21
assert s.integrate(t**(-s.Rational(3,4)),(t,0,1))==4
assert s.integrate(t**(-s.Rational(1,2)),(t,0,1))==2
assert s.integrate(t**(-s.Rational(5,6)),(t,0,1))==6
assert F(2,3)*F(4,3)==F(8,9)
assert (F(1,6)+F(3,4))*F(4,3)-1==F(2,9)
assert F(8,9)*F(9,7)==F(8,7) and F(2,9)*F(9,2)==1
assert F(5,6)*F(8,7)==F(20,21)
assert F(1,2)+F(1,3)+F(1,6)==1
assert F(1,2)-F(1,6)==F(1,3) # HLS of order 1/2 in 3D.

rng=Random(2607)
dot=lambda a,b:sum(x*y for x,y in zip(a,b))
cross=lambda a,b:[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
vec=lambda:[rng.randrange(-9,10) for _ in range(3)]
counts={'angular_kernel_bound':0,'sign_reversal':0,'localized_Cauchy':0,'young_squares':0,'scale_checks':0}
for i in range(512):
    a,b,z=vec(),vec(),vec()
    p=dot(a,z)*dot(cross(a,z),b)
    assert 4*p*p<=dot(a,a)*dot(z,z)**2*dot(cross(a,b),cross(a,b))
    counts['angular_kernel_bound']+=1
    assert p==dot(a,[-x for x in z])*dot(cross(a,[-x for x in z]),b)
    assert -p==dot(a,z)*dot(cross(a,z),[-x for x in b])
    counts['sign_reversal']+=1
    # Local G_j and D_j are squares, permitting exact roots in the Cauchy sum.
    g=[rng.randrange(0,30) for _ in range(9)]; d=[rng.randrange(0,30) for _ in range(9)]
    aq=[rng.randrange(0,30) for _ in range(9)]; m=[rng.randrange(0,30) for _ in range(9)]
    local=max(x*y for x,y in zip(aq,m))
    lhs=sum(aq[j]*m[j]*g[j]*d[j] for j in range(9))
    assert lhs**2<=local**2*dot(g,g)*dot(d,d)
    counts['localized_Cauchy']+=1
    xx,yy=rng.randrange(1,100),rng.randrange(1,100)
    assert xx**4+3*yy**4-4*xx*yy**3==(xx-yy)**2*(xx*xx+2*xx*yy+3*yy*yy)
    assert xx*xx+yy*yy-2*xx*yy==(xx-yy)**2
    counts['young_squares']+=1
    # Under NS dilation s: A^2 scales s, localized enstrophy s,
    # K scales s^2 and physical dt scales s^-2. Under profile scaling
    # circulation c, length R, K has scale c^2/R^2.
    lam=F(rng.randrange(1,30),rng.randrange(1,30)); A2=F(rng.randrange(1,30),11); G=F(rng.randrange(1,30),7); dt=F(rng.randrange(1,30),9)
    assert (lam*A2)*(lam*G)*(dt/lam**2)==A2*G*dt
    q=F(i+1,513); R=q**4; circ=q; enstrophy=circ**2/R; geom=1/R
    assert enstrophy*geom==q**-6
    # Kinematic shrinking profile, tau=q^8: integral K dt finite despite K diverging.
    assert q**-6*8*q**7==8*q
    counts['scale_checks']+=1
print(json.dumps({'symbolic_kernel_derivative':'PASS','phase_pair':['36/125','-36/125'],'rigid_rotation_controls':2,'improper_integrals':'PASS','fixture_counts':counts,'scope':'exact symbolic kernel and rational inequalities; no Navier-Stokes trajectory or native SAT', 'universal_regularity':'UNKNOWN'},indent=2))
