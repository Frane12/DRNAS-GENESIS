"""Independent exact algebra. This is not a machine proof of the PDE estimates."""
from sympy import (Matrix, Rational, cos, diff, expand, integrate, log, pi, simplify,
                   sin, sqrt, symbols, trigsimp)

x, y, z = xyz = symbols('x y z', real=True)
a, b, c = symbols('a b c', real=True)
d, e, f = symbols('d e f', real=True)


def lap(u):
    return sum((u.diff(t, 2) for t in xyz), Matrix.zeros(3, 1))


def curl(u):
    return Matrix([u[2].diff(y)-u[1].diff(z), u[0].diff(z)-u[2].diff(x),
                   u[1].diff(x)-u[0].diff(y)])


def av(expr):
    return simplify(integrate(trigsimp(expr), (x, 0, 2*pi), (y, 0, 2*pi))/(2*pi)**2)


def main():
    U = curl(Matrix([0, -cos(x)+cos(x+y), -cos(y)]))
    assert U == Matrix([sin(y), 0, sin(x)-sin(x+y)])
    J, omega, Lu = U.jacobian(xyz), curl(U), -lap(U)
    assert J.trace() == 0
    assert av(Lu.dot(-J*U)) == av(omega.dot(J*omega)) == Rational(1,4)
    assert av(Lu.dot(Lu)) == 3
    assert av(omega.dot(omega)) == 2

    # Biot-Savart sign in (8), using unconstrained Cartesian vectors.
    r, wx, wy = Matrix(xyz), Matrix([a,b,c]), Matrix([d,e,f])
    norm = sqrt(r.dot(r))
    kernel = wy.cross(r)/norm**3
    value = wx.dot(kernel.jacobian(xyz)*wx)
    assert simplify(value-3*wx.dot(r)*wx.dot(r.cross(wy))/norm**5) == 0
    skew = Matrix([[0,-f,e],[f,0,-d],[-e,d,0]])
    assert expand(wx.dot(skew*wx)) == 0

    # Differentiate without assuming a monotone storage or strictly increasing R.
    H, R, Z, mu, threshold = symbols('H R Z mu threshold', positive=True)
    Ht, Rt, Y, mut = symbols('Ht Rt Y mut', real=True)
    def dt(expr):
        return sum(diff(expr,v)*w for v,w in zip((H,R,Z,mu),(Ht,Rt,Y,mut)))
    assert simplify(dt(H/R)+H/R*dt(log(R))-Ht/R) == 0
    active = log(mu*sqrt(Z)/R**Rational(3,2)/threshold)
    assert simplify(dt(active)+Rational(3,2)*dt(log(R))-(mut+mu*Y/(2*Z))/mu) == 0
    # Radial truncation test and the square in (13).
    assert expand((H-threshold/2)**2-H*(H-threshold)) == threshold**2/4
    nu = symbols('nu', positive=True)
    A = Matrix(3, 3, symbols('j0:9'))
    T = wy*wx.T
    squared = lambda m: sum(i*i for i in m)
    assert expand(squared(T)/(4*nu)-nu*squared(A+T/(2*nu))+nu*squared(A)+wy.dot(A*wx)) == 0

    # Exact signed subtraction for (18). Variables stand for actual grouped terms.
    pos, neg, excess, discarded_D, err1, err2 = symbols('pos neg excess discarded_D err1 err2')
    q = a + pos - neg - excess - discarded_D + err1 + err2
    assert expand(q - (a-(neg+excess+discarded_D))) == pos+err1+err2
    print('PASS: P=1/4, A=3, Z=1, curl sign, rigid cancellation, clocks, square and signed split.')


if __name__ == '__main__':
    main()
