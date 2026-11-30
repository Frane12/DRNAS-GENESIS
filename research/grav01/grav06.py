"""GRAV06: conservative two-field memory and flat-FLRW Gauss-Bonnet bounce obstruction.
Independent research tests, not a physical/NHC certificate.
"""
import json
import numpy as np
import sympy as s
from scipy.integrate import solve_ivp


def run():
    t=s.symbols('t',real=True)
    a,N,phi,chi,xi,V=[s.Function(i)(t) for i in ('a','N','phi','chi','xi','V')]
    d=lambda x:s.diff(x,t)
    # Planck units, flat FLRW, action R/2 - (grad phi)^2/2 - (grad chi)^2/2 - V + xi G.
    # Gauss-Bonnet term after integration by parts; xi,V external for metric variation only.
    L=-3*a*d(a)**2/N+a**3*(d(phi)**2+d(chi)**2)/(2*N)-N*a**3*V-8*d(xi)*d(a)**3/N**3
    unit={N:1,d(N):0}
    lapse=s.expand(s.diff(L,N).subs(unit)/a**3)
    EL=s.expand((d(s.diff(L,d(a)))-s.diff(L,a)).subs(unit)/(-3*a**2))
    H,Hd,v,w,xd,xdd,pot=s.symbols('H Hd v w xd xdd V',real=True)
    sub={d(a):a*H,d(a).diff(t):a*(Hd+H**2),d(phi):v,d(chi):w,d(xi):xd,d(xi).diff(t):xdd,V:pot}
    C=s.factor(lapse.subs(sub,simultaneous=True))
    A=s.factor(EL.subs(sub,simultaneous=True))
    # EL - lapse eliminates potential and gives Raychaudhuri residual.
    ray=s.factor(A-C)
    expected=2*Hd+v*v+w*w+8*H**2*xdd+16*H*Hd*xd-8*H**3*xd
    # Two-field oscillator, retarded memory after eliminating chi.
    m2,M2,g,k2,z=s.symbols('m2 M2 g k2 z',real=True)
    mass=s.Matrix([[m2,g],[g,M2]])
    op=mass+(k2-z)*s.eye(2)
    schur=s.factor(op.det()/op[1,1]); eigdet=s.factor(mass.det())
    # The causal kernel of chi in the homogeneous linear limit.
    Om,dt=s.symbols('Omega dt',positive=True)
    K=s.sin(Om*dt)/Om
    checks={
        'lapse_constraint':s.simplify(C-(3*H**2-(v*v+w*w)/2-pot+24*H**3*xd))==0,
        'raychaudhuri':s.simplify(ray-expected)==0,
        'bounce_constraint':s.simplify(C.subs(H,0)+(v*v+w*w)/2+pot)==0,
        'bounce_acceleration':s.simplify(ray.subs(H,0)-(2*Hd+v*v+w*w))==0,
        'mass_determinant':eigdet==m2*M2-g*g,
        'schur_response':s.simplify(schur-(m2+k2-z-g*g/(M2+k2-z)))==0,
        'retarded_kernel_ode':s.simplify(s.diff(K,dt,2)+Om**2*K)==0,
        'retarded_kernel_initial':K.subs(dt,0)==0 and s.diff(K,dt).subs(dt,0)==1,
    }
    checks={key:bool(val) for key,val in checks.items()}
    if not all(checks.values()):raise AssertionError(checks)
    cases=[]
    for coupling in (0.,0.5,1.,1.5,1.99,2.,2.01,2.5):
        mat=np.array([[1.,coupling],[coupling,4.]])
        ev=np.linalg.eigvalsh(mat)
        cases.append(dict(g=coupling,omega2=ev.tolist(),positive=bool(ev[0]>1e-12)))
    mat=np.array([[1.,1.5],[1.5,4.]])
    def ode(t,y):return np.r_[y[2:],-mat@y[:2]]
    def energy(y):return .5*(np.sum(y[2:]**2,axis=0)+np.einsum('in,ij,jn->n',y[:2],mat,y[:2]))
    sol=solve_ivp(ode,(0,100),[1,0,0,0],t_eval=np.linspace(0,100,1001),rtol=1e-11,atol=1e-13,method='DOP853')
    if not sol.success:raise RuntimeError(sol.message)
    en=energy(sol.y); drift=float(np.max(np.abs(en-en[0]))/en[0]);
    if drift>1e-8:raise AssertionError(drift)
    return dict(checks=checks,values=dict(constraint=str(C),raychaudhuri=str(ray),bounce_Hdot=str(-(v*v+w*w)/2),kernel=str(K),mass_determinant=str(eigdet)),sweep=cases,numerical=dict(samples=len(en),time_end=100,relative_energy_drift=drift,initial_energy=float(en[0])),nhc_status='UNKNOWN',physical_validation=False,scope='Canonical two scalar fields, smooth scalar Gauss-Bonnet coupling, spatially flat homogeneous FLRW. Bounce obstruction at H=0 only. Conservative memory and dispersion checked on fixed Minkowski background, not strong-field stability.')

if __name__=='__main__':print(json.dumps(run(),indent=2))
