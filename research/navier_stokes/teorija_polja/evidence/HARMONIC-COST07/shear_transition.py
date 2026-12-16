"""Exact invariant 2.5D unforced NS class on normalized (2pi)^3 torus.
Fourier y-mode ODE (finite truncations), dimensionless s=A*t, not R3 DNS.
"""
import json, math
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp, simpson
from scipy.optimize import brentq

K=4; NU=.015; A=150.; EPS=NU/A; S=3.; RHO=1/16; R=1/4; D=31/32

def run(J, step):
    j=np.arange(-J,J+1); r2=K*K+j*j; W=np.clip(j*j/(3*K*K),0,1)
    y0=np.zeros(j.size); y0[J]=1
    def donor(s,c):
        left=np.r_[0.,c[:-1]]; right=np.r_[c[1:],0.]
        return -K/2*np.exp(-EPS*s)*(left-right)
    def rhs(s,c): return donor(s,c)-EPS*r2*c
    sol=solve_ivp(rhs,(0,S),y0,method='DOP853',rtol=2e-13,atol=2e-15,max_step=step,dense_output=True)
    assert sol.success
    def quantities(s):
        c=sol.sol(s); n=donor(s,c); mass=c*c; B=mass.sum()/4; f=np.dot(W,mass)/4
        # shear k=1 is outside B; all vertical modes belong to B.
        shear=A*A/4*np.exp(-2*EPS*s); DB=np.dot(r2,mass)/2; DF=np.dot(W*r2,mass)/2
        Jb=A*np.dot(c,n)/2; Jf=A*np.dot(W*c,n)/2
        Z=f-RHO*B; P=Jf-RHO*Jb-NU*(DF-RHO*DB)+D*NU*K*K*Z
        return np.array([B,f,f/B,Z,P,DB,DF,Jb,Jf,shear,abs(c[0])**2+abs(c[-1])**2])
    # First crossings, followed by last rho crossing before first r crossing.
    ss=np.linspace(0,S,3001); vals=np.array([quantities(s) for s in ss]); q=vals[:,2]
    hi=np.flatnonzero((q[:-1]<R)&(q[1:]>=R))[0]; b=brentq(lambda s:quantities(s)[2]-R,ss[hi],ss[hi+1],xtol=1e-14)
    lo=np.flatnonzero((q[:-1]<RHO)&(q[1:]>=RHO)&(ss[1:]<=b))[-1]; a=brentq(lambda s:quantities(s)[2]-RHO,ss[lo],ss[lo+1],xtol=1e-14)
    grid=np.linspace(a,b,2001); v=np.array([quantities(s) for s in grid]); va=quantities(a); vb=quantities(b)
    integ=lambda x:float(simpson(x,x=grid)/A)
    memory=integ(np.exp(-D*NU*K*K*(b-grid)/A)*v[:,4]); B0=.25
    b_sink=NU*integ(v[:,5]); f_sink=NU*integ(v[:,6]); j_b=integ(v[:,7]); j_f=integ(v[:,8]); j_f_plus=integ(np.maximum(v[:,8],0)); j_f_minus=integ(np.maximum(-v[:,8],0))
    e_loss=(va[0]-vb[0])+(va[9]-vb[9]); shear_sink=2*NU*integ(v[:,9]); z_def=memory-(vb[3]-np.exp(-D*NU*K*K*(b-a)/A)*va[3]); q_min=float(v[1:-1,2].min())
    return dict(J=J,max_step_s=step,steps=len(sol.t)-1,t_start=a/A,t_end=b/A,q_end=float(quantities(S)[2]),B_start=float(va[0]),B_end=float(vb[0]),F_start=float(va[1]),F_end=float(vb[1]),E_loss=float(e_loss),B_sink=b_sink,shear_sink=shear_sink,F_sink=f_sink,J_B=j_b,J_F=j_f,J_F_plus=j_f_plus,J_F_minus=j_f_minus,energy_residual=float(e_loss-b_sink-shear_sink),B_residual=float(vb[0]-va[0]-j_b+b_sink),F_residual=float(vb[1]-va[1]-j_f+f_sink),memory=memory,memory_residual=float(z_def),S_lower=float(vb[3]/B0),sampled_min_interior_q=q_min,window_tau_fraction=float((b-a)/A*NU*K*K),critical_KB_over_nu2=float(K*vb[0]/NU**2),edge_mass_max=float(vals[:,-1].max()))

def exact():
    # Parseval moments for exp(-i*z*sin(y)).  q>=E[x/(x+3K^2)]>= (E x)^2/(E x^2+3K^2 E x).
    z=F(12); m2=z*z/2; m4=z*z/2+3*z**4/8; q0=m2*m2/(m4+3*K*K*m2)
    delta=F(1,10000)*(K*3**2+K*K*(F(3**3,3)+3))
    # sqrt(q0)>2/3 (strict rational check). Norm bound <=1 and difference <=delta.
    assert q0>F(4,9)
    q_lower=(F(2,3)-delta)**2; B_ratio=(1-delta)**2; S_lower=(F(1,4)-F(1,16))*B_ratio
    assert q_lower>F(1,4) and S_lower>F(3,16)*(1-F(1,3)) # e^-31/32 > 1/3 since 31/32<1 and e<3
    assert F(3,150)<1/(F(15,1000)*K*K)
    return dict(m2=str(m2),m4=str(m4),q0=str(q0),delta=str(delta),q_lower=float(q_lower),B_ratio_lower=float(B_ratio),S_lower=float(S_lower),threshold_upper=.125)

if __name__=='__main__':
    result=dict(scope='Exact analytic 2.5D class on T3; ODE numerical refinement only, not R3 or an interval numerical certificate',K=K,nu=NU,shear=A,threshold=(R-RHO)*(1-math.exp(-D)),analytic=exact(),runs=[run(J,step) for J,step in [(32,.025),(48,.025),(48,.0125)]])
    Path(__file__).with_name('shear_results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
