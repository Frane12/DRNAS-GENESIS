"""Cut-dependent signed balance on two distinct periodic fields. No external data.

Run with OPENBLAS_NUM_THREADS=1 python sweep.py. Requires g++, NumPy and SciPy.
"""
from pathlib import Path
import csv
import ctypes as ct
import subprocess
import tempfile
import numpy as np
from scipy.integrate import solve_ivp, simpson, quad
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import jv

HERE = Path(__file__).resolve().parent
NU, B, C1, C2 = .001, .03, .045, .035
KAPPA = 5.e7
CASES = {'A':(.17,0.), 'B':(.20,1.30)}
# n for the means, shear Fourier half-width, even subintervals per piece,
# and the grid offset. A shifted control keeps the finest dynamics.
LANES = {'low':(160,48,100,.19), 'mid':(256,64,160,.19),
         'fine':(384,80,240,.19), 'shift':(384,80,240,.63),
         'space':(512,80,240,.19),'time':(384,80,120,.19)}
K = np.array([6,1])[:,None]


def library(path):
    subprocess.run(['g++','-std=c++17','-O3','-fPIC','-shared',
                    str(HERE/'quadrature.cpp'),'-o',str(path)],check=True)
    lib=ct.CDLL(str(path))
    fn=lib.average
    fn.argtypes=[ct.c_int]+[ct.c_double]*11+[ct.c_void_p]*2
    fn.restype=None
    return fn


def solve(m):
    l=np.arange(-m,m+1)
    lam=K*K+l*l
    def ode(t,flat):
        f=flat.reshape(lam.shape)
        v=np.zeros_like(f)
        v[:,:-1]+=f[:,1:]
        v[:,1:]-=f[:,:-1]
        return (-NU*lam*f+.5*np.exp(-NU*t)*K*v).ravel()
    f0=np.array([.48*jv(l,-.8),jv(l,4.)]).ravel()
    sol=solve_ivp(ode,[0.,13.],f0,method='DOP853',rtol=3e-12,atol=2e-14,
                  max_step=.025,dense_output=True)
    if not sol.success:
        raise ValueError(sol.message)

    def state(t):
        f=sol.sol(t).reshape(lam.shape)
        fp=ode(t,f).reshape(f.shape)
        v2=np.exp(-2*NU*t)
        z=.5*(v2+np.sum(lam*f*f))
        zp=-NU*v2+np.sum(lam*f*fp)
        u=.5*(v2+np.sum(f*f))
        up=-NU*v2+np.sum(f*fp)
        return z,zp,u,f,up+2*NU*z
    # Locate contacts and turns to split panels. Neither the record nor any
    # integral at a prefix is evaluated using later field values.
    z0=state(0)[0]
    t1,peak,trough=[brentq(lambda t:state(t)[1],a,b) for a,b in [(0,1),(2,3),(6,7)]]
    first=brentq(lambda t:state(t)[0]-z0,t1,peak)
    zp=state(peak)[0]
    end=brentq(lambda t:state(t)[0]-zp,trough,13)
    return state,l,(t1,first,peak,trough,end)


def run(fn,case,lane,solver):
    c,d=CASES[case]
    n,m,num,shift=LANES[lane]
    state,l,(t1,first,peak,trough,end)=solver
    z0,_,u0,*_=state(0)
    u0+=c*c+d*d
    xmax=state(peak)[0]/z0
    cap=NU*np.sqrt(z0/u0)
    angle=2*np.pi*(np.arange(n)+shift)/n
    ex=np.exp(1j*K*angle)
    phase=np.exp(1j*l*2*np.pi*shift/n)
    data=np.zeros((8,n),dtype=np.complex128)
    data[6:]=ex
    out=np.zeros(16)
    def base(t):
        Z,Zp,U,f,energy_defect=state(t)
        U+=c*c+d*d
        y=Z/z0
        X=1. if t<=first else y if t<=peak else xmax
        u=C1*X**.4
        v=C2*(u0/U)**.25
        F=u*(1+y)+v*(1+y)**1.25
        bar=u*(1+X)+v*(1+X)**1.25
        Cmax=u*(1+X**.2)+v
        return Z,Zp,U,f,energy_defect,y,X,u,v,F,bar,Cmax
    switch=lambda t:base(t)[9]-base(t)[11]
    down=brentq(switch,peak,trough)
    up=brentq(switch,trough,end)
    times=np.array([0.,t1,first,peak,down,trough,up,end])
    # Each smooth subinterval uses its own one-sided rates at a switch.
    def rates(t,record,free):
        Z,Zp,U,f,edef,y,X,u,v,F,bar,Cmax=base(t)
        omega=Zp/Z
        logxp=omega if record else 0.
        w=1/(1+np.log(X))
        wp=-w*w*logxp
        z=1+y
        vv=NU*Z/(2*U)
        Fp=u*z*.4*logxp+v*z**1.25*vv+(u+1.25*v*z**.25)*y*omega
        bp=u*(1+X)*.4*logxp+v*(1+X)**1.25*vv+(u+1.25*v*(1+X)**.25)*X*logxp
        C=min(F,Cmax)
        xi=(u+1.25*v*z**.25)*y/(B+C) if free else 0.
        rho=((.4*u*z*logxp+v*z**1.25*vv) if free else
             (u*(.4+.6*X**.2)*logxp+v*vv))/(B+C)
        theta=w*np.log1p(np.sqrt(y**3/(X**.4*(1+min(y,X**.2)))))
        tdot=Z**2/NU**3
        fac=f*phase
        data[:6].fill(0)
        data[:6,l%n]=np.vstack([fac,fac*(1j*l),-fac*l*l])
        data[:6]=np.fft.ifft(data[:6],axis=1)*n
        fn(n,shift,NU,t,c,d,B,F,bar,C,bp,cap/np.sqrt(Z),data.ctypes.data,out.ctypes.data)
        q1,q2,Da,dCF,S,qf,Daf,Sf,Ef,H,joint,paid,df,gap,gmax,sp=out
        G=w*(q1+q2-.75*Da-dCF-rho*S)
        A0=G-w*xi*omega*S
        ak=0. if record else NU**2*theta*omega
        A=A0+KAPPA*ak
        J=w*(qf-.75*Daf-Fp*Sf/(B+F)-paid)
        # One-sided screens. An upper <1 suffices, without evaluating Phi.
        phi=w*sp*np.log1p(gmax/(C+B))/(NU**2*tdot)
        psi=phi+KAPPA*theta*max(omega,0)/tdot
        k1=w*xi*S/(NU**2*theta)
        if max(y*psi,y*phi,y*A/(NU**2*tdot))>=1 or k1+phi/theta>=KAPPA:
            raise ValueError((t,y,psi,phi,k1))
        # Hence Pi=A_+ for K3=1 on the sampled path.
        vals=[G,A0,ak,max(A,0),min(A,0),min(G,0),max(G,0),J,
              w*joint,w*paid,-wp*H,w*df,-wp*Ef,w*q1,w*q2,-.75*w*Da,
              -w*dCF,-w*rho*S]
        return np.array(vals), np.array([y,X,w,H,Ef,gap,edef,phi*y,psi*y,k1,
                                          np.max(abs(f[:,[0,-1]]))])

    # Columns: G, A0, coefficient of kappa, Pi, -A_-, -G_-, G_+, J, K,
    # m, -Hdw, dF, -E_Fdw, and the five contributions to G.
    accum=np.zeros(18)
    tables=[]
    tvals=[]
    totals=[]
    params=[]
    phases=[]
    for panel,(lo,hi) in enumerate(zip(times,times[1:])):
        grid=np.linspace(lo,hi,num+1)
        vals,pars=map(np.array,zip(*(rates(t,panel==2,panel==4 or panel==5) for t in grid)))
        # Save only cuts at complete Simpson-panel ends.
        step=(hi-lo)/num
        pieces=step/3*(vals[:-1:2]+4*vals[1::2]+vals[2::2])
        prim=accum+np.vstack((np.zeros(18),np.cumsum(pieces,axis=0)))
        accum=prim[-1].copy()
        tables.append((lo,hi,CubicSpline(grid[::2],prim)))
        start=0 if panel==0 else 1
        tvals.extend(grid[::2][start:])
        totals.extend(prim[start:])
        params.extend(pars[::2][start:])
        phases.extend([panel]*(len(prim)-start))

    def integral_at(s):
        for lo,hi,fun in tables:
            if s<=hi+1e-12:
                return fun(min(s,hi))
        raise ValueError(s)

    rows=[]
    for t,allv,par,panel in zip(tvals,totals,params,phases):
        y,X,w,H,Ef,gap,edef,pd,po,k1,edge=par
        if t<=t1:
            left,right=0.,t
        elif t<first:
            left,right=0.,brentq(lambda s:state(s)[0]/z0-y,0.,t1)
        elif t<=peak:
            left=right=t
        elif t<=trough:
            left,right=peak,t
        elif t<end:
            left,right=peak,brentq(lambda s:state(s)[0]/z0-y,peak,trough)
        else:
            left=right=t
        # The spline is used only on an already completed descending leg.
        if right==left:
            on=np.zeros_like(allv)
        else:
            on=(allv if right==t else integral_at(right))-integral_at(left)
        off=allv-on
        scale=NU**2*(1+np.log1p(np.log(X)))
        Bh=w*H+allv[10]
        memory=allv[12]
        pm=allv[9]
        jxi=on[1]-on[0]
        # S' integrates to zero on the complement, independently of kappa.
        rest=off[1]
        drop=on[0]
        exact=rest+drop+jxi+params[0][3]-Bh-pm
        # Use the independent F test for the target and each temporal piece.
        jsum=allv[7]
        cost=allv[11]+memory+w*Ef-params[0][4]-pm
        control=allv[8]+w*gap-pm
        pi_off=off[3]
        debtN=off[4]
        debtD=on[5]
        paidD=on[6]
        rows.append(dict(case=case,lane=lane,panel=panel,T=t,y=y,X=X,w=w,
            D_start=left,D_end=right,D_G=drop,N_A=rest,raw_sum=drop+rest,
            J_xi=jxi,H_initial=params[0][3],B_H=Bh,P_m=pm,
            D_target=on[7],N_target=off[7],target=jsum,rhs_without_C=scale,
            required_C=jsum/scale,target_from_C=exact,defect_C=jsum-exact,
            target_from_K=control,defect_K=jsum-control,
            target_from_cost=cost,defect_cost=jsum-cost,terminal_edge=w*gap,
            I_R=allv[8]-pm,irreversible=allv[11]+memory,terminal_EF=w*Ef,
            D_remaining=debtD,N_remaining=debtN,remaining_sum=debtD+debtN,
            D_paid=paidD,N_Pi=pi_off,Pi_all=allv[3],A_negative_all=allv[4],
            A_integral=allv[1]+KAPPA*allv[2],storage=-KAPPA*allv[2],
            reclass_defect=KAPPA*off[2],psi_D_upper_y=pd,psi_upper_y=po,
            K1_sample=k1,energy_defect=edef,edge_mode=edge,
            int_AG=allv[13],int_mixed=allv[14],int_turn=allv[15],
            int_diff=allv[16],int_rho=allv[17]))
    return rows,times


def save(name,rows):
    with (HERE/name).open('w',newline='') as f:
        writer=csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def launch(lane):
    with tempfile.TemporaryDirectory() as temp:
        fn=library(Path(temp)/'means.so')
        solver=solve(LANES[lane][1])
        allrows=[]
        for case in CASES:
            rows,times=run(fn,case,lane,solver)
            allrows.extend(rows)
            print(lane,case,'events',times,flush=True)
            keys=['T','D_G','N_A','raw_sum','D_target','N_target','target','required_C','D_remaining','N_remaining','J_xi']
            for r in [rows[i*(LANES[lane][2]//2)] for i in [3,5,7]]+[max(rows,key=lambda r:r['target']),max(rows,key=lambda r:r['required_C'])]:
                print(' '.join(f'{r[k]:.7g}' for k in keys))
            print({k:max(abs(r[k]) for r in rows) for k in
                ('psi_upper_y','K1_sample','energy_defect','edge_mode','defect_C','defect_K','defect_cost','reclass_defect')},flush=True)
        save(lane+'.csv',allrows)


if __name__=='__main__':
    import sys
    for lane in (sys.argv[1:] or LANES):
        launch(lane)
