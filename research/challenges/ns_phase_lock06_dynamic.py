#!/usr/bin/env python3
"""Dynamic signed pressure/radial-velocity correlation; finite T3 diagnostics only."""
import argparse,json,math
from pathlib import Path
import numpy as np
from scipy.special import erf
import sympy as sy
import ns_phase_lock05_core_shells as previous
p=previous.p
p.GRIDS["space"]=(128,2,1.)
RADII=(.125,.25,.5,1.,1.5)
SCOPE="T3_DYNAMIC_CORRELATION_EMPIRICAL_ONLY"

def audit():
    x,y=sy.symbols("x y",positive=True)
    W=1/(2+y*y)
    b=(y*y-6)/(y*y+2)
    d=W*(sy.Rational(1,4)+b*b/4)
    dp=sy.diff(W,y)*(sy.Rational(1,4)+b*b/4)+W*8*y*b/(y*y+2)**2
    assert sy.simplify(sy.diff(d,y)-dp)==0
    s=sy.symbols("s",real=True)
    R,A,F=[sy.Function(k)(s) for k in ("R","A","F")]
    chi=F/sy.sqrt(R*A)
    assert sy.simplify(sy.diff(chi,s)-(sy.diff(F,s)/sy.sqrt(R*A)-chi*(sy.diff(R,s)/R+sy.diff(A,s)/A)/2))==0
    W1=sy.erf(y/2)/y
    assert sy.simplify(sy.diff(W1,y,2)+(2/y+y/2)*sy.diff(W1,y)+W1/2)==0
    # Pressure evolution: -Delta p_t = partial_i partial_j(u_it u_j+u_i u_jt).
    # In rotational form Delta B_t = div(u_t x omega + u x omega_t).
    # Countercontrol: changing relative orientation can increase correlation
    # while amplitude of both vectors is fixed. Not an NS trajectory.
    q=sy.symbols("q",real=True)
    a=sy.Matrix([1,0]); v=sy.Matrix([sy.sin(q),sy.cos(q)])
    assert sy.simplify(v.dot(v)-1)==0
    assert sy.diff(a.dot(v),q).subs(q,0)==1
    old=previous.audit()
    return dict(scope="EXACT_DYNAMIC_IDENTITY_ONLY",checks=5,parent_fixtures=old["fixtures"],
        correlation_sign="NOT_FIXED_BY_ALGEBRA",pressure_evolution="FULL_ROTATIONAL_POISSON",
        independent_review="PENDING",universal_regularity="UNKNOWN")

def taper(r,a,b):
    v=np.clip((r-a)/(b-a),0,1)
    return np.clip(1-10*v**3+15*v**4-6*v**5,0,1)

class Dynamic(p.Adversary):
    def __init__(self,case,grid):
        super().__init__(case,grid)
        self.m=self.rad<1.5
        self.r=self.rad[self.m]
        self.unit0=self.unit[:,self.m]
        cuts=[taper(self.r,r/2,r) for r in RADII[:-1]]+[taper(self.r,1.,1.5)]
        self.shells=[cuts[0]]+[b-a for a,b in zip(cuts,cuts[1:])]
        assert all(np.min(z)>=-1e-14 for z in self.shells)
        assert np.max(np.abs(sum(self.shells)-cuts[-1]))<1e-12
        self.shells=[np.maximum(z,0.) for z in self.shells]

    def diagnostic(self,t):
        tau=p.T-t; root=math.sqrt(tau); y=self.r/root
        u,raw=self.state(self.v)
        omega=self.ifft(1j*self.cross(self.k,self.v))
        hd=-self.k2*self.v
        hn=self.project(raw)
        ht=hd+hn
        ud=self.ifft(hd); un=self.ifft(hn); ut=ud+un
        ot=self.ifft(1j*self.cross(self.k,ht))
        div=lambda h:1j*np.sum(self.k*h,axis=0)
        B=self.ifft(-div(raw)*self.inv)[self.m]
        rawt=self.fft(self.cross(ut,omega)+self.cross(u,ot))*self.mask
        Bt=self.ifft(-div(rawt)*self.inv)[self.m]
        # All derivatives below in s=-log(tau).
        ur=np.sum(u[:,self.m]*self.unit0,axis=0)
        urs_d=tau*np.sum(ud[:,self.m]*self.unit0,axis=0)
        urs_n=tau*np.sum(un[:,self.m]*self.unit0,axis=0)
        Bs=tau*Bt
        e=.5*np.sum(u[:,self.m]**2,axis=0)
        g2=np.zeros_like(self.r)
        for j in range(3):
            g=self.ifft(1j*self.k[j]*self.v)[:,self.m]
            g2+=np.sum(g*g,axis=0)
        W1=np.divide(erf(y/2),y,out=np.full_like(y,1/math.sqrt(math.pi)),where=y>0)
        W1p=np.divide(y*np.exp(-y*y/4)/math.sqrt(math.pi)-erf(y/2),y*y,out=np.zeros_like(y),where=y>0)
        W1pp=-np.divide(2*W1p,y,out=np.full_like(y,-1/(3*math.sqrt(math.pi))),where=y>0)-y*W1p/2-W1/2
        W2=1/(2+y*y); W2p=-2*y*W2**2
        W2pp=-2*W2**2+8*y*y*W2**3
        W=W1+W2; wp=W1p+W2p; wpp=W1pp+W2pp
        b=(y*y-6)/(y*y+2); damp=.25+b*b/4
        d=W2*damp; dp=W2p*damp+W2*8*y*b/(y*y+2)**2
        def M(x): return float(self.dv*np.sum(x))
        out=[]
        for i,z in enumerate(self.shells):
            h=z*d/root; hs=z*(d+y*dp)/(2*root)
            k=z*root*wp*wp/d
            ks=z*root*(-wp*wp/d+y*(2*wp*wpp/d-wp*wp*dp/(d*d)))/2
            q=z*wp; qs=z*wpp*y/2
            km=M(k)
            c=M(k*B)/km if km>0 else 0.
            dev=B-c
            cs=(M(ks*dev)+M(k*Bs))/km if km>0 else 0.
            R=M(h*ur*ur); A=M(k*dev*dev)
            D=M(h*e); J=M(z*root*W*g2)
            F=M(q*dev*ur); rawF=M(q*B*ur); gauge=M(q*ur)
            terms=dict(weight=M(qs*dev*ur),pressure=M(q*(Bs-cs)*ur),
                       viscosity=M(q*dev*urs_d),nonlinear=M(q*dev*urs_n))
            Fs=sum(terms.values())
            Rs=M(hs*ur*ur)+2*M(h*ur*(urs_d+urs_n))
            As=M(ks*dev*dev)+2*M(k*dev*Bs)
            chi=F/math.sqrt(R*A) if R*A>1e-30 else None
            chis=Fs/math.sqrt(R*A)-.5*chi*(Rs/R+As/A) if chi is not None else None
            if chi is not None: assert abs(chi)<=1+1e-8
            assert R<=2*D+1e-9*max(1.,D)
            assert abs(rawF-F-c*gauge)<=1e-7*max(1.,abs(rawF),abs(F),abs(c*gauge))
            P=max(F,0.)**2/(2*D) if D>0 else 0.
            out.append(dict(radius=RADII[i],transition_cells=(RADII[i]/2 if i<4 else .5)/self.dx,
                            F=F,rawF=rawF,gauge_error=c*gauge,F_s=Fs,terms=terms,R=R,A=A,
                            chi=chi,chi_s=chis,R_s=Rs,A_s=As,D=D,J=J,P=P))
        return dict(t=float(t),s=-math.log(tau),shells=out)

    def run_dynamic(self):
        rows=[self.diagnostic(0.)]; t=0.; steps=0
        # Dense early sampling and near-horizon logarithmic sampling, same across grids.
        targets=np.unique(np.r_[np.linspace(0,p.END,161),p.T*(1-np.exp(-np.linspace(0,-math.log(1-p.END/p.T),81)))])
        for target in targets[1:]:
            while t<target-1e-14:
                old=self.ifft(self.v)
                vmax=float(np.sqrt(np.max(np.sum(old*old,axis=0))))
                dt=min(.0005*self.dt_factor,.1*self.dt_factor*self.dx/max(vmax,1e-12),target-t)
                assert dt>0 and math.isfinite(dt)
                self.step(dt);t+=dt;steps+=1
                assert steps<40000
            rows.append(self.diagnostic(float(target)))
        return rows,steps

def report(rows):
    s=np.array([r["s"] for r in rows])
    def I(x):return float(np.trapezoid(x,s))
    def ratio(a,b):return a/b if b>0 else None
    out=[]
    for i,r in enumerate(RADII):
        a=[x["shells"][i] for x in rows]
        F=np.array([x["F"] for x in a]); Fs=np.array([x["F_s"] for x in a])
        J=I([x["J"] for x in a]); D=I([x["D"] for x in a]); P=I([x["P"] for x in a])
        terms={k:I([x["terms"][k] for x in a]) for k in a[0]["terms"]}
        res=F[-1]-F[0]-I(Fs)
        scale=abs(F[-1]-F[0])+I(abs(Fs))
        chi=[x["chi"] for x in a]
        chis=[x["chi_s"] for x in a]
        defined=all(x is not None for x in chi)
        cres=(chi[-1]-chi[0]-I(chis)) if defined else None
        pos=chi and [max(x,0.) for x in chi if x is not None]
        out.append(dict(radius=r,transition_cells=a[0]["transition_cells"],
                        resolved=a[0]["transition_cells"]>=4,F_positive=I(np.maximum(F,0)),J=J,D=D,P=P,
                        P_over_J=ratio(P,J),gauge_abs=I([abs(x["gauge_error"]) for x in a]),
                        F_derivative_integrals=terms,F_derivative_relative=abs(res)/max(scale,1e-15),
                        chi_initial=chi[0],chi_final=chi[-1],chi_positive_peak=max(pos,default=0.),
                        chi_positive_growth_samples=sum(x is not None and x>0 and y is not None and y>0 for x,y in zip(chi,chis)),
                        chi_derivative_residual=cres))
    return dict(shells=out,P_over_J=ratio(sum(x["P"] for x in out),sum(x["J"] for x in out)))

def main():
    a=argparse.ArgumentParser()
    a.add_argument("--audit",action="store_true")
    a.add_argument("--case",choices=p.CASES,default="strong")
    a.add_argument("--grid",choices=p.GRIDS,default="base")
    a.add_argument("--out",type=Path,required=True)
    args=a.parse_args()
    if args.audit: v=audit()
    else:
        obj=Dynamic(args.case,args.grid);rows,steps=obj.run_dynamic()
        late=[r for r in rows if r["t"]>=.018]
        v=dict(scope=SCOPE,case=args.case,grid=args.grid,dx=obj.dx,steps=steps,samples=len(rows),
               full=report(rows),coarse=report(rows[::2]),late=report(late),series=rows,
               certificate=False,universal_regularity="UNKNOWN")
    args.out.mkdir(parents=True,exist_ok=False)
    (args.out/"result.json").write_text(json.dumps(v,indent=2,allow_nan=False)+"\n")
    print("NS_PHASE_LOCK06",json.dumps({k:x for k,x in v.items() if k not in ("series","coarse")},allow_nan=False))
if __name__=="__main__":main()
