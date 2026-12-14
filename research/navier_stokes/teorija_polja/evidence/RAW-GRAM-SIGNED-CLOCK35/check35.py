"""Full retained periodic NS: finite heat-clock normal form of signed Gram source."""
import json,sys,math
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent
for p in [ROOT.parent/'RAW-GRAM-UV34',ROOT.parent/'RAW-GRAM-TRIAD33',ROOT/'parent',ROOT.parent/'terminal34_gram']:
    if p.exists():sys.path.insert(0,str(p))
from check34 import NS, NU, initial34, helic, theta, curl
from parent27 import cross
M,B,U=1.,2.,4.
ELL=1/(NU*B**2); T=.02
CASES=[(24,.005,'multiscale',.02),(32,.005,'multiscale',.01),(24,.005,'multiscale',.01),(24,.0025,'multiscale',.01),(24,.005,'broad',.01)]
class Clock:
    def __init__(self,m):
        self.m=m;self.mask=m.mask&(m.r>0);self.r=m.r[self.mask];self.s=self.r**2;self.rad,self.bin=np.unique(self.r,return_inverse=True);self.xrad=np.array([-1,1])[:,None]*self.rad[None,:]
        self.th=theta(np.minimum(self.rad[:,None],self.rad[None,:]),B)
        self.input=m.r>M;self.uv=m.r>U;self.tail=self.r>B/2;self.spectator=self.r>B;self.lowleg=(self.r>M)&(self.r<=U)
    def weight(self,e):
        bs=np.stack([np.bincount(self.bin,weights=e[i],minlength=len(self.rad)) for i in range(2)])
        p=[np.sum(bs*self.xrad**j,axis=0) for j in range(3)]
        return (self.xrad**2*(self.th@p[0])[None,:]-2*self.xrad*(self.th@p[1])[None,:]+(self.th@p[2])[None,:])[:,self.bin]
    def dn(self,v,h):
        m=self.m;vp,hp,cv,ch=map(m.phys,[v,h,curl(m,v),curl(m,h)])
        return m.proj(m.fft(cross(hp,cv)+cross(vp,ch)))
    def eval(self,v,h=None):
        m=self.m;hv=helic(m,v)[:,:,self.mask];e=np.sum(abs(hv)**2,axis=1);g=self.weight(e)
        N=m.N(v*self.input)-m.N(v*self.uv)*self.uv;hn=helic(m,N)[:,:,self.mask];work=np.sum((hv.conj()*hn).real,axis=1);f=float(np.sum(g*work))
        if h is None:return f
        hh=helic(m,h)[:,:,self.mask];dg=self.weight(2*np.sum((hv.conj()*hh).real,axis=1));dn=self.dn(v*self.input,h*self.input)-self.dn(v*self.uv,h*self.uv)*self.uv;hdn=helic(m,dn)[:,:,self.mask]
        spectator=float(np.sum(dg*work));legs=float(np.sum(g*np.sum((hh.conj()*hn+hv.conj()*hdn).real,axis=1)))
        return f,spectator+legs,spectator,legs
    def caps(self,u,N):
        hu=helic(self.m,u)[:,:,self.mask];hn=helic(self.m,N)[:,:,self.mask];eu=np.sum(abs(hu)**2,axis=1);en=np.sum(abs(hn)**2,axis=1);au=np.sum(np.sqrt(eu),axis=0);an=np.sum(np.sqrt(en),axis=0);mb=float(eu[:,self.spectator].sum());mt=float(eu[:,self.tail].sum());db=float(np.sum(eu[:,self.spectator]*self.s[self.spectator]));A=float(np.sum(self.r[self.lowleg]*au[self.lowleg]));AN=float(np.sum(self.r[self.lowleg]*an[self.lowleg]));a2=float(np.sum(au[self.tail]**2));n2=float(np.sum(an[self.tail]**2));crossmass=float(np.sum(np.sqrt(eu[:,self.spectator]*en[:,self.spectator])));J=float(np.sum((np.sqrt(mb)*self.r[self.tail]+np.sqrt(db))**2*au[self.tail]**2));return dict(source=18*A*J,primitive=27*A*mb*mt/NU,correction=13.5/NU*(2*crossmass*A*a2+mb*AN*a2+2*mb*A*np.sqrt(a2*n2)))
    def integrate(self,u,N,order=6,heat_direction=False):
        z,w=np.polynomial.legendre.leggauss(order);edges=ELL*np.array([0,1/64,1/16,1/4,1/2,1.]);acc=np.zeros(4)
        for a,b in zip(edges[:-1],edges[1:]):
            for s,weight in zip((a+b)/2+(b-a)*z/2,w*(b-a)/2):
                heat=np.exp(-NU*s*self.m.s);v=heat*u;h=-NU*self.m.s*v if heat_direction else heat*N;acc+=weight*np.array(self.eval(v,h))
        return acc
    def rate(self,u,N,order=6):
        f=self.eval(u);fheat=self.eval(np.exp(-NU*ELL*self.m.s)*u);acc=self.integrate(u,N,order);caps=self.caps(u,N)
        assert abs(f)<=caps['source']+1e-10*max(1.,caps['source'])
        assert abs(fheat)<=math.exp(-3.5*NU*B*B*ELL)*caps['source']+1e-10*max(1.,caps['source'])
        assert abs(acc[0])<=caps['primitive']+1e-10*max(1.,caps['primitive'])
        assert abs(acc[1])<=caps['correction']+1e-10*max(1.,caps['correction'])
        assert abs(acc[1]-acc[2]-acc[3])<=1e-10*max(1.,abs(acc[1]))
        return dict(F=f,Fheat=fheat,Phi=float(acc[0]),C=float(acc[1]),C_spectator=float(acc[2]),C_legs=float(acc[3]),caps=caps)

def run(n,dt,kind,duration=.02,order=6):
    T=duration; m=NS(n);u=initial34(m,kind);a=Clock(m);steps=round(T/dt);dt=T/steps;rows=[];keys=['F','Fheat','C','C_spectator','C_legs'];led=np.zeros(len(keys));maxedge=0.;maxdiv=0.;stages=0;maxledger=0.;max_fd=0.;max_clock=0.;max_quad=0.;max_primitive_ratio=0.;max_correction_ratio=0.
    def stage(u):
        nonlocal maxedge,maxdiv,stages,max_primitive_ratio,max_correction_ratio
        N=m.N(u);v=a.rate(u,N,order);e=np.sum(abs(u)**2,axis=0);maxedge=max(maxedge,float(np.sum(e*m.s**2*(np.max(abs(m.k),axis=0)>=int(n/3)-1))/max(np.sum(e*m.s**2),1e-300)));maxdiv=max(maxdiv,float(np.max(abs(np.sum(m.k*u,axis=0)))));stages+=1;max_primitive_ratio=max(max_primitive_ratio,abs(v['Phi'])/max(v['caps']['primitive'],1e-300));max_correction_ratio=max(max_correction_ratio,abs(v['C'])/max(v['caps']['correction'],1e-300));return N-NU*m.s*u,v,np.array([v[k] for k in keys]),N
    for j in range(steps+1):
        A,r,ra,N=stage(u)
        if j==0:p0=r['Phi']
        defect=abs(led[0]-(p0-r['Phi']+led[1]+led[2]));maxledger=max(maxledger,defect)
        rows.append(dict(t=j*dt,**r,integrals=dict(zip(keys,led.tolist())),clock_ledger_defect=defect))
        if j==0 or j==steps:
            fine=a.integrate(u,N,order+4);coarse=np.array([r['Phi'],r['C'],r['C_spectator'],r['C_legs']]);max_quad=max(max_quad,float(np.max(abs(fine-coarse))));heat=a.integrate(u,N,order+4,True);clock=abs(heat[1]-(r['Fheat']-r['F']));max_clock=max(max_clock,clock)
            eps=1e-5/max(1.,np.linalg.norm(N));fd=(a.eval(u+eps*N)-a.eval(u-eps*N))/(2*eps);der=a.eval(u,N)[1];max_fd=max(max_fd,abs(fd-der))
        if j==steps:break
        b,_,rb,_=stage(u+dt*A/2);c,_,rc,_=stage(u+dt*b/2);d,_,rd,_=stage(u+dt*c);led+=dt*(ra+2*rb+2*rc+rd)/6;u=m.proj(u+dt*(A+2*b+2*c+d)/6)
    assert maxledger<1e-5 and max_fd<1e-5 and max_clock<1e-5 and max_quad<1e-5,(maxledger,max_fd,max_clock,max_quad)
    return dict(n=n,dt=dt,kind=kind,nu=NU,T=T,M=M,B=B,U=U,ell=ELL,quadrature_order=order,stage_evaluations=stages,max_clock_ledger=maxledger,max_directional_fd=max_fd,max_heat_clock_defect=max_clock,max_quadrature_difference=max_quad,Q_edge=maxedge,div=maxdiv,max_primitive_cap_ratio=max_primitive_ratio,max_correction_cap_ratio=max_correction_ratio,rows=rows)
if __name__=='__main__':
    ids=range(len(CASES)) if len(sys.argv)==1 else map(int,sys.argv[1:])
    for i in ids:
        d=run(*CASES[i]);(ROOT/f'part{i}.json').write_text(json.dumps(d,indent=2));print(json.dumps({k:v for k,v in d.items() if k!='rows'}),flush=True)
