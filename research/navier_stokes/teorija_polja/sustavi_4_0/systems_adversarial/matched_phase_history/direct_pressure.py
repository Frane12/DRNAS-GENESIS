"""Independent same-stage velocity-only replay, full pressure source at nodes."""
from phase_history import *
def run2(N,which,T,dt,sample,out):
 g=Mesh([N]*3,[1.]*3);a,b,meta,pair=initial_pair(g);u=a if which=='grow' else b;nu=1e-4;gp=Mesh([4*int(g.K.max())+3]*3,g.lens,limit=g.K);k0=[np.fft.fftfreq(n,1/n) for n in gp.shape];k0[-1]=np.fft.rfftfreq(gp.shape[-1],1/gp.shape[-1]);kfull=np.meshgrid(*k0,indexing='ij',sparse=True);q=sum(x*x for x in kfull);iq=np.divide(1.,q,out=np.zeros_like(q),where=q>0);t=0;i=0;rows=[]
 while True:
  s=Stage(g,u,nu)
  if t>=i*sample-1e-10 or t>=T-1e-10:
   i+=1;sr,P,V,rem,rw=sources(g,gp,s,kfull,iq);pwork=float(np.sum(g.weight*np.sum((s.w.conj()*P).real,axis=0)));row=dict(t=t,Z=float(np.trace(s.masses[1],axis1=-2,axis2=-1).sum()),E=float(np.trace(s.masses[0],axis1=-2,axis2=-1).sum()),pressure_Pprime=pwork,source_P_norm=nrm(g,P),source_V_norm=nrm(g,V),source_R_norm=nrm(g,rem),residual_w_norm=nrm(g,rw));rows.append(row);write(out,dict(N=N,which=which,rows=rows));print(N,which,t,row,flush=True)
  if t>=T-1e-10:break
  speed=float(np.max(np.sum(abs(s.u)*(g.K*g.lens)[:,None,None,None],axis=0)));h=min(dt,.45/max(speed,1e-12),.6/(nu*max(g.q)),T-t,i*sample-t);b=Stage(g,u+h*s.R/2,nu);c=Stage(g,u+h*b.R/2,nu);d=Stage(g,u+h*c.R,nu);u=g.project(u+h*(s.R+2*b.R+2*c.R+d.R)/6);t+=h
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--N',type=int,required=True);p.add_argument('--which',required=True);p.add_argument('--T',type=float,default=.3);p.add_argument('--dt',type=float,default=.005);p.add_argument('--sample',type=float,default=.05);p.add_argument('--out',type=Path,required=True);run2(**vars(p.parse_args()))
