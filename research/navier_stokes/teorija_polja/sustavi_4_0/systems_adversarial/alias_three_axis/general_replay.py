"""Time replays of other Beltrami fields, analytically exact solution as ground truth."""
from refine_family import general
from form_compare import *
FIELDS={'3-4-5':([[3,4,0],[3,0,4],[0,3,4]],4),'all-coordinates':([[1,2,2],[2,1,2],[2,2,1]],2),'all-coordinates-large':([[3,6,6],[6,3,6],[6,6,3]],6)}
def run(name,N,form,nu,T,dt,cfl,sample,out):
 modes,K=FIELDS[name];g=Mesh([N]*3,[1.,1.,1.],limit=np.array([K]*3));a,k=general(g,modes);a0=a.copy();E0,Z0=moments(g,a);rows=[];ledger=np.zeros(4);t=0.;steps=0;i=0;begin=time.time();termination='time horizon'
 while True:
  z=rhs(g,a,nu,form);exact=a0*np.exp(-nu*k*k*t);rec=audit(g,a,nu,form,t,E0,Z0,ledger,exact=exact,first=z,steps=steps)
  if t>=i*sample-1e-12 or rec['Eratio']>1.05 or t>=T-1e-12:
   rows.append(rec);i=max(i+1,int(np.floor(t/sample+1e-8))+1)
   if rec['Eratio']>10 or rec['Zratio']>200:termination='numerical runaway';break
  if t>=T-1e-12:break
  h=min(dt,cfl/max(rec['speed'],1e-12),.6/(nu*max(g.q)),T-t,i*sample-t)
  if h<1e-11:raise RuntimeError('step underflow')
  a,x=step(g,a,nu,form,h,z);t+=h;steps+=1;ledger+=x
 Path(out).write_text(json.dumps(dict(name=name,K=K,N=N,form=form,nu=nu,T=T,dt=dt,cfl=cfl,rows=rows,termination=termination,elapsed=time.time()-begin),separators=(',',':'),allow_nan=False))
 print(name,N,form,termination,rows[-1]['t'],rows[-1]['Eratio'],rows[-1]['Zratio'],rows[-1]['relative_exact_error'],flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--name',required=True);p.add_argument('--N',type=int,required=True);p.add_argument('--form',required=True);p.add_argument('--nu',type=float,default=1e-5);p.add_argument('--T',type=float,default=2);p.add_argument('--dt',type=float,default=.005);p.add_argument('--cfl',type=float,default=.55);p.add_argument('--sample',type=float,default=.025);p.add_argument('--out',required=True);run(**vars(p.parse_args()))
