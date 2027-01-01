"""Adversarial initial-condition optimization with fixed E and Z, allowing
shell population changes inside a finite spherical support. Full NS replays separate."""
from worst3d import *
from scipy.optimize import brentq
def retract(g,b,E,Z,cut):
 b=g.project(b)*cut
 w=g.weight*np.sum(abs(b)**2,axis=0);q=g.q;active=w>1e-300
 target=Z/E
 def ratio(beta):
  exponent=beta*q[active];a=exponent.max()
  ww=w[active]*np.exp(exponent-a)
  return float(ww@q[active]/ww.sum()-target)
 lo=-1.;hi=1.
 while ratio(lo)>0:lo*=2
 while ratio(hi)<0:hi*=2
 beta=brentq(ratio,lo,hi,xtol=1e-14)
 f=beta*q/2;f-=f[active].max();b=b*np.exp(np.clip(f,-745,0))
 return b*np.sqrt(2*E/inner(g,b,b))
def tangent(g,a,z,cut):
 z=g.project(z)*cut;qa=g.q*a
 M=np.array([[inner(g,a,a),inner(g,a,qa)],[inner(g,qa,a),inner(g,qa,qa)]])
 f=np.linalg.solve(M,[inner(g,a,z),inner(g,qa,z)])
 return z-f[0]*a-f[1]*qa
def run(ic,N,K,iters,nu,out):
 g=Mesh([N]*3,[1.,1.,1.]);assert K<=g.K.min()
 a,meta=load_ic(ic,g);E,Z=moments(g,a);cut=(g.q>0)&(g.q<=K*K);a=retract(g,a,E,Z,cut);hist=[P_value(g,Stage(g,a,nu))];start=time.time();graderr=None
 for i in range(iters):
  s=Stage(g,a,nu);p=hist[-1];z=tangent(g,a,P_grad(g,s),cut);norm=np.sqrt(inner(g,z,z))
  if norm<1e-13:break
  z/=norm
  if i==0:
   h=1e-6;fd=(P_value(g,Stage(g,retract(g,a+h*z,E,Z,cut),nu))-P_value(g,Stage(g,retract(g,a-h*z,E,Z,cut),nu)))/(2*h)
   graderr=abs(fd-norm)/max(1.,norm)
  step=.25
  for l in range(20):
   b=retract(g,a+step*z,E,Z,cut);val=P_value(g,Stage(g,b,nu))
   if val>p+1e-4*step*norm:break
   step*=.5
  else:break
  a=b;hist.append(val)
 E2,Z2=moments(g,a);cov=covariance(g,a);axes=min(cov['vorticity_eig'][0],cov['velocity_eig'][0],cov['gradient_axes_eig'][0])
 m=dict(kind='optimized_fixed_EZ',parent=Path(ic).name,K=K,E=E2,Z=Z2,P_initial=hist[0],P=hist[-1],visc=nu*inner(g,g.q*a,g.q*a),cov=cov,min_three_axis=axes,gradient_relative_error=graderr,history=hist,iterations=len(hist)-1)
 save_ic(out,g,a,m);print(out,'P',hist[0],'->',hist[-1],'E,Z',E2,Z2,'axes',axes,'grad',graderr,'elapsed',time.time()-start)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--ic',required=True);p.add_argument('--N',type=int,required=True);p.add_argument('--K',type=int,required=True);p.add_argument('--iters',type=int,default=120);p.add_argument('--nu',type=float,default=.0001);p.add_argument('--out',required=True);run(**vars(p.parse_args()))
