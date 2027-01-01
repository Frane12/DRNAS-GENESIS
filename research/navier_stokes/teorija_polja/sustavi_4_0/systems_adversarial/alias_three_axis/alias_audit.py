"""Same-state, per-mode alias audit. No extra physics or energy source.
For a retained Fourier box K, compare N and N*>3K on the same coefficients.
The pressure Poisson source identity is checked before projection."""
from form_compare import *
from fractions import Fraction
def audit_pair(g,h,a,nu):
 assert np.array_equal(g.modes,h.modes)
 def terms(mesh):
  u=mesh.real(a);A=mesh.gradient(a);adv=mesh.hat(mv(A,u));q=mesh.hat(np.einsum('ij...,ji...->...',A,A))
  div=1j*np.sum(mesh.k*adv,axis=0);ra=-mesh.project(adv)-nu*mesh.q*a
  rr=rhs(mesh,a,nu,'rot')[0]
  rs=rhs(mesh,a,nu,'skew')[0]
  return ra,rr,rs,q,div
 coarse=terms(g);fine=terms(h);w=g.curl(a);res=[]
 for i,label in enumerate(('adv','rot','skew')):
  d=coarse[i]-fine[i];dw=g.curl(d);gd=sym(np.einsum('ik,jk,k->ij',w,dw.conj(),g.weight).real)
  vals=g.weight*np.sum(abs(d)**2,axis=0);top=np.argsort(vals)[-5:][::-1]
  res.append(dict(form=label,rhs_abs=float(np.sqrt(vals.sum())),rhs_relative=float(np.sqrt(vals.sum()/max(inner(g,fine[i],fine[i]),1e-300))),
   E_rate=inner(g,a,d),Z_rate=inner(g,g.q*a,d),G_rate=gd.tolist(),G_rate_max=float(np.max(abs(gd))),
   divergence=float(np.sqrt(np.sum(g.weight*abs(np.sum(g.k*d,axis=0))**2))),
   axis_norms=np.sqrt(np.sum(g.weight*abs(d)**2,axis=1)).tolist(),
   top=[dict(k=g.modes[:,j].tolist(),value=[[[float(z.real),float(z.imag)] for z in d[:,j]]][0],weight=float(vals[j])) for j in top]))
 norm=lambda x:float(np.sqrt(np.sum(g.weight*abs(x)**2)))
 ra=coarse[0]-coarse[1]
 # The two forms can have common defects: agreement does not replace overintegration.
 return dict(defects=res,product_identity_coarse=float(np.sqrt(inner(g,ra,ra))),product_identity_fine=float(np.sqrt(inner(g,fine[0]-fine[1],fine[0]-fine[1]))),
  poisson_coarse=norm(coarse[3]-coarse[4]),poisson_fine=norm(fine[3]-fine[4]),q_alias=norm(coarse[3]-fine[3]),div_adv_alias=norm(coarse[4]-fine[4]))
def exact_case(out):
 g=Mesh([13]*3,[1.,1.,1.],limit=np.array([6]*3));h=Mesh([19]*3,[1.,1.,1.],limit=np.array([6]*3));a=beltrami(g,6);r=audit_pair(g,h,a,1e-5)
 k=(12,6,6);l=(-1,6,6);d=sum(i*j for i,j in zip(k,l));ll=sum(i*i for i in l)
 # true gradient coefficient i*k/24, nonlinear adv RHS=-i*project(k)/24
 c=[(Fraction(i)-Fraction(d,ll)*j)/24 for i,j in zip(k,l)]
 idx={tuple(k):i for i,k in enumerate(g.modes.T)};j=idx[l];n=rhs(g,a,1e-5,'adv')[2][:,j]
 U=g.real(a);A=g.gradient(a);q=g.hat(np.einsum('ij...,ji...->...',A,A));div=1j*np.sum(g.k*g.hat(mv(A,U)),axis=0)
 r['alias_mode_exact']=dict(true_k=list(k),retained_k=list(l),imaginary_coefficient=[str(-x) for x in c],measured=[[float(z.real),float(z.imag)] for z in n],
   q_exact=str(-Fraction(sum(i*i for i in k),24)),div_adv_exact=str(-Fraction(d,24)),q_measured=[float(q[j].real),float(q[j].imag)],div_adv_measured=[float(div[j].real),float(div[j].imag)])
 Path(out).write_text(json.dumps(r,separators=(',',':'),allow_nan=False))
 print('exact',r['alias_mode_exact'],r['poisson_coarse'],r['product_identity_coarse'],flush=True)
def trajectory(K,ic,nu,T,dt,cfl,sample,out):
 g=Mesh([2*K+1]*3,[1.,1.,1.],limit=np.array([K]*3));h=Mesh([3*K+3]*3,[1.,1.,1.],limit=np.array([K]*3));a=read_ic(ic,h)
 rows=[];t=0.;i=0;steps=0;begin=time.time();ledger=np.zeros(4);E,Z=moments(h,a)
 while True:
  z=rhs(h,a,nu,'rot')
  if t>=i*sample-1e-12 or t>=T-1e-12:
   arow=audit_pair(g,h,a,nu);arow['t']=t;arow['reference_E']=moments(h,a)[0];arow['reference_Z']=moments(h,a)[1];rows.append(arow);i+=1
   Path(out).write_text(json.dumps(dict(K=K,N=g.shape[0],Npad=h.shape[0],nu=nu,T=T,rows=rows,steps=steps,elapsed=time.time()-begin),separators=(',',':'),allow_nan=False))
   print(t,'adv',arow['defects'][0]['rhs_abs'],'rot',arow['defects'][1]['rhs_abs'],'Poisson mismatch',arow['poisson_coarse'],'fine mismatch',arow['poisson_fine'],flush=True)
  if t>=T-1e-12:break
  speed=float(np.max(np.sum(abs(z[1])*(h.K*h.lens)[:,None,None,None],axis=0)))
  hh=min(dt,cfl/max(speed,1e-12),.6/(nu*max(h.q)),T-t,i*sample-t)
  if hh<1e-11:raise RuntimeError('step underflow')
  a,x=step(h,a,nu,'rot',hh,z);ledger+=x;t+=hh;steps+=1
if __name__=='__main__':
 p=argparse.ArgumentParser();sub=p.add_subparsers(dest='cmd',required=True)
 q=sub.add_parser('exact');q.add_argument('--out',required=True)
 q=sub.add_parser('trajectory');q.add_argument('--K',type=int,required=True);q.add_argument('--ic',required=True);q.add_argument('--nu',type=float,default=1e-5);q.add_argument('--T',type=float,default=.04);q.add_argument('--dt',type=float,default=.0025);q.add_argument('--cfl',type=float,default=.55);q.add_argument('--sample',type=float,default=.01);q.add_argument('--out',required=True)
 a=vars(p.parse_args());cmd=a.pop('cmd');(exact_case if cmd=='exact' else trajectory)(**a)
