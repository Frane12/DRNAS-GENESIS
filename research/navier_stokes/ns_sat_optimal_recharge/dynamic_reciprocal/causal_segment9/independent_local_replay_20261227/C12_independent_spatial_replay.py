#!/usr/bin/env python3
"""Independent frozen C12 spatial replay; no new PDE integration.
Input: extracted original C12 primary Actions artifact (report.json and fields/).
All fields are SHA256-checked. Direct Q and QK use independent Fourier spatial
contractions. The comparison recovers Q,QK from archived physical tangents.
V3 is independently evaluated both by product-rule gradient and log Laplacian.
No reserve debit, continuum record certificate, or R3 inference.
"""
import argparse
import numpy as np,json,hashlib,time
from scipy.fft import fftn,ifftn,fftfreq,fftshift,ifftshift
from pathlib import Path
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('input',type=Path,help='Extracted original artifact directory')
parser.add_argument('output',type=Path,help='Output JSON')
parser.add_argument('--grid',type=int,default=96)
parser.add_argument('--time',type=float,default=None,help='Optional single stored time')
parser.add_argument('--workers',type=int,default=2)
args=parser.parse_args()
R=json.loads((args.input/'report.json').read_text()); nu=R['nu']; L=args.grid; workers=args.workers
assert R['N']==48 and abs(nu-.0002)<1e-15 and abs(R['T']-.6)<1e-12
assert L>=96 and L%2==0
axes=(-3,-2,-1)
k=fftfreq(L)*L; ks=[k[:,None,None],k[None,:,None],k[None,None,:]]; k2=sum(a*a for a in ks)
F=lambda a:fftn(a,axes=axes,norm='forward',workers=workers)
I=lambda a:ifftn(a,axes=axes,norm='forward',workers=workers).real
avg=lambda a:np.mean(a,dtype=np.float64)
dot=lambda a,b:np.einsum('i...,i...->...',a,b)

def check(row):
 t=row['t']; path=args.input/'fields'/row['field_file']; assert hashlib.sha256(path.read_bytes()).hexdigest()==row['field_sha']; orig=np.load(path)['uh']; N=orig.shape[-1]; h=(L-N)//2
 uh=ifftshift(np.pad(fftshift(orig,axes=axes),((0,0),(h,h),(h,h),(h,h))),axes=axes)
 w_hat=1j*np.stack([ks[1]*uh[2]-ks[2]*uh[1],ks[2]*uh[0]-ks[0]*uh[2],ks[0]*uh[1]-ks[1]*uh[0]])
 U=np.sum(abs(uh)**2); Z=np.sum(abs(w_hat)**2); A=np.sum(k2*k2*np.sum(abs(uh)**2,axis=0)); c=Z/U;m=A/Z
 w=I(w_hat); G=np.stack([I(1j*ka*uh) for ka in ks],axis=1); S=(G+G.swapaxes(0,1))/2; qv=np.einsum('ij...,j...->i...',S,w)
 rho=dot(w,w)/Z; eps=1/16;r=rho+eps;b=np.log1p(rho/eps); B=avg(rho*b); C0=avg(rho-eps*b); Be=B-C0; W=b-B; theta=W/Be
 j=dot(w,qv)/Z;p=avg(j);k0=p-nu*m; vv=qv-p*w; h0=j-k0*rho
 dw=np.stack([I(1j*ka*w_hat) for ka in ks],axis=1); qhat=F(qv); dq=np.stack([I(1j*ka*qhat) for ka in ks],axis=1)
 d=np.einsum('ij...,ij...->...',dw,dw)/Z; dr=2*np.einsum('i...,ij...->j...',w,dw)/Z; gv=dr/r
 divf=np.zeros_like(w); Hwsq=np.zeros_like(rho); Hvsq=np.zeros_like(rho); Lapv=np.zeros_like(rho); grad_d=np.zeros_like(w)
 for a in range(3):
  for l in range(a,3):
   ddw=I(-ks[a]*ks[l]*w_hat); ddu=I(-ks[a]*ks[l]*uh); mul=2 if a!=l else 1
   Hwsq+=mul*dot(ddw,ddw)/Z; hess=2*(dot(dw[:,a],dw[:,l])+dot(w,ddw))/Z/r - dr[a]*dr[l]/r**2
   Hvsq+=mul*hess*hess
   divf+=dw[a,l]*ddu; grad_d[a]+=2*dot(dw[:,l],ddw)/Z
   if a!=l:
    divf+=dw[l,a]*ddu; grad_d[l]+=2*dot(dw[:,a],ddw)/Z
   else: Lapv+=hess
 # Genuine independent derivative of density-gradient energy in V3.
 V3a=nu**2*avg(-4*dot(gv,grad_d)); V3b=nu**2*avg(4*d*Lapv)
 vparts=[nu**2*avg(-2*(b+B)*Hwsq),nu**2*avg(-r*Hvsq),V3a,nu**2*avg(2*d*dot(gv,gv)),nu**2*avg(-2*d*d/r)]
 strain=np.einsum('ij...,ik...,kj...->...',dw,dw,G); mixed=np.einsum('ij...,ij...->...',dw,dq)
 common=[2*avg(h0*h0/r),-2*nu/Z*avg((b+B)*strain),-nu*avg(r*np.einsum('i...,ij...,j...->...',gv,S,gv)),sum(vparts)]
 def terms(weight,coeff):return [avg(weight*dot(vv,vv))/Z,common[0],-2*nu/Z*avg(weight*dot(w,divf)),coeff*avg(mixed),common[1],common[2],common[3]]
 q=terms(b-C0,2*nu*(B+C0)/Z);qk=terms(W,4*nu*B/Z); den=2*nu**2*c*c*Be; Q=sum(q)/den;QK=sum(qk)/den
 # Independently compute full pressure via Fourier Poisson and its contractions.
 ph=np.divide(F(np.einsum('ij...,ji...->...',G,G)),k2,out=np.zeros_like(uh[0]),where=k2>0)
 pm=0.;pc=0.
 for a in range(3):
  for l in range(a,3):
   v=I(-ks[a]*ks[l]*ph)*w[a]*w[l]/Z*(-(2 if a!=l else 1));pm+=avg(v);pc+=avg(theta*v)
 n=row['norms']; chi=n['chi']; xi=max(0.,1-1/chi); Y=n['x']/(nu*c); pi=p/(nu*c); Kc=m/c;De=(n['Db']+n['IF']/2)/(c*Be);lam=B/Be
 ct=c*(n['Zt']/Z+2*nu*Z/U); Yt=(n['x_prime']-n['x']*ct/c)/(nu*c);pit=(n['p_prime']-p*ct/c)/(nu*c); sp=2*nu*c
 Qphys=(pit+Yt)/sp+(1+chi)*(pi+Y)+.5*((pi+Y)**2+Y*Y)-(pm+pc)/(2*nu**2*c*c)
 Qrec=Qphys-(2*Kc*Y+(1-lam)*pi*Kc+(2*chi-pi)*De+2*De*Y)
 de=nu*(n['Db']+n['IF']/2)/Be; QKrec=(n['x_prime']-pc+2*(k0+n['x']-2*de)*n['x'])/(2*nu**2*c*c)-(Kc*Y-lam*pi*Kc+(2*chi-pi)*De)
 ae=1+chi+Y-2*De;P0=.5*(pi+Y)**2+.5*Y*Y+(1+chi)*(pi+Y)-chi-2*(Kc+De)*Y+(lam-1)*pi*Kc-(chi-Kc)*De;P1=(ae-Kc+chi)*Y*Y+(lam*pi*Kc-(chi-Kc)*De)*Y
 scalar=xi*(P0+.2*P1); record=np.log(max(z['norms']['U']*z['norms']['Z'] for z in R['rows'] if z['t'] <= t+1e-14)/(R['rows'][0]['norms']['U']*R['rows'][0]['norms']['Z']))
 ans=dict(t=t,Q=Q,QK=QK,Qrec=Qrec,QKrec=QKrec,err=max(abs(Q-Qrec)/max(abs(Q),abs(Qrec)),abs(QK-QKrec)/max(abs(QK),abs(QKrec))),visc=sum(vparts),V3a=V3a,V3b=V3b,V3err=abs(V3a-V3b)/max(abs(V3a),abs(V3b)),p_err=abs(p-n['p']),combined=xi*(Q+.2*Y*QK),rate=scalar*sp/(1+record),terms=q,termsK=qk)
 return ans

out=[]
for row in R['rows']:
 if args.time is not None and abs(row['t']-args.time)>1e-12:continue
 start=time.monotonic();z=check(row);out.append(z); print(json.dumps({k:v for k,v in z.items() if k not in ['terms','termsK']}), 'sec', round(time.monotonic()-start,2),flush=True)
 args.output.write_text(json.dumps(out,indent=2)+'\n')

assert out, 'No matching stored field'
assert all(x['err']<1e-6 and x['V3err']<1e-6 for x in out), 'Numerical replay gate failed'
