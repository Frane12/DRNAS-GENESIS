import json,sys
from pathlib import Path
import numpy as np, scipy.fft as fft
from evolve import Grid,embed,initial,dot,cross,energy,nu

def audit(g,u,cut,t,label):
 h=Grid(fft.next_fast_len(5*cut+2));u=embed(u,g,h);k=h.k;k2=h.k2;a=k2*u;b=h.nonlinear(u);w=b-nu*a
 v=h.inv(u);om=h.inv(h.curl(u));ar=h.inv(a);br=h.inv(b);wr=h.inv(w);curlw=h.inv(h.curl(w));Nw=cross(wr,om)+cross(v,curlw)
 E,Z,D=energy(u,h);P=dot(a,b);H=P-D;Pt=dot(k2*w,b)+float(np.mean(np.sum(ar*Nw,axis=0)));Dt=2*nu*dot(a,k2*w);Ht=Pt-Dt
 W=dot(w,w)/2;Wb=dot(b,b)/2;Wbdot=float(np.mean(np.sum(br*Nw,axis=0)));Wdot=float(np.mean(np.sum(wr*Nw,axis=0)))-nu*dot(w,k2*w)
 grad=np.stack([h.inv(1j*k[j]*u) for j in range(3)],axis=1);S=.5*(grad+grad.swapaxes(0,1));bs=-float(np.mean(np.einsum('ixyz,ijxyz,jxyz->xyz',br,S,br)));ws=-float(np.mean(np.einsum('ixyz,ijxyz,jxyz->xyz',wr,S,wr)))
 T=np.zeros_like(br);T1=0.
 for j in range(3):
  q=h.inv(1j*k[j]*h.curl(u)); T+=cross(grad[:,j],q);T1+=float(np.mean(np.einsum('ixyz,ijxyz,jxyz->xyz',q,S,q)))
 bT=float(np.mean(np.sum(br*T,axis=0)));bgrad=dot(b,k2*b)
 expected_Wb=bs-nu*bgrad-2*nu*bT;expected_W=ws-nu*dot(w,k2*w)
 adj=float(np.mean(np.sum(ar*(cross(br,om)+cross(v,h.inv(h.curl(b)))),axis=0)))
 Rdirect=Pt+Wbdot/nu;Rreduced=adj+bs/nu-2*nu*T1-2*bT
 m=Z/(2*E);delta_scaled=2*nu*(a-m*u)-b
 square_res=4*nu*H-(2*Wb-2*nu**2*Z**2/E-dot(delta_scaled,delta_scaled))
 return dict(label=label,t=t,E=E,Z=Z,H=H,Hprime=Ht,Pprime=Pt,Wb=Wb,W=W,Wbprime_direct=Wbdot,Wbprime_expected=expected_Wb,Wbprime_res=Wbdot-expected_Wb,Wprime_direct=Wdot,Wprime_expected=expected_W,Wprime_res=Wdot-expected_W,bgrad=bgrad,Pprime_N_self=bgrad,Pprime_N_adj=adj,Rdirect=Rdirect,Rreduced=Rreduced,Rres=Rdirect-Rreduced,redundancy_storage_res=nu*H+W-Wb+nu*D/2,redundancy_derivative_res=nu*Ht+Wdot-Wbdot+nu*Dt/2,square_res=square_res)
if __name__=='__main__':
 out=[];g=Grid(32);out.append(audit(g,initial(g),9,0,'initial'))
 for x in sys.argv[1:]:
  a=np.load(x);g=Grid(int(a['n']));out.append(audit(g,a['u'],int(a['cut']),float(a['t']),x))
 print(json.dumps(out,indent=2))
