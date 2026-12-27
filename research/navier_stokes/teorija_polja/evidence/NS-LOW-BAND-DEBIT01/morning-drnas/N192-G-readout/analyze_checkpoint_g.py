"""One-field readout, no new integration. Cubic products exactly integrated on n>3K;
quartic pressure term on pad>4K. Full NS and projected time tangents separated."""
import sys,json,time,gc
from pathlib import Path
import numpy as np
from scipy import fft
from fourier import Grid,avg,dot,dd,mul,sym
def calc(path):
 tic=time.monotonic()
 with np.load(path,allow_pickle=False) as ck:
  h=ck['h'];n=int(ck['n']);nu=float(ck['nu']);t=float(ck['t'])
 g=Grid(n,nu); K=g.K;assert n>3*K
 wh=g.curl(h); w=g.inv(wh); A=g.grad(h); S=sym(A); del A
 B=mul(S,w); Z=.5*avg(dot(w,w)); P=avg(dot(w,B)); stretch=avg(dot(B,B))
 dw=g.grad(wh);D=nu*avg(dd(dw,dw))
 X=sum(avg(dot(dw[:,j],mul(S,dw[:,j]))) for j in range(3))
 I=sum(avg(S[j,k]*dot(dw[:,j],dw[:,k])) for j in range(3) for k in range(3))
 Y=W=0.
 for j,k in enumerate(g.k):
  Sj=sym(g.grad(1j*k*h));Y+=avg(dot(dw[:,j],mul(Sj,w)))
  W+=avg(np.einsum('ij...,jk...,ki...->...',S,Sj,Sj)); del Sj
 L=avg(dot(g.inv(-g.k2*wh),g.inv(-g.k2*wh)))
 ht=g.rhs(h); w_t=g.inv(g.curl(ht)); S_t=sym(g.grad(ht))
 pp=avg(2*dot(w_t,B)+dot(w,mul(S_t,w)))
 pd=2*nu*avg(dd(dw,g.grad(g.curl(ht))))
 del S,dw,B,w,w_t,S_t,ht,wh
 gc.collect()
 m=4*K+2;bg=Grid(m,nu,K)
 qh=np.zeros((3,m,m,m//2+1),complex)
 for x,Xs in [(slice(0,K+1),slice(0,K+1)),(slice(n-K,n),slice(m-K,m))]:
  for y,Ys in [(slice(0,K+1),slice(0,K+1)),(slice(n-K,n),slice(m-K,m))]:
   qh[:,Xs,Ys,:K+1]=h[:,x,y,:K+1]*(m/n)**3
 wp=bg.inv(bg.curl(qh)); q=np.zeros(wp.shape[1:])
 for j,k in enumerate(bg.k):
  v=bg.inv(1j*k*qh);q+=v[j]**2
  for i in range(j):q+=2*v[i]*bg.inv(1j*bg.k[i]*qh[j])
  del v
 ph=bg.f(q)*bg.inv2;del q
 pressure=0.
 for j,kj in enumerate(bg.k):
  for i,ki in enumerate(bg.k):
   hp=bg.inv(-ki*kj*ph);pressure-=avg(wp[i]*wp[j]*hp);del hp
 del wp,ph,qh
 pv=-2*nu*X-4*nu*Y; pn=stretch+pressure+pv; dn=2*nu*(X+Y-I)-2*nu**2*L
 H=P-D;R=P/D;G=max(P,0)**4/(Z*Z*D**3)
 # Signed terms of log G derivative from original full dynamics.
 terms=dict(stretch=4*stretch/P,pressure=4*pressure/P,visc_P=4*pv/P,enstrophy=-2*H/Z,D_nonlinear=-6*nu*(X+Y-I)/D,D_visc=6*nu**2*L/D)
 return dict(t=t,Z=Z,P=P,D=D,H=H,R=R,G=G,stretch=stretch,pressure=pressure,X=X,Y=Y,I=I,W=W,L=L,P_visc=pv,P_prime=pn,D_prime=dn,U=pn-R*dn,R_prime=(pn-R*dn)/D,logG_prime=sum(terms.values()),G_log_terms=terms,projected_P_prime=pp,projected_D_prime=pd,projected_logG_prime=4*pp/P-2*H/Z-3*pd/D,P_prime_projection_difference=pp-pn,D_prime_projection_difference=pd-dn,X2Y4W_error=X+2*Y+4*W,elapsed=time.monotonic()-tic)
with fft.set_workers(4):
 for path in sys.argv[1:]:
  print(json.dumps(calc(path)),flush=True)
