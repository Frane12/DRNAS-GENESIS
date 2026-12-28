#!/usr/bin/env python3
"""Independent direct exact-mode t0 pressure, no FFT and no evolution."""
import numpy as np,json
nu=1e-8
U={(3,0,0):np.array([0,-3j,3]),(0,4,0):np.array([-4j,0,4]),(3,4,0):np.array([-.04j,.03j,-.05]),(0,0,2):np.array([.002,.002j,0])}
U.update({tuple(-np.asarray(k)):np.conj(v) for k,v in list(U.items())})
P={}
for k,a in U.items():
 for l,b in U.items():
  q=tuple(np.array(k)+np.array(l));lam=sum(z*z for z in q)
  if lam:P[q]=P.get(q,0)-np.dot(q,a)*np.dot(q,b)/lam
# Exact invariant physical cell [0,2pi/3]x[0,2pi/4]x[0,pi].
for N in (128,256,512):
 sums=np.zeros(6);zN=32;xx=np.arange(N)*2*np.pi/(3*N);yy=np.arange(N)*2*np.pi/(4*N)
 for iz in range(zN):
  z=iz*np.pi/zN;shape=(N,N);u=np.zeros((3,*shape));gu=np.zeros((3,3,*shape));p=np.zeros(shape);gp=np.zeros((3,*shape))
  for k,a in U.items():
   phase=np.exp(1j*(k[0]*xx[:,None]+k[1]*yy[None,:]+k[2]*z));u+=np.real(a[:,None,None]*phase)
   for j in range(3):gu[:,j]+=np.real(1j*k[j]*a[:,None,None]*phase)
  for k,a in P.items():
   phase=np.exp(1j*(k[0]*xx[:,None]+k[1]*yy[None,:]+k[2]*z));p+=np.real(a*phase)
   for j in range(3):gp[j]+=np.real(1j*k[j]*a*phase)
  speed=np.sqrt((u*u).sum(axis=0));dot=(u[:,None]*gu).sum(axis=0);grad=np.divide(dot,speed,out=np.zeros_like(dot),where=speed>0)
  sums+=np.array([np.mean(speed**3)/3,nu*np.mean(speed*np.sum(gu*gu,axis=(0,1))),nu*np.mean(speed*np.sum(grad*grad,axis=0)),np.mean(p*np.sum(u*grad,axis=0)),-np.mean(speed*np.sum(u*gp,axis=0)),np.mean(np.sum(u*u,axis=0))])/zN
 print(json.dumps(dict(cell=[N,N,zN],Y=sums[0],D_grad=sums[1],D_amp=sums[2],D3=sums[1]+sums[2],Wp=sums[3],Wp_grad=sums[4],pressure_residual=sums[3]-sums[4],U=sums[5])),flush=True)
