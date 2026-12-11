import sys, json, zipfile, io, hashlib
from pathlib import Path
import numpy as np
root=Path(sys.argv[1]); nu=.04; I=np.eye(3)
ids={16451711705:'fda7d59f729faa7808e4aca889c1e8ad53c30403fb83e1d3bf1d25de7430a09d',16452387591:'b5717337651f4aaa9bbeaa18a0a7fdd493dfaf17796bc1b77f3d7c87d86712a0',16450872102:'594d028c1e32f21a6417d0cfd181dd363764d3355bfc147035ec1d7041afec68',16449494020:'71b9e01cefa79c6be9a530d0ab032af1e7b5ae8c395a2f30e42a90c381cd5e8a',16450327475:'e86f9bf72e2bcf850f160d8cc6a44f8b2844063c4bb9d22e44b875b5dd610707'}
def dev(x): return x-np.trace(x,axis1=-2,axis2=-1)[...,None,None]*I/3
def norm(x): return np.linalg.norm(x,axis=(-2,-1))
def openzip(i,d):
 p=root/f'audit_{i}.zip'; assert hashlib.sha256(p.read_bytes()).hexdigest()==d
 z=zipfile.ZipFile(p); assert z.testzip() is None; return z
for i,d in ids.items():
 with openzip(i,d) as z:
  rows=[]; maximum=0.; joint_max=0.; count=0
  for n in sorted(n for n in z.namelist() if n.endswith('.npz')):
   a=np.load(io.BytesIO(z.read(n))); F=a['F']; G=a['G'].transpose(0,3,1,2)
   C=F@F.transpose(0,2,1); B=C/np.trace(C,axis1=1,axis2=2)[:,None,None]
   W=np.sum(G*G,axis=(1,2,3)); M=np.einsum('nkij,nlij->nkl',G,G)
   O=dev(4*np.sum(G@G,axis=1)-4*np.einsum('nk,nkij->nij',np.einsum('nij,nkij->nk',B,G),G)-4*W[:,None,None]*B); Cc=-2*dev(M); T=O+Cc
   D=a['D']; Sabs=np.sqrt(D/(2*nu)); y=a['rateparts'][:,1:]; J=y.sum(1); cap=Sabs*norm(T)
   maximum=max(maximum,float(np.max(np.abs(J)-cap)),float(np.max(np.abs(y[:,0])-Sabs*norm(O))),float(np.max(np.abs(y[:,1])-Sabs*norm(Cc))),float(np.max(cap-12*np.sqrt(2/3)*Sabs*W)))
   U=np.stack([O.reshape(-1,9),Cc.reshape(-1,9)],axis=1); scale=np.maximum(norm(O)+norm(Cc),1e-100); U=U/scale[:,None,None]; yy=y/scale[:,None]; L,s,V=np.linalg.svd(U,full_matrices=False)
   ok=s[:,1]>1e-8*np.maximum(s[:,0],1e-100); minD=np.zeros(len(W)); minD[ok]=2*nu*np.sum((np.einsum('nki,nk->ni',L,yy)[ok]/s[ok])**2,axis=1)
   joint_max=max(joint_max,float(np.max(np.sqrt(np.divide(minD,D,out=np.zeros_like(D),where=D>0)))))
   scalarD=np.divide(2*nu*J**2,norm(T)**2,out=np.zeros_like(W),where=norm(T)>1e-12)
   rows.append([int(n[-8:-4])/100,float(D.mean()),float(minD.mean()),float(scalarD.mean()),float(cap.sum()/max((12*np.sqrt(2/3)*Sabs*W).sum(),1e-100))]); count+=len(W)
  r=np.array(rows); m=r[:,0]<=.8+1e-8; ints=np.trapezoid(r[m,1:4],r[m,0],axis=0); print(i,count,maximum,joint_max,'joint/scalar through .8',*(ints[1:]/ints[0])); print('selected',r[np.isin(r[:,0],[.4,.8,.95,1.05,1.5])].tolist())
