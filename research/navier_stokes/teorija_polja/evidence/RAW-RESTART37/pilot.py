import numpy as np
from itertools import product

def start(A=1):
 m={}
 def pair(k,a,sine=False):
  m[k]=np.array(a,dtype=complex)*(-.5j if sine else .5);m[tuple(-x for x in k)]=m[k].conj()
 pair((1,0,0),(0,16/15,0),True);pair((0,1,0),(0,0,1/15),True);pair((0,0,1),(1/15,0,0),True)
 pair((5,5,1),(5*A,-5*A,0));pair((6,5,1),(5*A,-6*A,0));return m

def conv(m,n):
 out={}
 for p,a in m.items():
  for q,b in n.items():
   k=tuple(x+y for x,y in zip(p,q));v=-1j*(a@q)*b
   if k!=(0,0,0):out[k]=out.get(k,0)+v
 return {k:v-np.dot(k,v)*np.array(k)/np.dot(k,k) for k,v in out.items() if np.linalg.norm(v-np.dot(k,v)*np.array(k)/np.dot(k,k))>1e-10}
if __name__=='__main__':
 m=start();n=conv(m,m);f={k:n.get(k,0)-.016*np.dot(k,k)*m.get(k,0) for k in set(m)|set(n)}
 a=conv(m,f);b=conv(f,m)
 print(len(m),len(n),len(f),len(set(f)|set(a)|set(b)),max(max(map(abs,k)) for k in set(f)|set(a)|set(b)))
