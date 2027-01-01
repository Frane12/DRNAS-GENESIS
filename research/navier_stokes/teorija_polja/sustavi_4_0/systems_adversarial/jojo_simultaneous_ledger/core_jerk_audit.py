"""Exact integer jets: independent direct coefficient vs compact 3D identities.
Algebraic jets, not PDE witness. No numerical tolerance."""
import random,json,numpy as np
rng=random.Random(20270101)
def m(x):return np.array(x,dtype=object)
def tr(x):return sum(x[i,i] for i in range(3))
def sym(x):return (x+x.T)//2
def curl(x):return m([x[2,1]-x[1,2],x[0,2]-x[2,0],x[1,0]-x[0,1]])
def rs(trace=0):
 a,b,c,d,e=[rng.randint(-5,5) for _ in range(5)]
 return m([[a,c,d],[c,b,e],[d,e,trace-a-b]])
def ra():
 s=rs();x,y,z=[rng.randint(-5,5) for _ in range(3)]
 return s+m([[0,-x,-y],[x,0,-z],[y,z,0]])
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def check():
 A=ra();S=sym(A);W=A-S;w=curl(A);nu=rng.randint(1,4);L=ra();L1=ra()
 H=rs(-tr(A@A));A1=-A@A-H+nu*L;H1=rs(-2*tr(A@A1));A2=-A1@A-A@A1-H1+nu*L1
 a=curl(A1);a2=curl(A2);C=sym(A1);C2=sym(A2);B=S@w;b=C@w+S@a
 dw=curl(L);dS=sym(L);dwd=curl(L1);dSd=sym(L1)
 p1=2*dot(a,B)+dot(w,C@w);p2=2*dot(a2,B)+2*dot(a,S@a)+4*dot(a,C@w)+dot(w,C2@w)
 b2=-H@w+nu*(dS@w+S@dw)
 p1c=dot(B,B)-dot(w,H@w)+nu*(2*dot(dw,B)+dot(w,dS@w))
 p2c=2*dot(B,b)-2*dot(a,H@w)-dot(w,H1@w)+nu*(2*dot(dwd,B)+2*dot(dw,b)+2*dot(a,dS@w)+dot(w,dSd@w))
 # q_D'=2S:C, q_R'=-ω·a; q_D/R double derivatives from jets.
 P=dot(w,B);qd1=2*tr(S@C);qr1=-dot(w,a)
 qd1c=-2*tr(S@S@S)-P//2-2*tr(S@H)+2*nu*tr(S@dS)
 # P always divisible by 2 here (ω even).
 qr1c=-P-nu*dot(w,dw)
 q2=2*tr(A1@A1)+2*tr(A@A2)
 q2c=-6*tr(A@A@A1)-2*tr(A1@H+A@H1)+2*nu*tr(A1@L+A@L1)
 assert all(b==b2) and p1==p1c and p2==p2c and qd1==qd1c and qr1==qr1c and q2==q2c
for _ in range(10000):check()
# Four-sign remote-Hessian adversary: new exact trace-free target and sign arithmetic.
S=m([[-1,0,0],[0,-2,0],[0,0,3]])
signs=[]
for sp in (-1,1):
 for sq in (-1,1):
  h3=-sp;h2=4*h3+sq;h1=-h2-h3;H=m([[h1,0,0],[0,h2,0],[0,0,h3]])
  assert tr(H)==0 and -2*tr(S@H)==2*sq
  signs.append(dict(sign_P=sp,sign_q=sq,h=[h1,h2,h3],P_coefficient=-28*h3,q_coefficient=-2*tr(S@H)))
print('PASS 10000 exact integer jets; four-sign targets',signs)
open('core_jerk_audit.json','w').write(json.dumps(dict(jets=10000,mismatch=0,signs=signs,scope='algebraic jets, not full PDE fields'),indent=2))
