"""Independent exact degree4 center P,D polynomials, all nonlinear modes with no clipping."""
from event_residual_pade import *
def main():
 u,_,_,_=shape((0,-1,1,-1),1);nu=F(1,46750);a,_,_=jets(u,nu,4);a=a[:5]
 ai=[to_int(v) for v in a]+[(1,{}) for i in range(4)]
 ns=[]
 for n in range(9):
  ns.append(nonlinear_int(ai,n));print('CENTER_N',n,len(ns[-1]),flush=True)
 P=[];D=[]
 for n in range(13):
  P.append(sum(sum(sum(t*t for t in k)*normdot(U,getv(ns[n-j],k)) for k,U in a[j].items()) for j in range(len(a)) if 0<=n-j<len(ns)))
  if n<9:D.append(nu*sum(sum(sum(t*t for t in k)**2*normdot(U,getv(a[n-j],k)) for k,U in a[j].items()) for j in range(5) if 0<=n-j<5))
 H=[v-(D[i] if i<len(D) else 0) for i,v in enumerate(P)]
 print('DEGREE4_CENTER',json.dumps(portable(dict(P=P,D=D,H=H,Pprime=derivative(P),Dprime=derivative(D),Hprime=derivative(H)))),flush=True)
 # Formal low-order matching from full NS Taylor up to fourth state order.
 assert H[:2]==[F(999,4000),F(8109040286227,1678512000000)]
if __name__=='__main__':main()
