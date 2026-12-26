"""Exact Qp=||trG²||₂² and 2/3 Qp pressure Hessian amplitude, from all-mode degree6 center."""
from event_residual_pade import *
def qfield(N):
 return {k:z for k,V in N.items() if (z:=mul((F(0),F(-1)),dotk(k,V)))!=Z}
def inn(a,b):return sum(x*b.get(k,Z)[0]+y*b.get(k,Z)[1] for k,(x,y) in a.items())
def addfield(A,B):
 return {k:z for k in set(A)|set(B) if (z:=add(A.get(k,Z),B.get(k,Z)))!=Z}
def crossq(a,b):return qfield(nonlinear_int([to_int(a),to_int(b)],1))
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--out');x=ap.parse_args();d=6;M=8
 u,_,_,_=shape((0,-1,1,-1),1);nu=F(1,46750);a,_,Ns=jets(u,nu,d);c=a[:d+1];ai=[to_int(v) for v in c]+[(1,{}) for i in range(d)]
 for n in range(d,M+1):Ns.append(nonlinear_int(ai,n))
 qs=[qfield(N) for N in Ns];Q=[sum(inn(qs[j],qs[n-j]) for j in range(n+1)) for n in range(M+1)]
 # pressure Hessian isometry exact every Fourier component K0 Frobenius squared=2/3 |q_k|².
 W=[F(2,3)*v for v in Q];Qd=derivative(Q);Wd=derivative(W)
 # actual vector-field derivative of Qp at center includes exact residual correction n≥6.
 rs=[]
 for n in [6,7]:
  N=Ns[n];V=c[n] if n<=d else {};R={}
  for k in set(N)|set(V):
   kk=sum(t*t for t in k);d0=dotk(k,getv(N,k))
   z=tuple(add(add(scl(v,-1),scl(d0,F(k[i],kk) if kk else 0)),scl(getv(V,k)[i],nu*kk)) for i,v in enumerate(getv(N,k)))
   if any(v!=Z for v in z):R[k]=z
  rs.append(R)
 dq6=crossq(c[0],rs[0]);dq7=addfield(crossq(c[0],rs[1]),crossq(c[1],rs[0]))
 correction=[F(0)]*6+[2*inn(qs[0],dq6),2*(inn(qs[0],dq7)+inn(qs[1],dq6))]
 Qstate=[v-r for v,r in zip(Qd,correction)]
 out=dict(degree=6,scope='low exact coefficients only, all spatial modes; center Q and dQ/dt not actual u, correction DQ(v)r exact through order7',qmode_counts=[len(q) for q in qs],Qp=Q,W=W,Qp_center_derivative=Qd,W_center_derivative=Wd,Qp_direction_residual_correction=correction,Qp_actual_NS_direction_at_center=Qstate,W_actual_NS_direction_at_center=[F(2,3)*v for v in Qstate])
 print('QP_COMPLETE',json.dumps(portable(out)),flush=True)
 if x.out:pathlib.Path(x.out).write_text(json.dumps(portable(out),indent=2))
if __name__=='__main__':main()
