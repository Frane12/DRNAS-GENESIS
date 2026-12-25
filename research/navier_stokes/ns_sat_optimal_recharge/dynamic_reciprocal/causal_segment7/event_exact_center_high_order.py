"""Exact all-mode quintic center and residual. No Taylor-convergence assertion."""
from event_residual_pade import *
def norms(U,order):
 ceil=lambda x:(x.numerator+x.denominator-1)//x.denominator
 w=[sum(sum(abs(i) for i in k)**m*sum(abs(z) for w in v for z in w) for k,v in U.items()) for m in range(order+1)]
 return dict(modes=len(U),radius=max((sum(abs(i) for i in k) for k in U),default=0),weighted=w,ceil=[ceil(x) for x in w])
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--order',type=int,default=5);ap.add_argument('--out');x=ap.parse_args();d=x.order
 u,_,_,_=shape((0,-1,1,-1),1);nu=F(1,46750)
 a,_,ns=jets(u,nu,d+1)
 # exact finite Taylor coefficients a_j, all generated frequencies
 c=a[:d+1];ai=[to_int(v) for v in c]+[(1,{}) for i in range(d)]
 for n in range(d+1,2*d+1):
  ns.append(nonlinear_int(ai,n));print('CENTER_N',n,len(ns[n]),flush=True)
 arows=[dict(j=j,**norms(U,4)) for j,U in enumerate(c)]
 for r in arows:print('A_NORMS',json.dumps(portable(r)),flush=True)
 rrows=[]
 for n in range(2*d+1):
  U0=c[n] if n<=d else {}; U1=c[n+1] if n<d else {}
  N=ns[n];R={}
  for k in set(N)|set(U0)|set(U1):
   kk=sum(t*t for t in k);d0=dotk(k,getv(N,k));NV=getv(N,k);V0=getv(U0,k);V1=getv(U1,k)
   z=tuple(add(add(add(scl(v,-1),scl(d0,F(k[i],kk) if kk else 0)),scl(V0[i],nu*kk)),scl(V1[i],n+1)) for i,v in enumerate(NV))
   if any(v!=Z for v in z):R[k]=z
  if n<d:assert not R
  if n==d:assert all(getv(R,k)==tuple(scl(v,-(d+1)) for v in getv(a[d+1],k)) for k in set(R)|set(a[d+1]))
  if n>=d:
   row=dict(n=n,**norms(R,3));rrows.append(row);print('R_NORMS',json.dumps(portable(row)),flush=True)
 P=[];D=[]
 for n in range(3*d+1):
  P.append(sum(sum(sum(t*t for t in k)*normdot(U,getv(ns[n-j],k)) for k,U in c[j].items()) for j in range(len(c)) if 0<=n-j<len(ns)))
  if n<=2*d:D.append(nu*sum(sum(sum(t*t for t in k)**2*normdot(U,getv(c[n-j],k)) for k,U in c[j].items()) for j in range(d+1) if 0<=n-j<d+1))
 H=[v-(D[i] if i<len(D) else 0) for i,v in enumerate(P)]
 assert H[:2]==[F(999,4000),F(8109040286227,1678512000000)]
 # Verify exact signed coefficients at all initially matched orders via Taylor enstrophy.
 for n in range(d):
  assert H[n]==F(n+1,2)*energy_coeff(a,n+1,1)
 out=dict(order=d,nu=nu,a=arows,r=rrows,P=P,D=D,H=H,Pprime=derivative(P),Dprime=derivative(D),Hprime=derivative(H))
 print('EXACT_SIGNED_CENTER',json.dumps(portable({k:v for k,v in out.items() if k not in ('a','r')})),flush=True)
 if x.out:pathlib.Path(x.out).write_text(json.dumps(portable(out),indent=2))
if __name__=='__main__':main()
