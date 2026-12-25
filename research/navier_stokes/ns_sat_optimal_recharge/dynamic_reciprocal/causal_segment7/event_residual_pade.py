"""Exact residual coefficient ℓ1/H³ norms and Padé/Sturm replay from verified order5 jets."""
from exact_initial_event_jets import *
def pade(f,L,M):
 A=[[f[k-j] if k>=j else F(0) for j in range(1,M+1)]+[-f[k]] for k in range(L+1,L+M+1)]
 for i in range(M):
  p=next(j for j in range(i,M) if A[j][i]);A[i],A[p]=A[p],A[i];v=A[i][i];A[i]=[x/v for x in A[i]]
  for j in range(M):
   if j!=i:
    a=A[j][i];A[j]=[x-a*y for x,y in zip(A[j],A[i])]
 q=[F(1)]+[a[-1] for a in A];p=[sum(q[j]*f[k-j] for j in range(min(M,k)+1)) for k in range(L+1)]
 assert all(sum(q[j]*f[k-j] for j in range(min(M,k)+1))==0 for k in range(L+1,L+M+1))
 return p,q
def residual(a,nu,order,n):
 ai=[to_int(v) for v in a[:order+1]]+[(1,{}) for i in range(order)]
 N=nonlinear_int(ai,n);R={}
 for k in set(N)|(set(a[order]) if n==order else set()):
  kk=sum(j*j for j in k);d=dotk(k,getv(N,k));NV=getv(N,k);U=getv(a[order],k) if n==order else (Z,Z,Z)
  z=tuple(add(add(scl(v,-1),scl(d,F(k[i],kk) if kk else 0)),scl(U[i],nu*kk)) for i,v in enumerate(NV))
  if any(x!=Z for x in z):R[k]=z
 if n==order and len(a)>order+1:
  assert all(getv(R,k)==tuple(scl(v,-(order+1)) for v in getv(a[order+1],k)) for k in set(R)|set(a[order+1]))
 l1=sum(abs(z) for v in R.values() for w in v for z in w)
 H3sq=sum((1+sum(j*j for j in k))**3*sum(z*z for w in v for z in w) for k,v in R.items())
 w=[sum((sum(abs(i) for i in k))**m*sum(abs(z) for w in v for z in w) for k,v in R.items()) for m in range(4)]
 w1=[sum((1+sum(abs(i) for i in k))**m*sum(abs(z) for w in v for z in w) for k,v in R.items()) for m in range(4)]
 ceil=lambda x:(x.numerator+x.denominator-1)//x.denominator
 H6sq=sum((1+sum(j*j for j in k))**6*sum(z*z for w in v for z in w) for k,v in R.items())
 return dict(order=order,n=n,modes=len(R),l1=l1,H3sq=H3sq,weighted_m=w,ceil_pure=[ceil(x) for x in w],weighted_1plus=w1,ceil_1plus=[ceil(x) for x in w1],H6sq=H6sq,H6ceil=math.isqrt(H6sq.numerator//H6sq.denominator)+1)
def main():
 u,N0,P,A2=shape((0,-1,1,-1),1);nu=F(1,46750)
 print('INITIAL',max(sum(j*j for j in k) for k in u),sum(abs(z) for v in u.values() for w in v for z in w))
 a,_,_=jets(u,nu,4)
 for order in (2,3):
  for n in range(order,2*order+1):print('RESIDUAL',json.dumps(portable(residual(a,nu,order,n))))
 f=list(map(F,json.loads(pathlib.Path(__file__).with_name('exact_initial_event_jets_verified.json').read_text())['jets']['Gamma_prime']))
 for L,M in [(1,1),(2,1),(1,2),(2,2),(3,1),(1,3)]:
  p,q=pade(f,L,M);print('PADE',json.dumps(portable(dict(L=L,M=M,p=p,q=q,root=first_positive_root(p),pole=first_positive_root(q),eval_0381=polyval(p,F(381,1000))/polyval(q,F(381,1000))))))
if __name__=='__main__':main()
