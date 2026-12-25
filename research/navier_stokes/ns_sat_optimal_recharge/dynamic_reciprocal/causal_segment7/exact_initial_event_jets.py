"""Exact rational Fourier formal initial jets with all generated modes.
Not a continuum Taylor convergence or event certificate."""
from anisotropic_pressure_gradient_core import *
import math,time
def to_int(u):
 D=math.lcm(*(x.denominator for v in u.values() for z in v for x in z)) if u else 1
 return D,{k:tuple(int(x*D) for z in v for x in z) for k,v in u.items()}
def zero(k):return (Z,Z,Z)
def getv(u,k):return u.get(k,(Z,Z,Z))
def nonlinear_int(ai,n):
 # full sum -i (a_j(k) dot l) a_{n-j}(l), one denominator for each time coefficient
 Ds=[ai[j][0]*ai[n-j][0] for j in range(n+1)];d=math.lcm(*Ds);out={}
 for j in range(n+1):
  fac=d//Ds[j];U=ai[j][1];V=list(ai[n-j][1].items())
  for k,uk in U.items():
   for l,v in V:
    dr=(l[0]*uk[0]+l[1]*uk[2]+l[2]*uk[4])*fac;di=(l[0]*uk[1]+l[1]*uk[3]+l[2]*uk[5])*fac
    if not dr and not di:continue
    m=(k[0]+l[0],k[1]+l[1],k[2]+l[2]);z=out.get(m)
    if z is None:z=[0]*6;out[m]=z
    z[0]+=dr*v[1]+di*v[0];z[1]+=-dr*v[0]+di*v[1]
    z[2]+=dr*v[3]+di*v[2];z[3]+=-dr*v[2]+di*v[3]
    z[4]+=dr*v[5]+di*v[4];z[5]+=-dr*v[4]+di*v[5]
 return {k:tuple((F(z[2*i],d),F(z[2*i+1],d)) for i in range(3)) for k,z in out.items() if any(z)}
def jets(u,nu,N):
 a=[u];ai=[to_int(u)];ps=[];Ns=[]
 for n in range(N):
  tick=time.time();non=nonlinear_int(ai,n);assert getv(non,(0,0,0))==(Z,Z,Z)
  p={};nxt={}
  for k in set(non)|set(a[n]):
   kk=sum(t*t for t in k);U=getv(non,k);prev=getv(a[n],k)
   if not kk:
    v=tuple(scl(z,F(1,n+1)) for z in U)
   else:
    dot=dotk(k,U);P=mul((F(0),F(-1,kk)),dot)
    if P!=Z:p[k]=P
    v=tuple(scl(add(add(z,scl(dot,F(-k[i],kk))),scl(prev[i],-nu*kk)),F(1,n+1)) for i,z in enumerate(U))
   if any(z!=Z for z in v):nxt[k]=v
  assert all(dotk(k,v)==Z for k,v in nxt.items())
  if not n:
   exact=pressure(u);assert all(p.get(k,Z)==exact.get(k,Z) for k in set(p)|set(exact))
   NN=conv(u);assert all(getv(non,k)==getv(NN,k) for k in set(non)|set(NN))
  a.append(nxt);ai.append(to_int(nxt));ps.append(p);Ns.append(non)
  print('FOURIER_ORDER',n+1,'modes',len(nxt),'p_modes',len(p),'seconds',round(time.time()-tick,3),flush=True)
 return a,ps,Ns
def exp_table(k,path,N):
 q=[F(0)]+[sum(k[i]*path[j][i] for i in range(3)) if j<len(path) else F(0) for j in range(1,N+1)]
 e=[(F(1),F(0))]
 for m in range(1,N+1):
  e.append(scl(mul(I,sums(scl(e[m-j],j*q[j]) for j in range(1,m+1))),F(1,m)))
 return e
def eval_v_coeff(a,path,init,n,di=()):
 names=set(k for j in range(min(n+1,len(a))) for k in a[j]);E={k:exp_table(k,path,n) for k in names}
 vals=[]
 for i in range(3):
  z=sums(mul(mul(mul(v[i],genphase(k,init)),factor(k,di)),E[k][n-j]) for j in range(min(n+1,len(a))) for k,v in a[j].items())
  assert z[1]==0;vals.append(z[0])
 return tuple(vals)
def path_jet(a,init,N):
 path=[(F(0),)*3] # x(t)-x(0), initial phases specified by quarter-turn integer coordinates
 for n in range(N):path.append(tuple(v/F(n+1) for v in eval_v_coeff(a,path,init,n)))
 return path
def eval_matrix_series(a,ps,path,init,N):
 # build exponent table once for all fields and time orders
 modes=set(k for j in range(N+1) for k in a[j])|set(k for j in range(min(N+1,len(ps))) for k in ps[j])
 E={k:[mul(genphase(k,init),x) for x in exp_table(k,path,N)] for k in modes}
 gs=[];ks=[];ls=[]
 for n in range(N+1):
  G=[[Z]*3 for i in range(3)];L=[[Z]*3 for i in range(3)];K=[[Z]*3 for i in range(3)]
  for j in range(n+1):
   for k,v in a[j].items():
    fac=E[k][n-j];kk=sum(i*i for i in k)
    for i in range(3):
     z=mul(mul(v[i],fac),I)
     for l in range(3):
      val=scl(z,k[l]);G[i][l]=add(G[i][l],val);L[i][l]=add(L[i][l],scl(val,-kk))
   if j>=len(ps):continue
   for k,p in ps[j].items():
    z=mul(p,E[k][n-j])
    for i in range(3):
     for l in range(3):K[i][l]=add(K[i][l],scl(z,-k[i]*k[l]))
  assert all(z[1]==0 for M in (G,L,K) for row0 in M for z in row0)
  gs.append([[z[0] for z in row0] for row0 in G]);ks.append([[z[0] for z in row0] for row0 in K]);ls.append([[z[0] for z in row0] for row0 in L])
 return gs,ks,ls
def series_prod(A,B,n):return sum(frob(A[j],B[n-j]) for j in range(n+1))
def series_matprod(A,B,n):return sum_mat(matrixprod(A[j],B[n-j]) for j in range(n+1))
def derivative(a):return [(j+1)*v for j,v in enumerate(a[1:])]
def polyval(a,x):return sum(v*x**j for j,v in enumerate(a))
def trim(a):
 a=list(a)
 while len(a)>1 and a[-1]==0:a.pop()
 return a
def rem(a,b):
 a=trim(a);b=trim(b)
 while len(a)>=len(b) and any(a):
  d=len(a)-len(b);q=a[-1]/b[-1]
  for i,v in enumerate(b):a[d+i]-=q*v
  a=trim(a)
 return a
def sturm(a):
 a=trim(a)
 if len(a)<=1:return [a]
 seq=[a,trim(derivative(a))]
 while any(seq[-1]):
  z=[-v for v in rem(seq[-2],seq[-1])]
  if not any(z):break
  seq.append(z)
 return seq
def variation(seq,x):
 signs=[(v>0)-(v<0) for a in seq if (v:=polyval(a,x))!=0]
 return sum(a!=b for a,b in zip(signs,signs[1:]))
def first_positive_root(a,upper=F(1)):
 seq=sturm(a);lo=F(0);hi=upper
 count=variation(seq,lo)-variation(seq,hi)
 if count<1:return dict(count_0_1=count,bracket=None)
 for i in range(40):
  mid=(lo+hi)/2
  if variation(seq,lo)-variation(seq,mid)>0:hi=mid
  else:lo=mid
 return dict(count_0_1=count,bracket=(lo,hi),decimal=(float(lo),float(hi)))
def energy_coeff(a,n,power=0):
 return sum(sum(sum(k0*k0 for k0 in k)**power*normdot(v,getv(a[n-j],k)) for k,v in a[j].items()) for j in range(n+1))
def spectral_audit(a,ps,ns,nu):
 N=len(a)-1;E=[energy_coeff(a,n)/2 for n in range(N+1)];Zs=[energy_coeff(a,n,1) for n in range(N)];non=[]
 for n in range(N):
  nonlinear=sum(sum(normdot(v,getv(ns[n-j],k)) for k,v in a[j].items()) for j in range(n+1))
  assert nonlinear==0 and (n+1)*E[n+1]==-nu*Zs[n]
  non.append(nonlinear)
 # signed complex mode coefficients (exact), first actual arrival order, raw nonlinear/projection supports
 support=sorted(set(k for u0 in a for k in u0))
 return dict(E=E,Z=Zs,nonlinear_energy=non,first_mode_order=[(k,next(n for n,v in enumerate(a) if k in v)) for k in support],
             raw_nonlinear_counts=[len(v) for v in ns],generated_new_counts=[len(set(a[n+1])-set().union(*(set(v) for v in a[:n+1]))) for n in range(N)],
             modes=[[(k,v) for k,v in sorted(u0.items())] for u0 in a],
             nonlinear=[[(k,v) for k,v in sorted(u0.items())] for u0 in ns],
             pressure=[[(k,v) for k,v in sorted(u0.items())] for u0 in ps])
def analyze(abc,h,nu,x,y,N):
 u,N0,P,A2=shape(abc,h);a,ps,ns=jets(u,nu,N);audit=spectral_audit(a,ps,ns,nu)
 paths=[path_jet(a,init,N) for init in (x,y)]
 G0,K0,L0=eval_matrix_series(a,ps,paths[0],x,N);G1,K1,L1=eval_matrix_series(a,ps,paths[1],y,N)
 T=[ms(A,B) for A,B in zip(G0,G1)];K=[ms(A,B) for A,B in zip(K0,K1)];L=[ms(A,B) for A,B in zip(L0,L1)]
 Gamma=[series_prod(T,T,n)/2 for n in range(N+1)];gp=derivative(Gamma)
 DQ=[ms(series_matprod(G0,G0,n),series_matprod(G1,G1,n)) for n in range(N)]
 prod=[-series_prod(T,DQ,n) for n in range(N)];press=[-series_prod(T,K,n) for n in range(N)];visc=[nu*series_prod(T,L,n) for n in range(N)]
 assert all(gp[n]==prod[n]+press[n]+visc[n] for n in range(N))
 # independent material initial metrics (and second via prior full pressure tangent)
 CACHE.clear();p=pressure(u);r0=row(abc,h,P,A2,nu,x,y,material_endpoint(u,p,x,nu),material_endpoint(u,p,y,nu));r0=second(u,N0,p,nu,x,y,r0)
 assert Gamma[0]==r0['Gamma'] and gp[0]==r0['Gamma_prime'] and gp[1]==r0['Gamma_second'] and prod[0]==r0['self_prod'] and press[0]==r0['pressure'] and visc[0]==r0['visc_direct']
 assert prod[1]==r0['self_prime'] and press[1]==r0['pressure_prime'] and visc[1]==r0['visc_prime']
 roots=[first_positive_root(gp[:n+1]) for n in range(N)]
 return dict(spectral_audit=audit,abc=abc,h=h,nu=nu,x=x,y=y,N=N,mode_counts=[len(u0) for u0 in a],pressure_mode_counts=[len(p) for p in ps],trajectory_offsets=paths,Gamma=Gamma,Gamma_prime=gp,nonlinear=prod,pressure=press,viscosity=visc,polynomial_roots=roots,eval_0381=[polyval(gp[:n+1],F(381,1000)) for n in range(N)])
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--order',type=int,default=5);ap.add_argument('--old',action='store_true');ap.add_argument('--out');x=ap.parse_args()
 args=((0,-1,1,-1),1,F(1,46750),(1,0,1),(0,0,0)) if not x.old else ((-1,-1,0,-1),-1,F(1,1000),(1,0,0),(0,0,0))
 r=analyze(*args,x.order)
 print('JET_RESULT',json.dumps(portable({k:v for k,v in r.items() if k!='spectral_audit'})),flush=True)
 print('SPECTRAL_AUDIT',json.dumps(portable({k:v for k,v in r['spectral_audit'].items() if k not in ('modes','nonlinear','pressure','first_mode_order')})),flush=True)
 if x.out:
  path=pathlib.Path(x.out);path.mkdir(parents=True,exist_ok=True);(path/'exact_formal_jets.json').write_text(json.dumps(portable(r),indent=2))
if __name__=='__main__':main()
