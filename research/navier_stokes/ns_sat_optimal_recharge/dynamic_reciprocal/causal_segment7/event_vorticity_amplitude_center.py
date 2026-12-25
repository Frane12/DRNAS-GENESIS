"""Exact concentration amplitude V=||(ω⊗ω)^0||²=2/3∫|ω|⁴, and true NS direction at degree6 center."""
from event_signed_Hprime_center import *
def trace_int(W):
 D,U=W;return D,{k:(v[0]+v[2]+v[4],v[1]+v[3]+v[5]) for k,v in U.items() if v[0]+v[2]+v[4] or v[1]+v[3]+v[5]}
def trace_add(A,B):
 da,UA=A;db,UB=B;d=math.lcm(da,db);return d,{k:tuple(x*(d//da)+y*(d//db) for x,y in zip(UA.get(k,(0,0)),UB.get(k,(0,0)))) for k in set(UA)|set(UB)}
def cross_trace(a,b):
 ai=[to_int(v) for v in (a,b)];oi=[(D,{k:om_int(v,k) for k,v in U.items()}) for D,U in ai];return trace_int(pair_products(ai,oi,1)[1])
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--out');x=ap.parse_args();d=6;M=8
 u,_,_,_=shape((0,-1,1,-1),1);nu=F(1,46750);a,_,Ns=jets(u,nu,d);c=a[:d+1];ai=[to_int(v) for v in c];oi=[(D,{k:om_int(v,k) for k,v in U.items()}) for D,U in ai]
 W=[];T=[]
 for n in range(M+1):
  _,ww=pair_products(ai,oi,n);W.append(ww);T.append(trace_int(ww));print('WW',n,len(ww[1]),len(T[-1][1]),flush=True)
 V=[F(2,3)*sum(dot_int(T[j],T[n-j]) for j in range(n+1)) for n in range(M+1)]
 # independent full Frobenius tensor norm identity: ||ω⊗ω||²=|ω|⁴ pointwise.
 for n in range(M+1):
  full=F(0)
  for j in range(n+1):
   da,U=W[j];db,VV=W[n-j];z=0
   for k,v in U.items():
    w=VV.get(k)
    if w is not None:z+=sum(v[i]*w[i]*(1 if i<6 else 2) for i in range(12))
   full+=F(z,da*db)
  assert F(2,3)*full==V[n],(n,full,V[n])
 # residual correction R6,R7 exact, then D(T)(v)r through degree7.
 pad=ai+[(1,{}) for i in range(d)];rs=[]
 for n in [6,7]:
  N=nonlinear_int(pad,n);U=c[n] if n<=d else {};R={}
  for k in set(N)|set(U):
   kk=sum(t*t for t in k);d0=dotk(k,getv(N,k))
   z=tuple(add(add(scl(v,-1),scl(d0,F(k[i],kk) if kk else 0)),scl(getv(U,k)[i],nu*kk)) for i,v in enumerate(getv(N,k)))
   if any(v!=Z for v in z):R[k]=z
  rs.append(R)
 dt6=cross_trace(c[0],rs[0]);dt7=trace_add(cross_trace(c[0],rs[1]),cross_trace(c[1],rs[0]));corr=[F(0)]*6+[F(4,3)*dot_int(T[0],dt6),F(4,3)*(dot_int(T[0],dt7)+dot_int(T[1],dt6))]
 vd=derivative(V);vs=[x-y for x,y in zip(vd,corr)]
 out=dict(degree=6,scope='Low exact coefficients and actual NS directional correction at center; true u requires error bounds',V=V,V_center_derivative=vd,V_direction_residual_correction=corr,V_actual_NS_direction_at_center=vs)
 print('VOMEGA_COMPLETE',json.dumps(portable(out)),flush=True)
 if x.out:pathlib.Path(x.out).write_text(json.dumps(portable(out),indent=2))
if __name__=='__main__':main()
