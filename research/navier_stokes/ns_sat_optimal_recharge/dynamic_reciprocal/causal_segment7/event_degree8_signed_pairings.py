"""Degree8 exact signed P,D center pairings. Restrict *only* output pairing support Au; full residual already archived."""
from event_residual_pade import *
def selected_N(ai,n,K):
 pairs=[(j,n-j) for j in range(len(ai)) if 0<=n-j<len(ai)]
 Ds=[ai[j][0]*ai[h][0] for j,h in pairs];den=math.lcm(*Ds);out={}
 for (j,h),d in zip(pairs,Ds):
  fac=den//d;U=ai[j][1];V=list(ai[h][1].items())
  for k,uk in U.items():
   x,y,z=k
   for l,v in V:
    m=(x+l[0],y+l[1],z+l[2])
    if m not in K:continue # exact zero contribution to every Au coefficient, NOT deletion from PDE residual
    dr=(l[0]*uk[0]+l[1]*uk[2]+l[2]*uk[4])*fac;di=(l[0]*uk[1]+l[1]*uk[3]+l[2]*uk[5])*fac
    if not dr and not di:continue
    a=out.get(m)
    if a is None:a=[0]*6;out[m]=a
    a[0]+=dr*v[1]+di*v[0];a[1]+=-dr*v[0]+di*v[1];a[2]+=dr*v[3]+di*v[2];a[3]+=-dr*v[2]+di*v[3];a[4]+=dr*v[5]+di*v[4];a[5]+=-dr*v[4]+di*v[5]
 return den,out
def pair(A,B,m):
 da,U=A;db,V=B;z=0
 for k,u in U.items():
  v=V.get(k)
  if v is not None:z+=sum(x*y for x,y in zip(u,v))*sum(t*t for t in k)**m
 return F(z,da*db)
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--lo',type=int,required=True);ap.add_argument('--hi',type=int,required=True);ap.add_argument('--out');x=ap.parse_args();d=8
 u,_,_,_=shape((0,-1,1,-1),1);nu=F(1,46750);a,_,Ns=jets(u,nu,d+1);c=a[:d+1];ai=[to_int(v) for v in c];K=set().union(*(set(v) for v in c));P=[F(0)]*(3*d+1)
 D=[nu*sum(pair(ai[j],ai[n-j],2) for j in range(d+1) if 0<=n-j<=d) for n in range(2*d+1)]
 for n in range(x.lo,x.hi+1):
  N=to_int(Ns[n]) if n<len(Ns) else selected_N(ai,n,K)
  p=[pair(ai[j],N,1) for j in range(d+1)]
  for j,v in enumerate(p):P[n+j]+=v
  print('PAIR_N',n,len(N[1]),flush=True)
 if x.lo==0:
  for n in range(min(x.hi,d)+1):assert P[n]-D[n]==F(n+1,2)*energy_coeff(a,n+1,1)
 out=dict(lo=x.lo,hi=x.hi,P_partial=P,D=D,scope='selected output only exact zero Au pairing outside support; full residual separately verified')
 print('DEGREE8_PAIRS',json.dumps(portable(out)),flush=True)
 if x.out:pathlib.Path(x.out).write_text(json.dumps(portable(out),indent=2))
if __name__=='__main__':main()
