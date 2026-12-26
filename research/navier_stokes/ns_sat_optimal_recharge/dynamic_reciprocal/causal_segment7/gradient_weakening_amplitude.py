"""Independent exact common-gradient weakening witness and optional axial panel."""
from amplitude_compression_H_core import *
def grad_rates(r):
 U,V=r['U'],r['V'];R,S=r['r'],r['s'];dA=[[U['A'][i][j]-V['A'][i][j] for j in range(3)] for i in range(3)];dDA=[[U['DA'][i][j]-V['DA'][i][j] for j in range(3)] for i in range(3)]
 AA=matrixprod(U['A'],U['A']);BB=matrixprod(V['A'],V['A'])
 pn=2*sum(dA[i][j]*(-U['K'][i][j]+V['K'][i][j]) for i in range(3) for j in range(3))
 selfn=2*sum(dA[i][j]*(-AA[i][j]+BB[i][j]) for i in range(3) for j in range(3))
 zp=2*sum(dA[i][j]*dDA[i][j] for i in range(3) for j in range(3));vn=zp-pn-selfn
 z0=z1=F(0);a,b=U['a'],V['a']
 # canonical axial endpoints have diagonal velocity gradients by reflection: g=sqrt(2/3)|u|^.5 u.
 assert all(U['A'][i][j]==V['A'][i][j]==U['DA'][i][j]==V['DA'][i][j]==0 for i in range(3) for j in range(3) if i!=j)
 for i,c in enumerate([F(3,2),F(1),F(1)]):
  x,y=U['A'][i][i],V['A'][i][i];dx,dy=U['DA'][i][i],V['DA'][i][i]
  C=a*x*x+2*R*x*dx+b*y*y+2*S*y*dy;D=-2*(dx*y+x*dy);E=-(a*S+R*b)*x*y
  z0+=F(2,3)*c*c*C;z1+=F(2,3)*c*c*(D+E/(R*S))
 m=10**30;n=math.isqrt((R*S).numerator*m*m//(R*S).denominator);lo,hi=F(n,m),F(n+1,m)
 zglo=z0+min(z1*lo,z1*hi);zghi=z0+max(z1*lo,z1*hi)
 return dict(zeta=sum(dA[i][j]**2 for i in range(3) for j in range(3)),zeta_prime=zp,selfn=selfn,pressure=pn,viscosity=vn,zeta_g_prime_const=z0,zeta_g_prime_radical_coeff=z1,radical=R*S,zeta_g_lo=zglo,zeta_g_hi=zghi)
def main():
 a=argparse.ArgumentParser();a.add_argument('--panel',action='store_true');x=a.parse_args()
 abc=(1,-1,1,-1);h=1;nu=F(1,27375);r=metrics2(abc,h,nu);v=grad_rates(r)
 assert v['zeta']==F(3,2) and v['zeta_prime']==F(-688037,36500) and v['selfn']==F(9,2) and v['pressure']==F(-467,20) and v['viscosity']==F(-3,9125)
 assert v['zeta_g_prime_const']==F(1718332,16425) and v['zeta_g_prime_radical_coeff']==F(-333949,8760) and v['radical']==18 and v['zeta_g_hi']<0
 u,N,P,A2=shape(abc,h);w=row_for(abc,h,u,P,A2,nu,F(1),(1,0,0),(0,0,0));assert forceopp(w);print('WITNESS',json.dumps(portable(dict(field=r,gradient=v,amplitude=w))),flush=True)
 if not x.panel:return
 rows=[]
 for abc,h,nmax in choose_data():
  u,N,P,A2=shape(abc,h)
  for frac in [F(1,1000),F(1,100),F(1,10),F(1,2),F(9,10),F(99,100)]:
   nu=nmax*frac;r=metrics2(abc,h,nu);v=grad_rates(r)
   for W in map(F,(1,2,4,8)):
    w=row_for(abc,h,u,P,A2,nu,W,(1,0,0),(0,0,0))
    if grow(w):rows.append(dict(field=r,gradient=v,amplitude=w))
 for filt in [lambda r:True,lambda r:both(r['amplitude']),lambda r:forceopp(r['amplitude'])]:
  z=[r for r in rows if filt(r)]
  print('COUNT',len(z),sum(r['gradient']['zeta_prime']<0 for r in z),sum(r['gradient']['zeta_g_hi']<0 for r in z),sum(r['gradient']['zeta_prime']<0 and r['gradient']['zeta_g_hi']<0 for r in z))
if __name__=='__main__':main()
