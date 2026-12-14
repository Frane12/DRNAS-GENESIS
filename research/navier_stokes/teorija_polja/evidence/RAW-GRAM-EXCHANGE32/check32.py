"""Exact sharp-cut averaging on full retained periodic NS; R3 estimates separate."""
import sys,json
from pathlib import Path
from fractions import Fraction as F
from random import Random
import numpy as np
ROOT=Path(__file__).resolve().parent
# Local archive contains parent/; repository uses unchanged sibling evidence folders.
for path in [ROOT.parent/'RAW-MOMENT-GRAM31',ROOT.parent/'RAW-CURL-DEFECT30',ROOT.parent/'RAW-TERMINAL-FORCE27',ROOT/'parent']:
 sys.path.insert(0,str(path))
from parent27 import NS,NU,cross
from check31 import initial31,curl
T=.05
PANELS=[(1.,2.),(1.,3.),(1.25,3.)]
CASES=[(24,.005,'generic'),(32,.005,'generic'),(32,.0025,'generic'),(24,.005,'two_signed'),(32,.005,'two_signed'),(24,.005,'multiscale'),(32,.005,'multiscale'),(32,.0025,'multiscale')]
def ip(a,b):return float(np.sum((a.conj()*b).real))
def initial(m,kind):
 if kind!='multiscale':return initial31(m,kind)
 src=NS(16);rng=np.random.default_rng(41632);u=src.proj(src.fft(rng.normal(size=src.k.shape)))
 lo=u*(src.s==1);hi=u*((src.s>=5)&(src.s<=16));lo*=np.sqrt(.6/ip(lo,lo));hi*=np.sqrt(1.4/ip(hi,hi));p=lo+hi;v=np.zeros_like(m.k,dtype=complex)
 for i,j,k in np.argwhere((src.s>=1)&(src.s<=16)):
  kk=src.k[:,i,j,k].astype(int)%m.n;v[:,kk[0],kk[1],kk[2]]=p[:,i,j,k]
 return v

def rational_checks():
 rng=Random(41633)
 for _ in range(2000):
  M=F(rng.randint(1,20),rng.randint(1,5)); B=2*M+F(rng.randint(0,20),7);L=B+F(rng.randint(0,20),20)*B;x=M/L
  assert x<=F(1,2) and (2+x)**2*(1+x)/2<=F(75,16) and 5+x<=F(11,2)
  r=F(rng.randint(0,100),7)*M;a=max(B,r-M);b=min(2*B,r+M);val=(b*b-a*a)/(2*B) if b>a else F(0)
  assert val<=4*M
  if r<=B-M:assert val==0
  assert F(11,2)+F(75,4)==F(97,4)
 return dict(fixtures=2000)

class Audit:
 def __init__(self,m):
  self.m=m;self.r=m.r;self.s=m.s; self.cut_data=[];radii=np.unique(self.r[m.mask]);self.ret=m.mask
  for M,B in PANELS:
   ends=np.unique(np.r_[B,radii[(radii>B)&(radii<2*B)],2*B]);mids=(ends[:-1]+ends[1:])/2
   # Precompute retained-mode masks; the actual work is constant on each radial interval.
   r=self.r[self.ret];hs=np.array([r>L for L in mids]);smin=np.array([(r>L-M)&(r<=L) for L in mids]);splus=np.array([(r>L)&(r<=L+M) for L in mids]);self.cut_data.append((M,B,mids,np.diff(ends)/B,hs,smin,splus))
  self.err={k:0. for k in ['split','source','low_subtraction','G_rep','bulk_identity','leak_support','leak_independent','bulk_cap_ratio','leak_cap_ratio','point_cap_ratio','average_cap_ratio','Y_ledger','edge','div']};self.counts=dict(stages=0,averages=0,cut_samples=0,bulk_leak_checks=0);self.pos=0;self.neg=0
 def adv(self,a,b):
  m=self.m;ap=m.phys(a);return -m.proj(m.fft(sum(ap[j]*m.phys(1j*m.k[j]*b) for j in range(3))))
 def snap(self,u,N,independent=False):
  m=self.m;r=self.r;s=self.s;ret=self.ret;om=curl(m,u);efull=np.sum(abs(u)**2,axis=0);ee=efull[ret];rr=r[ret];ss=s[ret];Dt=float(np.dot(ss,ee));self.err['edge']=max(self.err['edge'],float(np.sum(efull*s*s*(np.max(abs(m.k),axis=0)>=int(m.n/3)-1))/max(np.sum(efull*s*s),1e-300)));self.err['div']=max(self.err['div'],float(np.max(abs(np.sum(m.k*u,axis=0)))))
  hden=np.sum((u.conj()*om).real,axis=0)[ret];N0=np.sum((u.conj()*N).real,axis=0)[ret];N1=np.sum((om.conj()*N).real,axis=0)[ret];details=[];cache={}
  for M,B,Ls,w,hs,smin,splus in self.cut_data:
   if M not in cache:
    l=u*(r<=M);oml=curl(m,l);Nlow=m.proj(m.fft(cross(m.phys(l),m.phys(om))+cross(m.phys(u-l),m.phys(oml))));diff=float(np.max(abs(Nlow-(N-m.N(u-l)))));self.err['low_subtraction']=max(self.err['low_subtraction'],diff);assert diff<2e-11;low0=np.sum((u.conj()*Nlow).real,axis=0)[ret];low1=np.sum((om.conj()*Nlow).real,axis=0)[ret];sel=rr<=M;A0=float(np.sum(np.sqrt(ee[sel])));A1=float(np.sum(rr[sel]*np.sqrt(ee[sel])));A2=float(np.sum(ss[sel]*np.sqrt(ee[sel])));cache[M]=(l,oml,Nlow,low0,low1,A0,A1,A2)
   l,oml,Nlow,low0,low1,A0,A1,A2=cache[M]
   mass=hs@ee;D=hs@(ss*ee);H=hs@hden;Y=mass*D-H*H
   def prod(a,b):return mass*(hs@(ss*a))+D*(hs@a)-2*H*(hs@b)
   low=prod(low0,low1);rem=prod(N0-low0,N1-low1);src=prod(N0,N1);visc=NU*prod(ss*ee,ss*hden);deriv=2*(src-visc)
   capbulk=(5*A1+A2/Ls)*mass*D;capleak=75/16*A0*Ls*D*((smin@ee)+(splus@ee));cap=capbulk+capleak
   tol=2e-10*max(1.,float(np.max(abs(src))),float(np.max(cap)))
   assert np.max(abs(src-low-rem))<tol and np.all(abs(low)<=cap+tol)
   self.err['source']=max(self.err['source'],float(np.max(abs(src-low-rem))));self.err['point_cap_ratio']=max(self.err['point_cap_ratio'],float(np.max(abs(low)/np.maximum(cap,1e-300))));self.counts['cut_samples']+=len(Ls)
   if independent:
    for i in sorted(set([0,len(Ls)//2,len(Ls)-1])):
     L=Ls[i];hi=r>L;ma=mass[i];d=D[i];h=H[i]
     if ma<=1e-25:continue
     v=u*hi;lam=h/ma;z=curl(m,v)-lam*v;Q=ip(z,z);G=ma*s*v-2*h*curl(m,v)+d*v;G2=ma*(curl(m,z)-lam*z)+Q*v;er=float(np.max(abs(G-G2)));self.err['G_rep']=max(self.err['G_rep'],er);assert er<2e-10
     Nh=m.N(v)*hi;Fh=(N-Nh)*hi;assert abs(src[i]-(ma*ip(s*v,Nh)+ip(G,Fh)))<tol
     bulk=(self.adv(l,v)+self.adv(v,l))*hi;w0=u*((r>L-M)&(r<=L));leak=(self.adv(l,w0)+self.adv(w0,l))*hi
     leak2=(m.N(l+w0)-m.N(l)-m.N(w0))*hi
     for key,val in [('split',Nlow*hi-bulk-leak),('leak_independent',leak-leak2),('leak_support',leak*(r>L+M))]:
      er=float(np.max(abs(val)));self.err[key]=max(self.err[key],er);assert er<2e-11
     vl,zp,ol=map(m.phys,[v,z,oml])
     def directional(ap,b):return sum(ap[j]*m.phys(1j*m.k[j]*b) for j in range(3))
     iq=float(np.mean(np.sum(zp*(directional(zp,l)+directional(ol,v)-directional(vl,oml)+2*lam*directional(vl,l)),axis=0)));i0=-float(np.mean(np.sum(vl*directional(vl,l),axis=0)));direct=ip(G,bulk);alt=ma*iq+Q*i0
     er=abs(direct-alt);self.err['bulk_identity']=max(self.err['bulk_identity'],er);assert er<tol;assert abs(direct)<=capbulk[i]+tol and abs(ip(G,leak))<=capleak[i]+tol
     self.err['bulk_cap_ratio']=max(self.err['bulk_cap_ratio'],abs(direct)/max(capbulk[i],1e-300));self.err['leak_cap_ratio']=max(self.err['leak_cap_ratio'],abs(ip(G,leak))/max(capleak[i],1e-300));self.counts['bulk_leak_checks']+=1
   avg=float(np.dot(w,abs(low)));mt=float(ee[rr>B-M].sum());avgcap=97/4*M*A0*Dt*mt;assert avg<=avgcap+2e-10*max(1.,avgcap);self.err['average_cap_ratio']=max(self.err['average_cap_ratio'],avg/max(avgcap,1e-300));self.counts['averages']+=1;self.pos+=int(np.sum(low>1e-12));self.neg+=int(np.sum(low< -1e-12))
   details.append(dict(M=M,B=B,L=Ls.tolist(),weights=w.tolist(),Y=Y.tolist(),source=src.tolist(),remainder=rem.tolist(),low=low.tolist(),viscous=visc.tolist(),Ydot=deriv.tolist(),cut_avg_abs_low=avg,cut_avg_cap=avgcap,tail_mass=mt))
  self.counts['stages']+=1;return details

def run(n,dt,kind):
 m=NS(n);u=initial(m,kind);a=Audit(m);steps=round(T/dt);dt=T/steps;rows=[]
 def stage(v,independent=False):
  N=m.N(v);d=a.snap(v,N,independent);return N-NU*m.s*v,d
 def rate(d):return [np.array([p['Ydot'],p['source'],p['remainder'],p['low'],np.abs(p['low']),p['viscous']]) for p in d]
 for j in range(steps+1):
  A,da=stage(u,j==0 or j==steps);ra=rate(da)
  if j==0:integrals=[np.zeros_like(x) for x in ra];initialY=[np.array(p['Y']) for p in da];avgint=np.zeros((len(PANELS),2))
  for p,y0,integ in zip(da,initialY,integrals):a.err['Y_ledger']=max(a.err['Y_ledger'],float(np.max(abs(np.array(p['Y'])-y0-integ[0]))))
  rows.append(dict(t=j*dt,panels=da))
  if j==steps:break
  B,db=stage(u+dt*A/2);C,dc=stage(u+dt*B/2);D,dd=stage(u+dt*C);rb,rc,rd=map(rate,[db,dc,dd])
  for k in range(len(PANELS)):
   integrals[k]+=dt*(ra[k]+2*rb[k]+2*rc[k]+rd[k])/6
   vals=np.array([[p[k]['cut_avg_abs_low'],p[k]['cut_avg_cap']] for p in [da,db,dc,dd]]);avgint[k]+=dt*np.sum(vals*np.array([1,2,2,1])[:,None],axis=0)/6
  u=m.proj(u+dt*(A+2*B+2*C+D)/6)
 summaries=[]
 for k,(p,integ) in enumerate(zip(da,integrals)):
  w=np.array(p['weights']);assert abs(np.dot(w,integ[4])-avgint[k,0])<1e-12;assert avgint[k,0]<=avgint[k,1]+1e-10;cut=int(np.argmin(integ[4]));summaries.append(dict(M=p['M'],B=p['B'],intervals=len(w),avg_abs_low=float(avgint[k,0]),avg_bound=float(avgint[k,1]),best_L=p['L'][cut],best_abs_low=float(integ[4,cut]),avg_signed_low=float(np.dot(w,integ[3])),avg_signed_remaining=float(np.dot(w,integ[2])),avg_signed_source=float(np.dot(w,integ[1])),integrals=integ.tolist(),L=p['L'],weights=p['weights']))
 assert a.err['Y_ledger']<1e-6
 return dict(n=n,dt=dt,kind=kind,counts=a.counts,defects=a.err,low_positive=a.pos,low_negative=a.neg,panels=summaries,rows=rows)
if __name__=='__main__':
 print('rational',rational_checks(),flush=True)
 ids=range(len(CASES)) if len(sys.argv)==1 else map(int,sys.argv[1:])
 for i in ids:
  d=run(*CASES[i]);(ROOT/f'part{i}.json').write_text(json.dumps(d,indent=2));print({k:v for k,v in d.items() if k not in ('rows','panels')},flush=True)
