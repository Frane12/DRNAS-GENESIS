#!/usr/bin/env python3
"""Numerical spatial observable replay on exact original P4 first center.
No PDE evolution. Full degree4 original coefficient hashes. Actual full NS
tangent evaluated on center, not mistaken for original time derivative.
Fixed dyadic bands; all finite represented center/tangent pair terms signed.
"""
import argparse,json,math,hashlib,sys
from fractions import Fraction as F
import numpy as np
from scipy import fft
import original_axial_highorder_h1_exact as O
from original_axial_adaptive_h1_recenter import hash_map
NU=.001;ASTAR=137./256;EPS=1.
def digest(x):return hashlib.sha256(json.dumps(x,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def dec(x):
 if isinstance(x,dict):
  if set(x)=={'exact','preview'}:return F(x['exact'])
  return {k:dec(v) for k,v in x.items()}
 if isinstance(x,list):return [dec(v) for v in x]
 return x
def reconstruct(checkpoint):
 ck=json.load(open(checkpoint));p=ck.pop('payload_sha256');assert digest(ck)==p
 U=[O.initial()];O.verify(U[0]);cache={}
 def raw(i,j):
  if (i,j) not in cache:cache[i,j]=O.raw(U[i],U[j])
  return cache[i,j]
 for n in range(1,5):
  N=O.projection(O.coeffsum([(*raw(i,n-1-i),F(1)) for i in range(n)]))
  U.append(O.scale(O.coeffsum([(*N,F(1)),(*O.diffusion(U[n-1]),F(1))]),F(1,n)));O.verify(U[-1])
 seg=dec(ck['accepted_state'])['segments'][0];d=seg['data']
 assert seg['start']==0 and seg['end']>=F(1,100) and d['degree']==4 and d['mode']=='full_no_spatial_truncation'
 assert ck['initial_hash']==hash_map(U[0]) and d['coeff_hashes']==[hash_map(x) for x in U]
 return U,p,d['coeff_hashes']
def setup(U,N):
 K=max(abs(x) for d,m in U for k in m for x in k);assert N>4*K
 qmax=max(sum(x*x for x in k) for d,m in U for k in m)
 a=np.zeros((5,3,N,N,N),complex)
 for n,(d,m) in enumerate(U):
  for k,v in m.items():
   a[n,:,k[0]%N,k[1]%N,k[2]%N]=[complex(float(F(v[2*i],d)),float(F(v[2*i+1],d))) for i in range(3)]
 k=fft.fftfreq(N,1/N);ks=np.meshgrid(k,k,k,indexing='ij',sparse=True)
 q=sum(x*x for x in ks);allk=np.broadcast_arrays(*ks);fullk=np.stack(allk)
 # dyadic partition finite support of full center and its nonlinear tangent.
 edges=[1]
 while edges[-1]**2<4*qmax:edges.append(2*edges[-1])
 masks=[];prev=-1
 for b in edges:masks.append((q>prev)&(q<=b*b));prev=b*b
 assert np.max(np.sum(np.asarray(masks),axis=0))==1
 return a,ks,q,fullk,masks,edges,K,qmax
def real(z):
 a=fft.ifftn(z,axes=(-3,-2,-1),norm='forward',workers=1)
 err=np.max(abs(a.imag))
 assert err<1e-8*max(1.,np.max(abs(a.real)))
 return a.real
def curl(z,ks):
 return 1j*np.stack([ks[1]*z[2]-ks[2]*z[1],ks[2]*z[0]-ks[0]*z[2],ks[0]*z[1]-ks[1]*z[0]])
def cross(a,b):return np.stack([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
def dfields(w,ds,mask,ks):
 z=w*mask
 if not np.any(z):return np.zeros(z.shape,float)
 for d in ds:z=z*(1j*ks[d])
 return real(z)
def mean(a):return float(np.mean(a))
def sample(setup,N,t):
 coeff,ks,q,fullk,masks,edges,K,qmax=setup;Bdim=len(edges);V=N**3
 uh=sum(coeff[i]*t**i for i in range(5));upoly=sum(i*coeff[i]*t**(i-1) for i in range(1,5))
 wh=curl(uh,ks);u=real(uh);w=real(wh)
 raw=fft.fftn(cross(u,w),axes=(-3,-2,-1),norm='forward',workers=1)
 bad=(q>4*qmax+1e-9);tail=float(np.sum(abs(raw[:,bad])**2));norm=float(np.sum(abs(raw)**2))
 assert math.sqrt(tail/max(norm,1e-300))<1e-9
 raw[:,bad]=0.
 dot=sum(ks[i]*raw[i] for i in range(3));dot=np.divide(dot,q,out=np.zeros_like(dot),where=q>0)
 Nh=np.stack([raw[i]-ks[i]*dot for i in range(3)]);Nh[:,0,0,0]=0
 Vh=-NU*q*uh;ut=Nh+Vh
 res=math.sqrt(float(np.sum(abs(upoly-ut)**2)))
 TN=curl(Nh,ks);TV=curl(Vh,ks);wtN=real(TN);wtV=real(TV);wt=wtN+wtV
 Z=mean(sum(x*x for x in w));ZpN=2*mean(sum(w[i]*wtN[i] for i in range(3)));ZpV=2*mean(sum(w[i]*wtV[i] for i in range(3)));Zp=ZpN+ZpV
 energyN=mean(sum(u[i]*real(Nh)[i] for i in range(3)));assert abs(energyN)<1e-8
 a=sum(x*x for x in w)+ASTAR;rho=(a-ASTAR)/Z;b=np.log1p(rho/EPS);B=mean(rho*b);W=b-B
 rhot_phys=2*sum(w[i]*wt[i] for i in range(3))/Z;rhot_den=-Zp/Z*rho;rhot=rhot_phys+rhot_den
 assert abs(mean(rhot))<1e-8*max(1.,abs(Zp/Z));assert abs(mean(rho*W))<1e-10
 Wdir=rhot_phys/(EPS+rho);Wnorm=rhot_den/(EPS+rho);Bp=mean((b+rho/(EPS+rho))*rhot)
 Wt=Wdir+Wnorm-Bp
 # Actual full material weight migration as a separate observable, not added
 # to Eulerian pair-derivative decomposition (would count transport twice).
 G=[[real(1j*ks[j]*uh[i]) for j in range(3)] for i in range(3)]
 Sd=[[.5*(G[i][j]+G[j][i]) for j in range(3)] for i in range(3)]
 dw=[[real(1j*ks[j]*wh[i]) for i in range(3)] for j in range(3)]
 dw2=sum(x*x for v in dw for x in v);p=sum(w[i]*Sd[i][j]*w[j] for i in range(3) for j in range(3))
 lapw=real(-q*wh);gr=[2*sum(w[i]*dw[j][i] for i in range(3))/Z for j in range(3)];gr2=sum(x*x for x in gr)
 laprho=2*(dw2+sum(w[i]*lapw[i] for i in range(3)))/Z
 Y=mean(p-NU*dw2);assert abs(2*Y-Zp)<1e-7*max(1.,abs(Zp))
 g=(p-NU*dw2)/Z-(Y/Z)*rho
 Wflow=2*NU*(laprho/(EPS+rho)-gr2/(EPS+rho)**2)+NU*gr2/(EPS+rho)**2+2*g/(EPS+rho)-Bp
 Bp_material=mean(2*(b+rho/(EPS+rho))*g-NU*(2/(EPS+rho)-rho/(EPS+rho)**2)*gr2)
 assert abs(Bp-Bp_material)<1e-7*max(1.,abs(Bp))
 ah=a.reshape(V);Wf=W.reshape(V);wflat=w.reshape(3,V);one=np.ones(V)
 def bil(X,Y,weight):
  x=np.einsum('icv,cv->iv',X,wflat);y=np.einsum('icv,cv->iv',Y,wflat)
  return ((X*weight).reshape(Bdim,3*V)@Y.reshape(Bdim,3*V).T-(x*(weight/ah))@y.T)/V
 def ori(X,wt,weight):
  qf=wt.reshape(3,V);x=np.einsum('icv,cv->iv',X,wflat);y=np.einsum('icv,cv->iv',X,qf)
  c=2*np.sum(wflat*qf,axis=0)
  return (-(y*(weight/ah))@x.T-(x*(weight/ah))@y.T+(x*(weight*c/ah**2))@x.T)/V
 keys=("A_stock","WA_stock","A_N","A_V","A_orient_N","A_orient_V","WA_N","WA_V","WA_orient_N","WA_orient_V","WA_local_amplitude","WA_local_Z","WA_center_B","Wflow_separate")
 out={}
 for order,ders in [(1,[(i,) for i in range(3)]),(2,[(i,j) for i in range(3) for j in range(i,3)])]:
  r={key:np.zeros((Bdim,Bdim)) for key in keys}
  for ds in ders:
   count=2 if order==2 and ds[0]!=ds[1] else 1
   X=np.stack([dfields(wh,ds,m,ks).reshape(3,V) for m in masks]);XN=np.stack([dfields(TN,ds,m,ks).reshape(3,V) for m in masks]);XV=np.stack([dfields(TV,ds,m,ks).reshape(3,V) for m in masks])
   A=bil(X,X,one);WA=bil(X,X,Wf);r["A_stock"]+=count*A;r["WA_stock"]+=count*WA
   for prefix,weight in [('A',one),('WA',Wf)]:
    for key,XX in [('N',XN),('V',XV)]:
     a1=bil(XX,X,weight);r[prefix+'_'+key]+=count*(a1+a1.T)
    for key,tw in [('N',wtN),('V',wtV)]:r[prefix+'_orient_'+key]+=count*ori(X,tw,weight)
   r["WA_local_amplitude"]+=count*bil(X,X,Wdir.reshape(V));r["WA_local_Z"]+=count*bil(X,X,Wnorm.reshape(V));r["WA_center_B"]-=count*Bp*A
   r["Wflow_separate"]+=count*bil(X,X,Wflow.reshape(V))
  Aterms=("A_N","A_V","A_orient_N","A_orient_V")
  WAterms=("WA_N","WA_V","WA_orient_N","WA_orient_V","WA_local_amplitude","WA_local_Z","WA_center_B")
  r["A_prime"]=sum(r[k] for k in Aterms);r["WA_prime"]=sum(r[k] for k in WAterms)
  r["WA_over_Z_stock"]=r["WA_stock"]/Z
  for key in WAterms:r[key+"_over_Z"]=r[key]/Z
  r["WA_over_Z_external_denominator"]=-Zp/Z**2*r["WA_stock"]
  r["WA_over_Z_prime"]=r["WA_prime"]/Z+r["WA_over_Z_external_denominator"]
  r["Wflow_separate_over_Z"]=r["Wflow_separate"]/Z
  # all ordered matrix entries, no offdiag double-use.
  out[str(order)]={k:v.tolist() for k,v in r.items()}
 return dict(t=t,Z=Z,Zprime=Zp,energy_N=energyN,polynomial_residual_L2=res,B=B,Bprime=Bp,Bprime_from_material=Bp_material,
             nonlinear_forbidden_relative=math.sqrt(tail/max(norm,1e-300)),edges=edges,orders=out,
             orientation_coefficient_Hessian_scope="not evaluated here; actual A_t coefficient and centering split, not CORE norm bound",
             Wflow_scope="material coefficient migration separate, not added to Eulerian Cprime")
def integrate(rows):
 out={}
 for j in ('1','2'):
  out[j]={}
  for key in rows[0]['orders'][j]:
   vals=np.array([r['orders'][j][key] for r in rows]);tt=np.array([r['t'] for r in rows]);dt=np.diff(tt)
   tr=lambda x:np.sum(dt[:,None,None]*(x[:-1]+x[1:])/2,axis=0)
   v=tr(vals);positive=tr(np.maximum(vals,0.));negative=tr(np.minimum(vals,0.))
   d=dict(signed_matrix=v.tolist(),positive_matrix=positive.tolist(),negative_matrix=negative.tolist(),coarse_vs_fine_signed_max=None)
   if len(rows)%2==1:
    z=vals[::2];d["coarse_vs_fine_signed_max"]=float(np.max(abs(v-np.sum((tt[2::2]-tt[:-2:2])[:,None,None]*(z[:-1]+z[1:])/2,axis=0))))
   if key.endswith("_prime"):d["sampled_ordered_aggregate_derivative_abs_integral"]=float(np.sum(positive-negative))
   if key.endswith("_stock"):d["sampled_ordered_endpoint_total_variation"]=float(np.sum(abs(np.diff(vals,axis=0))));d["endpoint_change_matrix"]=(vals[-1]-vals[0]).tolist()
   d["signed_sum"]=float(v.sum());out[j][key]=d
 return out
def main():
 p=argparse.ArgumentParser();p.add_argument("--checkpoint",required=True);p.add_argument("--out",required=True);p.add_argument("--grids",type=int,nargs="+",default=[32,48]);p.add_argument("--stride",type=int,default=5);a=p.parse_args()
 U,payload,hashes=reconstruct(a.checkpoint);assert 100%a.stride==0
 grids={}
 for N in a.grids:
  setup_data=setup(U,N);rs=[]
  for i in range(0,101,a.stride):
   r=sample(setup_data,N,i/10000.);rs.append(r)
   print("P4_PAIR_SAMPLE",N,i,r["Z"],r["Bprime"],r["orders"]["2"]["WA_over_Z_prime"][0][0],flush=True)
  grids[str(N)]=dict(rows=rs,integrals=integrate(rs))
 report=dict(scope="Exact original degree4 polynomial CENTER only, no PDE replay. Numerical full NS tangent on center; actual continuum differs by anchored error, not applied as interval to these nonlinear pair observables. Dyadic finite represented bands including tangent support, not all infinite actual pairs. Two physical grids and sampled time quadrature/endpoint variation; no continuous TV claim. Eulerian signed nonlinear/viscous/true orientation/centering/normalization separated, Wflow material alternative not additive. Same P4 first100 history (nu=.001, fixed a*=137/256, epsilon=1) and not extreme ν=1e−8.",checkpoint_payload=payload,coeff_hashes=hashes,grids=grids)
 json.dump(report,open(a.out,'w'),sort_keys=True)
 for N,v in grids.items():
  print("P4_PAIR_VARIATION_CENTER_NUMERIC",N,json.dumps({j:{k:{z:x[z] for z in ("signed_sum","sampled_ordered_aggregate_derivative_abs_integral","sampled_ordered_endpoint_total_variation") if z in x} for k,x in d.items()} for j,d in v["integrals"].items()}),flush=True)
if __name__=="__main__":main()
