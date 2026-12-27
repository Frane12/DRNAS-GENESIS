#!/usr/bin/env python3
"""Actual frozen low_U42 on one admitted rectangular mesh/2 shifts, direct nonFFT.
Separate IEEE interval arithmetic and exact analytic sufficient strip errors.
No test of nonzero viscosity or nonzero-viscosity leaves here."""
import argparse,json,math,hashlib,gc,time
from fractions import Fraction as Q
import numpy as np
from NEMESIS_nonfft_shifted_Euler_interval import I,dn,up,exact_setup,trig_table,ilog,isum,dot,sqnorm,ci
from NEMESIS_anisotropic_exact_strip_remaining255 import centered_polynomials,TOL,CAP,EPS,ZERO

DIMS=(254,340,168)
SHA='6b8669be6b5481c89fa8965387a5c92ea1faa5a0f99496167418817298ec39d3'
def pairwise(a):
 l=a.l.flatten();h=a.h.flatten()
 while len(l)>1:
  m=len(l)//2
  nl=dn(l[:2*m:2]+l[1:2*m:2]);nh=up(h[:2*m:2]+h[1:2*m:2])
  if len(l)%2:nl=np.concatenate((nl,l[-1:]));nh=np.concatenate((nh,h[-1:]))
  l,h=nl,nh
 return I(l[0],h[0])
def cprod(a,b):
 return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def lookup(tab,N,k,shift,start,stop):
 j=(k*(2*np.arange(start,stop)+shift))%(2*N)
 return I(tab[0][j],tab[1][j]),I(tab[2][j],tab[3][j])
def reshape(c,shape):
 return tuple(I(a.l.reshape(shape),a.h.reshape(shape)) for a in c)
def phases(tabs,shift,keys):
 n,m,l=DIMS
 out={}
 for k in keys:
  if k<=tuple(-x for x in k):continue
  y=reshape(lookup(tabs[1],m,k[1],shift,0,m),(m,1))
  z=reshape(lookup(tabs[2],l,k[2],shift,0,l),(1,l))
  out[k]=cprod(y,z)
 return out
def evalmaps(tabs,shift,start,stop,yz,maps):
 n,m,l=DIMS;shape=(stop-start,m,l)
 values={name:[I(np.zeros(shape)) for _ in range(dim)] for name,(mp,dim) in maps.items()}
 for k in yz:
  x=reshape(lookup(tabs[0],n,k[0],shift,start,stop),(stop-start,1,1))
  y=reshape(yz[k],(1,m,l))
  co,si=cprod(x,y)
  for name,(mp,dim) in maps.items():
   if k not in mp:continue
   for i,(re,im) in enumerate(mp[k]):
    if re:values[name][i]=values[name][i]+2*I.rat(re)*co
    if im:values[name][i]=values[name][i]-2*I.rat(im)*si
 for name,(mp,dim) in maps.items():
  if (0,0,0) in mp:
   for i,(re,im) in enumerate(mp[(0,0,0)]):
    assert im==0
    values[name][i]=values[name][i]+I.rat(re)
 return values
def primitive(val,Z,P,V0):
 om=val['w'];vs=val['vs'];G=val['G'];dj=val['dj'][0]
 rho=sqnorm(om)/Z;r=rho+EPS;b=ilog(r/EPS)
 # Independent alternative via physical velocity-gradient contraction and centered q.
 q=[isum(G[3*i+j]*om[j] for j in range(3)) for i in range(3)]
 v=[q[i]-I.rat(P/Z)*om[i] for i in range(3)]
 dj_alt=dot(om,q)/Z-I.rat(P/Z)*rho
 von=sqnorm(vs)/Z;von_alt=sqnorm(v)/Z
 # Algebraic source and physical alternative separately integrated. Exact V0 and mean rho=1.
 vals={'B':rho*b,'C0':rho-EPS*b,'b':b,'Vb':b*von,'Vb_alt':b*von_alt,'V0':von,'V0_alt':von_alt,'directional':2*dj.sq()/r,'directional_alt':2*dj_alt.sq()/r}
 return {k:pairwise(a) for k,a in vals.items()}
def combine(a,V0,errors):
 # Three nonzero Euler leaves: Qsp centered, QKsp centered, common directional.
 C0=1-EPS*a['b'];B=a['B'];z=a['Vb'];zalt=a['Vb_alt']
 main=[z-C0*V0,z-B*V0,a['directional']]
 # Same quadrature physical alternative; V0_alt quadrature exact polynomial but interval arithmetic.
 alt=[zalt-a['C0']*a['V0_alt'],zalt-B*a['V0_alt'],a['directional_alt']]
 # Actual separate intervals and proven analytic tails; alt has same exact underlying functions.
 # No force-zero. Direct and alternative each independently widened by its leaf error.
 intervals=[]
 for v,w,e in zip(main,alt,errors):
  assert v.l<=v.h and w.l<=w.h
  actual=v-w;physical=v.widen(e);physical_alt=w.widen(e);delta=physical-physical_alt
  # Conservative stricter absolute gate, not claiming equality from overlapping intervals.
  tol=Q(1,10**10)
  ok=max(abs(Q.from_float(float(delta.l))),abs(Q.from_float(float(delta.h))))<=tol
  intervals.append(dict(actual_main=v.scalar(),actual_alt=w.scalar(),arithmetic_difference=actual.scalar(),analytic_error_exact=str(e),continuum_main=physical.scalar(),continuum_alt=physical_alt.scalar(),continuum_difference=delta.scalar(),strict_absolute_1e10_pass=bool(ok)))
 return dict(leaves=intervals,Qsp_arithmetic=(main[0]+main[2]).scalar(),QKsp_arithmetic=(main[1]+main[2]).scalar(),Qsp_continuum=(main[0]+main[2]).widen(errors[0]+errors[2]).scalar(),QKsp_continuum=(main[1]+main[2]).widen(errors[1]+errors[2]).scalar())
def main():
 ap=argparse.ArgumentParser();ap.add_argument('fixture');ap.add_argument('join');ap.add_argument('proof');ap.add_argument('out');a=ap.parse_args()
 f=next(x for x in json.load(open(a.fixture))['fields'] if x['id']=='low_U_42');j=next(x for x in json.load(open(a.join))['rows'] if x['id']=='low_U_42');proof=json.load(open(a.proof));p=proof['results']['joint']
 assert f['field_sha']==j['field_sha']==proof['field_sha']==SHA
 assert j['qsp_fail'] or j['qksp_fail'];assert max(j['Nq'],j['Nk'])>256
 print('LOW_U42_ORIGINAL_FROZEN_FAILURE',json.dumps(j),flush=True)
 assert p['dims']==list(DIMS) and p['product']==math.prod(DIMS)<=CAP and p['cap_feasible']
 errors=list(map(Q,p['leaf_error_exact']));assert max(errors)<=TOL
 u,w,U,Z,A,P=exact_setup(f);vs,dj,V0=centered_polynomials(u,w,Z,P);assert V0==Q(proof['V0'])
 G={k:[ci(v[i],k[l]) for i in range(3) for l in range(3)] for k,v in u.items()}
 maps={'w':(w,3),'vs':(vs,3),'G':(G,9),'dj':({k:[v] for k,v in dj.items()},1)}
 keys=set().union(*(mp.keys() for mp,d in maps.values()));tabs=[trig_table(n) for n in DIMS];rows=[]
 for shift in [0,1]:
  yz=phases(tabs,shift,keys);total={}
  for start in range(0,DIMS[0],4):
   vals=evalmaps(tabs,shift,start,min(start+4,DIMS[0]),yz,maps);s=primitive(vals,Z,P,V0)
   for k,v in s.items():total[k]=total.get(k,I(0.))+v
   del vals;gc.collect()
   if start%32==0:print('LOW_U42_PROGRESS',shift,start,flush=True)
  total={k:v/Q(math.prod(DIMS)) for k,v in total.items()}
  combo=combine(total,V0,errors);rows.append(dict(shift=shift,primitive_arithmetic={k:v.scalar() for k,v in total.items()},**combo))
  json.dump(dict(scope='Euler only, exact polynomial Fourier coefficients, interval trig and log, nonFFT two shifts, separate analytic strip error, no nonzero viscosity leaves.',field_sha=SHA,dims=DIMS,original_failure=j,rows=rows),open(a.out,'w'),sort_keys=True)
  print('LOW_U42_ACTUAL_RECTANGULAR_EULER',json.dumps(dict(shift=shift,**combo)),flush=True)
 # Shift comparison also separate; intervals common continuum but independent numerical arithmetic.
 print('LOW_U42_ACTUAL_EULER_FINISHED',json.dumps(dict(all_absolute_pass=all(l['strict_absolute_1e10_pass'] for r in rows for l in r['leaves']),dims=DIMS)),flush=True)
if __name__=='__main__':main()
