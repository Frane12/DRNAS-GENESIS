#!/usr/bin/env python3
"""From actual accepted native rows, alpha,K and joint sum/difference; no new steps."""
import numpy as np,json
from pathlib import Path
out=Path(__file__).parent
root=Path('physics_singular_stress/adversarial')
r={}
for n in ['n80half','n96','n112','n128']:
 d=np.genfromtxt(root/n/'history.csv',delimiter=',',names=True);t=d['t'];X=2*d['Z'];a=d['P']/X;k=d['D']/(.01*X);b=(d['P']-d['D'])/X;H=a+.01*k
 Hp=(d['Pdot']+d['Ddot'])/X-2*b*H
 Bp=(d['Pdot']-d['Ddot'])/X-2*b*b
 ap=d['Pdot']/X-2*b*a;kp=d['Ddot']/(.01*X)-2*b*k
 j=int(np.argmax(H));m=int(np.argmax(b));h=np.flatnonzero(d['Z']>=2000)
 states={}
 for loc,i in [('initial',0),('H_crest',j),('b_crest',m),('first_record',int(h[0]) if len(h) else len(t)-1),('end',len(t)-1)]:
  states[loc]={k:float(v[i]) for k,v in dict(t=t,Z=d['Z'],alpha=a,K=k,nuK=.01*k,b=b,H=H,Hdot=Hp,bdot=Bp,adot=ap,Kdot=kp).items()}
 # weighted convolution exact trapezoidal numerical identity of double time integral 
 t0=t[0];tf=t[-1];logZ=float(np.log(d['Z'][-1]/d['Z'][0]))
 quad_b=float(2*np.trapezoid(b,t));quad_H=float(np.trapezoid(Hp,t));quad_double=float(2*(tf-t0)*H[0]+2*np.trapezoid((tf-t)*Hp,t)-4*np.trapezoid(.01*k,t))
 r[n]=dict(n=len(t),states=states,logZ=logZ,logZ_via_b_quad=quad_b,logZ_via_sum_double_quad=quad_double,
  H_endpoint_delta=float(H[-1]-H[0]),H_integrated_derivative=quad_H,initial_H_term=float(2*(tf-t0)*H[0]),double_Hdot_term=float(2*np.trapezoid((tf-t)*Hp,t)),negative_K_term=float(-4*np.trapezoid(.01*k,t)),logZ_double_err=quad_double-logZ,
  max_sum_identity=float(max(abs(Hp-ap-.01*kp))),min_H=float(H.min()),max_H=float(H.max()),min_Hdot=float(Hp.min()),max_Hdot=float(Hp.max()))
 print(n,states['initial'],states['H_crest'],states['first_record'],states['end'],'logZ',logZ,'H err',quad_H-(H[-1]-H[0]),'double err',quad_double-logZ,flush=True)
(out/'history.json').write_text(json.dumps(r,indent=2)+'\n')
