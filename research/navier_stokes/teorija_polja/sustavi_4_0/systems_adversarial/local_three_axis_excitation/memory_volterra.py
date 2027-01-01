import json,numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import solve_ivp
import argparse
p=argparse.ArgumentParser();p.add_argument('input');p.add_argument('output');a=p.parse_args();d=json.load(open(a.input));rows=d if isinstance(d,list) else d['rows'];
for r in rows:
 if 'H' not in r:
  Ji=np.linalg.inv(np.array(r['J']));r['H']=(-np.array(r['J_force_pressure'])@Ji).tolist();r['lapA']=(np.array(r['J_force_visc'])@Ji/.02).tolist();A=np.array(r['A']);r['S']=((A+A.transpose(0,2,1))/2).tolist()
t=np.array([r['t'] for r in rows]);nu=.02
# Only the sampled force-gradient and viscous neighbor history are used after initial time.
K=-np.array([r['H'] for r in rows])+nu*np.array([r['lapA'] for r in rows]);HS=-np.array([r['H'] for r in rows])+nu*(np.array([r['lapA'] for r in rows])+np.array([r['lapA'] for r in rows]).transpose(0,1,3,2))/2
wnu=np.array([r['w_visc'] for r in rows]);S=np.array([r['S'] for r in rows]);q=np.einsum('tpij,tpj->tpi',S,wnu);P=len(rows[0]['w']);x0=np.concatenate([np.array(rows[0]['J']).ravel(),np.array(rows[0]['A']).ravel(),np.array(rows[0]['w']).ravel(),np.array(rows[0]['F']).ravel()]);data={}
for stride in (1,2):
 ix=np.arange(0,len(t),stride);ts=t[ix];KI=CubicSpline(ts,K[ix]);HI=CubicSpline(ts,HS[ix]);NI=CubicSpline(ts,wnu[ix]);QI=CubicSpline(ts,q[ix]);
 def rhs(s,x):
  J=x[:9*P].reshape(P,3,3);V=x[9*P:18*P].reshape(P,3,3);w=x[18*P:21*P].reshape(P,3);F=x[21*P:].reshape(P,3)
  return np.concatenate([V.ravel(),(KI(s)@J).ravel(),(F+NI(s)).ravel(),(np.einsum('pij,pj->pi',HI(s),w)+QI(s)).ravel()])
 r=solve_ivp(rhs,[ts[0],ts[-1]],x0,t_eval=ts,rtol=1e-10,atol=1e-12);Y=r.y.T;J=Y[:,:9*P].reshape(-1,P,3,3);w=Y[:,18*P:21*P].reshape(-1,P,3);F=Y[:,21*P:].reshape(-1,P,3)
 observedJ=np.array([rows[i]['J'] for i in ix]);observedw=np.array([rows[i]['w'] for i in ix]);observedF=np.array([rows[i]['F'] for i in ix]);errs={'J':np.linalg.norm(J-observedJ,axis=(2,3)),'w':np.linalg.norm(w-observedw,axis=2),'F':np.linalg.norm(F-observedF,axis=2)};data[stride]=dict(sample_step=float(ts[1]-ts[0]),max_error={k:float(v.max()) for k,v in errs.items()},final_error={k:float(v[-1].max()) for k,v in errs.items()},J_recon_det_error=float(np.max(abs(np.linalg.det(J)-1))),center_final_J=J[-1,0].tolist(),center_final_w=w[-1,0].tolist(),center_final_F=F[-1,0].tolist());print(stride,data[stride]);
json.dump(data,open(a.output,'w'),indent=2)
