import json,numpy as np,sys
def zone(path):
 r=json.load(open(path)); rows=r['rows']; t=np.array([v['t'] for v in rows]); B=np.array([v['B'] for v in rows])
 V=np.array([v['V'] for v in rows]); result=dict(N=r['N'],pad=r['pad'],centers0=r['centers0'],centers_end=rows[-1]['centers'],Z0=rows[0]['Z'],Zend=rows[-1]['Z'],Zreferr=max(abs(v['Z']-v['Zref'])/v['Zref'] for v in rows),a_mean_err=max(abs(v['a_mean']-v['mu']) for v in rows),reaction_physical_err=max(v['physical_res'] for v in rows),density_transport_err=max(v['transport_density_err'] for v in rows),all=[])
 for j in range(len(rows[0]['masks'])):
  ms=[v['masks'][j] for v in rows]; ag=[v['agg'] for v in ms]
  arrays={k:np.array([a[k] for a in ag]) for k in ['within','between','naive','from_flux','diff_fisher','diff_cap']}
  minmax=lambda a:[float(a.min()),float(a.max())]
  data=dict(mode=ms[0]['mode'],kappa=ms[0]['kappa'],between_range=minmax(arrays['between']),naive_range=minmax(arrays['naive']),min_between_idx=int(arrays['between'].argmin()),max_variance_res=max(abs(a['variance_res']) for a in ag),max_between_res=max(abs(a['between_res']) for a in ag),max_zonal_balance_res=max(abs(x['balance_res']) for m in ms for x in m['rows']),max_fluxsum=max(abs(a[k]) for a in ag for k in ['qprime','mask_motion','fluid_advection','diffusion','reaction']),max_diff_fisher_over_cap=max(a['diff_fisher']/a['diff_cap'] for a in ag),V_clock=float(np.trapezoid(V/B,t)),between_clock=float(np.trapezoid(arrays['between']/B,t)),naive_clock=float(np.trapezoid(arrays['naive']/B,t)),zones=[])
  for i in range(4):
   rr=[m['rows'][i] for m in ms]; vals={k:np.array([a[k] for a in rr]) for k in ['qprime','mask_motion','fluid_advection','diffusion','reaction']}
   qchange=rr[-1]['q']-rr[0]['q']; ints={k:float(np.trapezoid(v,t)) for k,v in vals.items()}
   data['zones'].append(dict(i=i,q0=rr[0]['q'],qend=rr[-1]['q'],qchange=qchange,integrals=ints,qprime_quaderr=qchange-ints['qprime']))
  result['all'].append(data)
 return result
def clock(path):
 rows=json.load(open(path))['rows']; q=1.6; out=[]
 for stride in [1,2,4,8,12]:
  rr=[x for i,x in enumerate(rows) if i%stride==0 or i==len(rows)-1]
  t=np.array([x['t'] for x in rr]); B=np.array([x['B'] for x in rr]); g=np.array([x['g'] for x in rr]); F=np.array([x['Fnorm'] for x in rr])
  S=np.r_[0,np.cumsum((B[1:]+B[:-1])*np.diff(t)/2)]
  E=float(np.trapezoid((1+S)*g*g,S)); A=float(np.trapezoid((1+S)*F,S)); Gquad=float(np.trapezoid(g,S)); Gexact=float(rr[-1]['lognorm']-rr[0]['lognorm']); G=np.array([x['lognorm']-rr[0]['lognorm'] for x in rr])
  tcheck=float(np.trapezoid(np.exp(-q*G),S)/B[0])
  threshold=float(np.log1p(S[-1])/q**2)
  out.append(dict(stride=stride,nodes=len(rr),S=float(S[-1]),E=E,threshold=threshold,excess=E-threshold,F_weighted=A,g0=float(g[0]),terminal=float((1+S[-1])*g[-1]),Gquad=Gquad,Gexact=Gexact,qE=q*E,balance_exactG_err=float(A-(1+S[-1])*g[-1]+g[0]+Gexact-q*E),balance_quadG_err=float(A-(1+S[-1])*g[-1]+g[0]+Gquad-q*E),time=tcheck,time_error=tcheck-t[-1]))
 return out
if __name__=='__main__':
 result={}
 for p in sys.argv[1:]:
  if 'zone' in p: result[p.split('/')[-1]]=zone(p)
  else: result[p.split('/')[-1]]=clock(p)
 print(json.dumps(result,indent=2))
