import os,sys,json,gzip,numpy as np
from scipy.integrate import simpson
from scipy.interpolate import CubicSpline,CubicHermiteSpline
from scipy.optimize import brentq
def load(path):
 return json.load(gzip.open(path,'rt') if path.endswith('.gz') else open(path))
def summarize(prior,paths):
 old=load(prior)['rows']; t=np.array([a['t'] for a in old]); d=np.array([np.log(a['peaks'][1]['rho']/a['peaks'][0]['rho']) for a in old]); v=np.array([a['peaks'][1]['lograte']-a['peaks'][0]['lograte'] for a in old]); h=CubicHermiteSpline(t,d,v);cross=brentq(h,.06,.065);jump=float(h(cross,1))
 ints={}
 for key in ['migration','material_log_acceleration']:
  s=[CubicSpline(t,[a['peaks'][j][key] for a in old]) for j in [0,1]]
  ints[key]=float(s[0].integrate(0,cross)+s[1].integrate(cross,.2))
 amps=[float(-.5*np.log(np.prod(CubicSpline(t,np.array([a['peaks'][j]['curvature'] for a in old]))(cross)))) for j in [0,1]]
 res={'branch_reference':{'cross':cross,'jump':jump,**ints,'variance_total':ints['migration']+jump,'laplace_log_A1_A0':amps[1]-amps[0]},'runs':{}}
 up=None;sel=None
 for path in paths:
  d=load(path);rows=d['rows'];t=[a['t'] for a in rows]
  if d.get('evalquad')==192:up=rows
  if d.get('evalquad')==256:sel=rows;continue
  stats=[]
  for i,p in enumerate(rows[0]['stats']):
   x=[a['stats'][i] for a in rows]; inte=lambda k:float(simpson([a[k] for a in x],x=t)); diff=x[-1]['material_mean_rate']-x[0]['material_mean_rate']; peak,pt=max((a['material_variance'],tt) for a,tt in zip(x,t))
   z={'p':p['p'],'variance_mass':inte('material_variance'),'material_acceleration':inte('material_mean_acceleration'),'integrated_acceleration':inte('total_acceleration'),'delta_rate':diff,'integral_error':inte('total_acceleration')-diff,'max_second_res':max(abs(a['second_res']) for a in x),'max_first_res':max(abs(a['first_res']) for a in x),'peak_variance':peak,'peak_sample_t':pt,'sources':{k:float(simpson([a['sources'][k] for a in x],x=t)) for k in x[0]['sources']},'lognorm_delta':x[-1]['lognorm']-x[0]['lognorm'],'rate_integral_err':inte('material_mean_rate')-(x[-1]['lognorm']-x[0]['lognorm'])}
   stats.append(z)
  res['runs'][os.path.basename(path).replace('.gz','')]={'N':d['N'],'PN':d['PN'],'evalquad':d.get('evalquad',0),'dt':d['dt'],'samples':len(rows),'max_vec1_closure':max(a['closure1'] for a in rows),'max_vec2_closure':max(a['closure2'] for a in rows),'stats':stats}
 if up is not None and sel is not None:
  comp=[]
  for r in sel:
   other=next((x for x in up if abs(x['t']-r['t'])<1e-10),None)
   if other is None:continue
   a=r['stats'][-1];b=other['stats'][-1];comp.append({'t':r['t'],'variance_256':a['material_variance'],'variance_192':b['material_variance'],'difference':a['material_variance']-b['material_variance'],'res_256':a['second_res'],'res_192':b['second_res']})
  res['selected_256_quad']={'common_nodes':comp,'max_512_second_res':max(abs(r['stats'][-1]['second_res']) for r in sel),'max_difference':max(abs(x['difference']) for x in comp)}
 return res
if __name__=='__main__':
 prior=sys.argv[1]; paths=sys.argv[2:]; print(json.dumps(summarize(prior,paths),indent=2))
