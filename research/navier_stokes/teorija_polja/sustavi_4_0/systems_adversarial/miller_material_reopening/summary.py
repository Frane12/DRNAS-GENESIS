import json,numpy as np
from pathlib import Path
D=Path(__file__).parent
def read(n):return json.loads((D/n).read_text())
m={n:read('n'+n+'.json') for n in ('48','48half','64')}
j={n:read('joint'+n+'.json') for n in m}
tube={n:read('tube'+n+'_low.json') for n in ('40','48')}
summary={}
for n in m:
 r=m[n]['rows'];t=np.array([v['t'] for v in r]);E=np.array([v['E'] for v in r]);rec=[0.]
 for e in [2,4]:
  ix=np.flatnonzero(E>=e*E[0]);i=ix[0];rec.append(float(np.interp(e*E[0],E[i-1:i+1],t[i-1:i+1])))
 records=[];jr=j[n]['rows'];tj=np.array([v['t'] for v in jr])
 for a,b in zip(rec,rec[1:]):
  tt=np.r_[a,t[(t>a)&(t<b)],b];tm=np.r_[a,tj[(tj>a)&(tj<b)],b];Ee=np.interp(tm,t,E);co=[];up=[];bands={}
  for k,v in zip(['core','near','outer'],j[n]['volume_weights']):
   coeff=np.array([np.trace(x['zones'][k]['B']) for x in jr]);vals=np.array([x['zones'][k]['M']*x['zones'][k]['r'] for x in jr])
   co.append(float(np.trapezoid(v*np.interp(tm,tj,coeff)/Ee,tm)));up.append(float(np.trapezoid(v*np.interp(tm,tj,vals)/Ee,tm)))
  for k in ['all','8-15','5-15','3-15']:
   def val(z):return np.array([x['bands'].get(k,{}).get(z,0.) for x in r])
   def I(z):return float(np.trapezoid(np.interp(tt,t,val(z)),tt))
   y=val('E');de=float(np.interp(b,t,y)-np.interp(a,t,y));bands[k]=dict(P=I('Pself'),X=I('X'),visc=I('visc'),deltaE=de,quadrature_defect=de-(I('Pself')+I('X')+I('visc')))
  records.append(dict(a=a,b=b,material_log_contributions=co,material_log_error=sum(co)-np.log(2),relative_upper=up,bands=bands))
 summary[n]=dict(records=records,matched_global_energy_maxerr=max(abs(a['E']-min(r,key=lambda x:abs(x['t']-a['t']))['E']) for a in jr),max_particle_quadrature_rel=max(abs(a['zones']['all']['M']/a['E']-1) for a in jr),max_partition_err=max(a['partition_G_error'] for a in jr))
for k,v in tube.items():
 for a in v['rows']:
  G=np.array(a['G']);B=np.array(a['B']);eig,Q=np.linalg.eigh(G);C=Q.T@B@Q;z=np.diag(C);a['principal_slopes']=z.tolist();a['rho']=float(np.linalg.eigvalsh((C-np.diag(z))/np.sqrt((-z[:,None])*(-z[None,:])))[-1]) if max(z)<0 else None
out=dict(miller=m,joint=j,tube=tube,summary=summary,exact=read('reopening_exact.json'))
(D/'all_results.json').write_text(json.dumps(out,separators=(',',':')))
