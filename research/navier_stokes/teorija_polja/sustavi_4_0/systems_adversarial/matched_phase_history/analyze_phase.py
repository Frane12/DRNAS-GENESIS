import json,numpy as np,sys
from pathlib import Path

def trace(x):return np.trace(x,axis1=-2,axis2=-1)
def analyze(f):
 d=json.load(open(f));r=d['rows'];o={'N':d['N'],'which':d['which'],'dt':d['dt'],'seed':d['pair']['seed'],'modal_error':d['pair']['modal_error'],'initial_E':r[0]['E'],'initial_Z':r[0]['Z'],'initial_P':r[0]['P'],'last_t':r[-1]['t'],'max_w_rel':max(v['w_rel'] for v in r),'max_s_rel':max(v['s_rel'] for v in r),'max_tail':max(v['tail'] for v in r),'max_sector_closure':max(x['closure'] for v in r for x in v['spectral']),'rows':[]}
 for a in r:
  G=np.array(a['global_Gram']);J=np.array(a['zones']);sumG=G.sum((0,1));pressure=G[2].sum(0);localp=J[:,2].sum(1);out={'t':a['t'],'Zratio':a['Z']/r[0]['Z'],'E':a['E'],'P':a['P'],'Z':a['Z'],'tail':a['tail'],'alloc_global':trace(G.sum(1)).tolist(),'channel_self':trace(G).diagonal().tolist(),'alloc_local':trace(J.sum(2)).tolist(),'pressure_eig_global':np.linalg.eigvalsh(pressure).tolist(),'pressure_eig_local':np.linalg.eigvalsh(localp).tolist(),'Z_mismatch':float(trace(sumG)-a['Z']),'w_rel':a['w_rel'],'s_rel':a['s_rel'],'zone_closure':a['zone_closure']};x=[]
  for v in a['spectral']:
   s=np.array(v['Gram']);x.append({'kap':v['kap'],'pressure_high':float(trace(s[1:,2].sum((0,1)))),'pressure_XYZ':float(trace(s[-1,2].sum(0))),'pressure_high_eig':np.linalg.eigvalsh(s[1:,2].sum((0,1))).tolist()})
  out['spectral']=x;o['rows'].append(out)
 direct=Path(f'direct_{d["which"]}{d["N"]}.json')
 if direct.exists():
  b=json.load(open(direct))['rows'];common=min(len(b),len(r));o['direct_match']={'nodes':common,'max_Z':max(abs(r[i]['Z']-b[i]['Z']) for i in range(common)),'max_E':max(abs(r[i]['E']-b[i]['E']) for i in range(common))};
  for i in range(common):o['rows'][i]['instant_pressure_Pprime']=b[i]['pressure_Pprime']
 return o
if __name__=='__main__':print(json.dumps({Path(p).stem:analyze(p) for p in sys.argv[1:]},indent=2))
