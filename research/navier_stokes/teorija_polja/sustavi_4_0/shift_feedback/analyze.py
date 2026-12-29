import numpy as np,csv,json
from pathlib import Path
from scipy.integrate import simpson
base=Path(__file__).parent
allout={}
for p in sorted(base.glob('*/shift.csv')):
 a=np.genfromtxt(p,delimiter=',',names=True)
 d={}
 for den in [32,16,8,4]:
  for ax in range(4):
   x=a[(a['den']==den)&(a['axis']==ax)]
   t=x['t'];r2=x['r2'][0];W=x['W'];D=x['De'];S=x['Edot'];E=x['Ee'];M=x['Em'];Dm=x['Dm'];
   w=float(simpson(W,x=t));dd=float(simpson(D,x=t));q=float(simpson(S,x=t));qM=float(simpson(x['Mdot'],x=t))
   phy=x['physical_W'];ok=np.isfinite(phy)
   def integ(z):return float(simpson(z,x=t))
   d[f'{den}:{ax}']={'n':len(x),'r2':r2,'E0':float(E[0]),'ET':float(E[-1]),'Emax':float(E.max()),'t_peak':float(t[E.argmax()]),'initial_rate':float(S[0]),'end_rate':float(S[-1]),'positive_rate_samples':int(np.sum(S>0)),'negative_rate_samples':int(np.sum(S<0)),'positive_W_samples':int(np.sum(W>0)),'negative_W_samples':int(np.sum(W<0)),'W':w,'D':dd,'net':-w-dd,'positive_supply':integ(np.maximum(-W,0)),'negative_supply':integ(np.maximum(W,0)),'integral_error':float(E[-1]-E[0]-q),'trap_error':float(E[-1]-E[0]-np.trapezoid(S,t)),'M_integral_error':float(M[-1]-M[0]-qM),'physical_n':int(ok.sum()),'physical_error':float(np.max(np.abs(phy[ok]-W[ok]))) if ok.any() else None,'identityE':float(np.max(abs(x['actual_E_identity']))),'identity_edot':float(np.max(abs(S+W+D))),'identity_mdot':float(np.max(abs(x['Mdot']-W/4+Dm))),'peak_normed':float(E.max()/r2),'end_normed':float(E[-1]/r2)}
 data={'steps':int(a['step'].max()),'T':float(a['t'].max()),'records':int(a['record'].max()),'Z0':float(a['Z'][0]),'ZT':float(a['Z'][-1]),'Zmax':float(a['Z'].max()),'Z_peak_t':float(a['t'][a['Z'].argmax()]),'shifts':d}
 for den in [32,16,8,4]:
  x=[a[(a['den']==den)&(a['axis']==ax)] for ax in range(3)]
  j=sum(2*r['Ee']/r['r2'] for r in x)/x[0]['Z']
  data[f'gradient_ratio_{den}']=[float(j[0]),float(j[-1]),float(j.min()),float(j.max())]
 allout[p.parent.name]=data
 print(p.parent.name,'steps=',data['steps'],'T=',data['T'],'records=',data['records'],'Z0/max/end=',data['Z0'],data['Zmax'],data['ZT'],'peak t',data['Z_peak_t'])
 print('direct max',max((v['physical_error'] or 0) for v in d.values()),'edot/mdot',max(v['identity_edot'] for v in d.values()),max(v['identity_mdot'] for v in d.values()),'quad max',max(abs(v['integral_error']) for v in d.values()),'ratio32',data['gradient_ratio_32'])
 print('normed at smallest scale', [(ax,d[f'32:{ax}']['ET']/d[f'32:{ax}']['E0'] if d[f'32:{ax}']['E0']>1e-14 else None, d[f'32:{ax}']['W'],d[f'32:{ax}']['D'],d[f'32:{ax}']['positive_rate_samples'],d[f'32:{ax}']['negative_rate_samples']) for ax in range(4)])
(base/'results.json').write_text(json.dumps(allout,indent=2))
