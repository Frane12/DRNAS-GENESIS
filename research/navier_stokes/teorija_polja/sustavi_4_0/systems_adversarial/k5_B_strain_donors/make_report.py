"""Integrate signed source/receiver tensors in both records with two quadratures."""
import json,numpy as np
from scipy.integrate import simpson
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
results={}
for family in ['donor','cube']:
 for g in ['48half','64']:
  name=family+g;d=json.load(open(name+'.json'));a=json.load(open('k'+g+'.json'))['rows'];r=d['rows']
  t=np.array([v['t'] for v in r]);ev=[0]+[i for i,v in enumerate(r) if v['event']];assert len(ev)==3,name
  D=np.array([v['donor'] for v in r]);S=np.array([v['stretch'] for v in r]);G=np.array([v['G'] for v in r]);vol=np.array([v['volumes'] for v in r])
  info=dict(N=d['N'],dt=d['dt'],scales=d['scales'],nodes=len(r),errors_max=np.max([v['errors'] for v in r],axis=0).tolist(),archive_error=max(v.get('archive_error',0) for v in r),volume_drift=np.max(abs(vol-vol[0]),axis=0).tolist(),records=[])
  for j,(i,k) in enumerate(zip(ev,ev[1:])):
   I=slice(i,k+1);T=t[I];M=simpson(D[I],x=T,axis=0);trap=np.trapezoid(D[I],x=T,axis=0);F=simpson(S[I],x=T,axis=0)
   B0=np.array(min(a,key=lambda z:abs(z['t']-T[0]))['particle_B'])[1];e,Q=np.linalg.eigh(B0);dg=G[k,1]-G[i,1]
   info['records'].append(dict(interval=[T[0],T[-1]],Ggain=(G[k]-G[i]).tolist(),signed_stretch=F.tolist(),donor=M.tolist(),trapezoid=trap.tolist(),B_start_axes=Q.tolist(),inherited=(e*(T[-1]-T[0])).tolist(),endpoint_fixed=np.diag(Q.T@dg@Q).tolist(),fresh_fixed=(np.diag(Q.T@dg@Q)-e*(T[-1]-T[0])).tolist(),donor_B_fixed=np.einsum('ki,mskl,li->msi',Q,M[:,:,1],Q).tolist(),donor_B_eigen=np.linalg.eigvalsh(M[:,:,1]).tolist()))
  results[name]=info
Path('signed_donor_summary.json').write_text(json.dumps(results,indent=2))
fig,axs=plt.subplots(2,2,figsize=(11,8),sharex=True)
cols=['#b56530','#147d83','#7962a5'];labels=['Jezgra A','Susjedstvo B','Okolina C']
for row,grid in enumerate(['48half','64']):
 for j in range(2):
  ax=axs[row,j];r=results['cube'+grid]['records'][j];D=np.array(r['donor_B_fixed'])[0];x=np.arange(3)
  for s in range(3): ax.bar(x+(s-1)*.23,D[s],width=.22,label=labels[s],color=cols[s])
  ax.axhline(0,color='#17334b',lw=.8);ax.set_xticks(x,['Smjer 1','Smjer 2','Smjer 3']);ax.grid(axis='y',alpha=.2);ax.set_title(f'{"48³, dt/2" if row==0 else "64³"}  ·  rekord {j+1}',loc='left',fontweight='bold')
axs[0,0].set_ylabel('Potpisano rastezanje');axs[1,0].set_ylabel('Potpisano rastezanje');axs[0,1].legend(loc='upper left',frameon=False)
fig.suptitle('Tko rasteže isti materijalni B?',fontweight='bold',fontsize=20,x=.08,ha='left')
fig.text(.08,.925,'Izvor gradijenta brzine iz označene vrtložnosti; vlastite osi početne brzine promjene G, fiksne unutar rekorda.',fontsize=10)
fig.text(.08,.025,'Glatke materijalne oznake iz početnih kocaka (širina 0,13). Puni ω u svakoj kontrakciji. Periodički DNS; kasne amplitude REFINE.',fontsize=9)
fig.tight_layout(rect=(0.04,.05,.99,.9));fig.savefig('DRNAS_tko_rasteze_B.png',dpi=180)
for n,info in results.items():
 print(n,'count',info['nodes'],'err',np.max(info['errors_max']),'archive',info['archive_error'],'drift',np.max(info['volume_drift']))
 for j,r in enumerate(info['records']):
  M=np.array(r['donor']);tr=np.trace(M[:,:,1],axis1=-2,axis2=-1);print('record',j+1,'traces',tr.round(6),'fixed',np.array(r['donor_B_fixed']).round(5),'net',np.trace(np.array(r['signed_stretch'])[1]))
