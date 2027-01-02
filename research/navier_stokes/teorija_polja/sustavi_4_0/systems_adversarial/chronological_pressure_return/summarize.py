import json,numpy as np,glob, pathlib
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
files=sorted(glob.glob('sl*.json'))
summaries={}
for fn in files:
 d=json.load(open(fn));r=d['rows']
 if len(r)!=16:continue
 t=np.array([i['t'] for i in r]);p=np.array([i['pressure_sum'] for i in r]);tot=p[:,:4].sum(axis=1)-p[:,8]
 hop=p[:,4:8].sum(axis=1)-p[:,0]
 vals=dict(N=d['N'],dt=d['dt'],points=len(t),Z=[r[0]['Z'],r[-1]['Z']],E=[r[0]['E'],r[-1]['E']],max_q_relative=max(i['q_relative_error'] for i in r),max_nested_q_abs=max(i['hop_error'] for i in r),max_pressure_split=float(abs(tot).max()),max_nested_pressure=float(abs(hop).max()),max_clipping=max(i['mask_clip_max'] for i in r),max_mask_volume_drift=float(np.max(np.abs([i['mask_volume_drift'] for i in r]))),max_projection_defect=max(i['forcing_defect_relative'] for i in r),tail_end=r[-1]['tail'],initial_A=p[0,:,0].tolist(),terminal_A=p[-1,:,0].tolist(),integrated_A=np.trapezoid(p[:,:,0],t,axis=0).tolist())
 if 'pressure_tensor' in r[-1]:
  P=np.array([i['pressure_tensor'] for i in r])
  vals['terminal_A_tensor_eigs']=np.linalg.eigvalsh(P[-1,:,0]).tolist()
  vals['max_tensor_split']=float(abs(P[:,:4].sum(axis=1)-P[:,8]).max())
  vals['max_nested_tensor_split']=float(abs(P[:,4:8].sum(axis=1)-P[:,0]).max())
 summaries[fn]=vals
 print(fn,vals)
pathlib.Path('summary.json').write_text(json.dumps(summaries,indent=2))
if not summaries:raise RuntimeError('No complete trajectories')
d=json.load(open('sl40half.json' if 'sl40half.json' in summaries else 'sl40.json'));r=d['rows']
t=[i['t'] for i in r];p=np.array([i['pressure_sum'] for i in r]);fig,ax=plt.subplots(2,1,figsize=(10,8),sharex=True)
cols=['#9f3a29','#d58024','#008a7c','#6a4ca1']
for i,(label,c) in enumerate(zip(['Stara jezgra A','Staro susjedstvo B','Stara okolina C','Novi izvor'],cols)):ax[0].plot(t,p[:,i,0],label=label,color=c,lw=2.2)
ax[0].plot(t,p[:,8,0],label='Puni tlačni doprinos',color='#17354d',lw=3)
ax[0].set_ylabel('Tlačni član u P′ (prostorni prosjek A)');ax[0].legend(loc='lower right',ncol=2,fontsize=9);ax[0].axhline(0,color='.65')
for i,(label,c) in enumerate(zip(['A → A → A','A → B → A','A → C → A'],cols[:3]),start=5):ax[1].plot(t,p[:,i,0],label=label,color=c,lw=2.2)
ax[1].axhline(0,color='.65');ax[1].set_ylabel('Povrat starog A (zadnja povratna etapa)');ax[1].set_xlabel('Vrijeme t');ax[1].legend()
fig.suptitle(f'DRNAS | Tlačna povijest jezgre • {d["N"]}³, Δt={d["dt"]}\nStara konfiguracija može promijeniti predznak',fontsize=15,fontweight='bold')
for a in ax:a.grid(alpha=.21)
fig.text(.5,.015,'Periodički puni 3DNS • materijalne oznake REFINE • globalna regularnost OPEN',ha='center',fontsize=9)
fig.tight_layout(rect=(0,.04,1,.93));fig.savefig('pressure_history.png',dpi=150)
