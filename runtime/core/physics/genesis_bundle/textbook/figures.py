import os,sys,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent.parent; out=Path(__file__).parent
sys.path.insert(0,str(root/'DRNAS_GENESIS_0_13')); sys.path.insert(0,str(root))
# wave_transfer accepts argv[1] as project path; ensure supplied by script.
sys.argv=[sys.argv[0],str(root/'DRNAS_GENESIS_0_13')]
import wave_transfer as w
r=json.loads((root/'wave_results.json').read_text()); b=json.loads((root/'bandwidth_results.json').read_text()); z=json.loads((root/'GENESIS_wave_0_15/self_results.json').read_text())
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.grid':True,'grid.alpha':.18,'axes.labelcolor':'#203449','xtick.color':'#203449','ytick.color':'#203449','text.color':'#203449','figure.figsize':(7.3,3.15),'savefig.bbox':'tight','savefig.pad_inches':.12,'legend.frameon':False,'lines.linewidth':2})
navy='#253b54'; teal='#12877d'; orange='#cb7040'
def save(fig,name): fig.tight_layout(); fig.savefig(out/(name+'.pdf')); plt.close(fig)
s=np.linspace(0,1,1201); vs=np.array([w.modes(t) for t in s]); fig,ax=plt.subplots(figsize=(7.3,3.05));ax.plot(s,vs[:,0],label='Uzdužni mod',color=navy);ax.plot(s,vs[:,1],label='Poprečni mod',color=teal); ax.set(xlabel='Normalizirana pozadina S',ylabel='Brzina / c',ylim=(.9,1.005));
for val in (.25,.875): ax.axvline(val,color=orange,ls='--',lw=1);ax.scatter([val],[1],color=orange,s=26,zorder=4)
ax.legend(loc='lower left'); save(fig,'speeds')
fig,ax=plt.subplots(figsize=(7.3,2.9)); ax.plot(s,1-vs[:,1]**2,color=teal);ax.set(xlabel='Normalizirana pozadina S',ylabel=r'$1-v_\perp^2/c^2$');ax.ticklabel_format(axis='y',style='sci',scilimits=(0,0));
for val in (.25,.875): ax.axvline(val,color=orange,ls='--',lw=1)
save(fig,'small_dip')
T=r['chosen']['hold_time']; ramp=r['ramp_time']; s0=r['S_initial']; sf=r['S_final']; plateau=r['chosen']['S']; th=np.pi/4
bounds=[0,ramp,2*ramp,2*ramp+T,3*ramp+T,4*ramp+T]; states=[(s0,0),(plateau,0),(plateau,th),(plateau,th),(plateau,0),(sf,0)];ts=np.linspace(0,bounds[-1],1000);ss=[];ths=[]
for t in ts:
 i=min(np.searchsorted(bounds,t,side='right')-1,4);h=(1-np.cos(np.pi*(t-bounds[i])/(bounds[i+1]-bounds[i])))/2;ss.append((1-h)*states[i][0]+h*states[i+1][0]);ths.append(np.degrees((1-h)*states[i][1]+h*states[i+1][1]))
fig,ax=plt.subplots(figsize=(7.3,3.0));ax.plot(ts,ss,label='S(t)',color=navy);ax.set(xlabel='Normalizirano vrijeme',ylabel='S',ylim=(0,1.02));ax2=ax.twinx();ax2.spines['right'].set_visible(True);ax2.plot(ts,ths,color=teal,label='Kut θ');ax2.set_ylabel('Kut u prostoru polja (°)',color=teal);ax2.set_ylim(0,50);ax2.grid(False)
for x in bounds[1:-1]:ax.axvline(x,color='#8493a4',lw=.8,ls=':')
ax.axhline(.25,color=orange,lw=1,ls='--');ax.axhline(.875,color=orange,lw=1,ls='--');ax.legend(loc='center left');ax2.legend(loc='center right');save(fig,'profile')
scan=next(x for x in r['scans'] if x['S']==plateau); time=[d['hold_time'] for d in scan['curve']]; val=np.array([d['fraction_chi'] for d in scan['curve']])*100
fig,ax=plt.subplots(figsize=(7.3,3.25));ax.plot(time,val,color=teal,label='χ');ax.plot(time,100-val,color=navy,label='φ');ax.scatter([T],[r['chosen']['audit']['fraction_chi']*100],color=orange,s=32,zorder=5);ax.axvline(T,color=orange,ls='--',lw=1);ax.set(xlabel='Trajanje platoa (zasebna simulacija za svaku točku)',ylabel='Udio izlazne energije (%)',ylim=(0,104));ax.legend(loc='center right');save(fig,'conversion')
fig,ax=plt.subplots(figsize=(7.3,3.0)); stages=r['chosen']['audit']['stage_history']; vals=[(d['E']-1)*100 for d in stages]; labels=['Ulaz','Rampa 1','Rampa 2','Plato','Rampa 3','Rampa 4'];ax.plot(range(len(vals)),vals,marker='o',color=navy); ax.axhline(0,color='#888888',lw=1);ax.set_xticks(range(len(vals)),labels);ax.set_ylabel('Promjena energije vala (%)');save(fig,'work')
fig,ax=plt.subplots(figsize=(7.3,3.05)); fre=np.array([d['frequency_ratio'] for d in b['spectrum']]); f=np.array([d['fraction_chi'] for d in b['spectrum']]);ax.plot(fre,100*f,color=teal);ax.axvline(1,color=orange,lw=1,ls='--');ax.set(xlabel='Omjer frekvencija k/k₀',ylabel='Izlazni udio χ (%)',ylim=(0,103));save(fig,'bandwidth')
fig,ax=plt.subplots(figsize=(7.3,3.05));
for i,d in enumerate(z['runs']):
 if d['seed']==0:continue
 t=[q['t'] for q in d['curve']]; f0=d['initial']['fraction']; f=np.array([q['fraction'] for q in d['curve']]); ax.plot(t,1e6*(f/f0-1),label=f'N={d["N"]}, A={d["A"]:.2f}, ε={d["seed"]:g}',color=[navy,teal,orange,'#7865a3'][i-1],lw=1.3)
ax.axhline(0,color='#aaaaaa',lw=.7);ax.set(xlabel='Normalizirano vrijeme (bez izvora)',ylabel='Relativna promjena udjela χ (ppm)');ax.legend(fontsize=8,ncol=2,loc='lower left');save(fig,'seed')
fig,ax=plt.subplots(figsize=(7.3,3.05));
for d,color in zip([z['runs'][2],z['runs'][4]],[navy,teal]):
 t=[q['t'] for q in d['curve']]; low=[q['Smin'] for q in d['curve']];hi=[q['Smax'] for q in d['curve']];ax.plot(t,hi,color=color,label=f'N={d["N"]} (maks.)',lw=1.4);ax.plot(t,low,color=color,ls='--',lw=1.2,label=f'N={d["N"]} (min.)')
ax.axhline(.875,color=orange,ls=':',lw=1.5);ax.set(xlabel='Normalizirano vrijeme',ylabel='Raspon S na mreži',ylim=(.60,.9));ax.legend(fontsize=8,ncol=2);save(fig,'domain')
fig,ax=plt.subplots(figsize=(7.3,3.05));
for i,d in enumerate([z['runs'][0],z['runs'][2],z['runs'][4]]):
 t=[q['t'] for q in d['curve']];e=np.array([q['E'] for q in d['curve']]);ax.plot(t,(e-e[0])*1e10,color=[orange,navy,teal][i],label=f'N={d["N"]}, A={d["A"]:.2f}',lw=1.4)
ax.set(xlabel='Normalizirano vrijeme',ylabel=r'$(E-E_0)\times10^{10}$');ax.legend(fontsize=9);save(fig,'drift')
print('figures created')
r2=json.loads((root/'GENESIS_wave_0_15/root_results.json').read_text());fig,axs=plt.subplots(1,2,figsize=(7.3,3.0),sharex=True)
for ax,d in zip(axs,r2['runs']):
 t=[q['t'] for q in d['curve']];lo=[q['Smin'] for q in d['curve']];hi=[q['Smax'] for q in d['curve']];ax.fill_between(t,lo,hi,color=teal,alpha=.18);ax.plot(t,lo,color=teal,lw=1);ax.plot(t,hi,color=teal,lw=1);ax.axhline(d['root'],color=orange,ls='--',lw=1.3,label=f'r = {d["root"]:g}');ax.set_title(f'S₀ = {d["S0"]:g}',fontsize=11);ax.set_xlabel('Vrijeme');ax.legend(fontsize=9)
axs[0].set_ylabel('Lokalni raspon S');save(fig,'crossings')
