import json,numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'text.color':'#17334b','axes.labelcolor':'#25374b','axes.titleweight':'bold'})
fig,ax=plt.subplots(2,2,figsize=(11,8),layout='constrained');colors={'grow':'#007f83','brake':'#b44529'};styles={32:'--',48:'-'};trace=lambda x:np.trace(x,axis1=-2,axis2=-1)
for n in (32,48):
 for which in ('grow','brake'):
  d=json.load(open(f'{which}{n}.json'));r=d['rows'];t=[a['t'] for a in r];c=colors[which];ls=styles[n];label=('Rast' if which=='grow' else 'Početno kočenje')+' '+str(n)+'³';
  ax[0,0].plot(t,[a['Z']/r[0]['Z'] for a in r],label=label,c=c,ls=ls)
  ax[1,0].plot(t,[trace(np.array(a['global_Gram'])[2].sum(0)) for a in r],label=label,c=c,ls=ls)
  ax[1,1].plot(t,[trace(np.array(a['zones'])[0,2].sum(0)) for a in r],label=label,c=c,ls=ls)
  if n==48:
   b=json.load(open(f'direct_{which}48.json'))['rows'];ax[0,1].plot([a['t'] for a in b],[a['pressure_Pprime'] for a in b],label=label,c=c)
for a in ax.flat:a.axhline(0,color='#9cabb7',lw=.8);a.set_xlabel('Vrijeme t');a.grid(alpha=.22);a.legend(fontsize=8,loc='best')
ax[0,0].set_title('A  Različite faze, identičan spektar');ax[0,0].set_ylabel('Z/Z₀');ax[0,0].axhline(1,color='#9cabb7',lw=.8)
ax[0,1].set_title('B  Trenutačna tlačna reakcija');ax[0,1].set_ylabel('−⟨ω·Hω⟩ u P′')
ax[1,0].set_title('C  Povijesni tlačni kanal — cijela kutija');ax[1,0].set_ylabel('Potpisana alokacija tr G_P')
ax[1,1].set_title('D  Povijesni tlačni kanal — ista jezgra');ax[1,1].set_ylabel('Potpisana alokacija tr G_P,C')
fig.suptitle('DRNAS / dva jednaka početna spektra\nTrenutačni tlak i prenesena reakcija nisu ista bilanca',fontsize=17,fontweight='bold',x=.02,ha='left');fig.savefig('DRNAS_faze_povijest_tlaka.png',dpi=180)
