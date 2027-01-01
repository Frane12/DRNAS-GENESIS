import json,numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'text.color':'#17334b','axes.labelcolor':'#25374b','axes.titleweight':'bold'})
D={n:json.loads(Path(f'N{n}/results.json').read_text())['rows'] for n in (64,80,112)};fig,ax=plt.subplots(2,2,figsize=(11,8),layout='constrained');colors=['#aa4327','#007b79','#7852a0'];styles={64:'--',80:'-',112:':'}
for n,r in D.items():
 t=np.array([v['t'] for v in r]);ls=styles[n];a=[v['old'] for v in r];b=[v for v in r if v['recent'] is not None];tt=[v['t'] for v in b]
 for k,c,name in [('Z','#183f59','Stvarno Z'),('Z_passive','#687b95','Pasivno'),('Z_fresh','#00847c','Novi dio'),('cross','#bd4d26','Križni član')]:
  ax[0,0].plot(t,[v[k] for v in a],color=c,ls=ls,label=name if n==80 else None)
  ax[0,1].plot(tt,[v['recent'][k] for v in b],color=c,ls=ls,label=name if n==80 else None)
 for i,c in enumerate(colors):
  label=['Jezgra','Okolina','Ostatak početne kocke'][i] if n==80 else None
  ax[1,0].plot(t,[np.trace(v['local_cross'][i]) for v in a],color=c,ls=ls,label=label)
  ax[1,1].plot(tt,[np.trace(v['recent']['local_cross'][i]) for v in b],color=c,ls=ls,label=label)
for a in ax.flat:
 a.axvline(.275,color='#809dad',lw=1,ls='--');a.axhline(0,color='#9cabb7',lw=.8);a.set_xlabel('Vrijeme t');a.grid(alpha=.22);a.legend(fontsize=8,loc='best')
ax[0,0].set_title('A  Povijest od početka');ax[0,0].set_ylabel('Globalna enstrofija / križni član');ax[0,1].set_title('B  Povijest od prvog rekorda');ax[0,1].set_ylabel('Globalna enstrofija / križni član');ax[1,0].set_title('C  Križni članci po materijalnim zonama');ax[1,0].set_ylabel('Tr C');ax[1,1].set_title('D  Novi zapis nakon prvog rekorda');ax[1,1].set_ylabel('Tr C')
fig.suptitle('DRNAS / K5   •   Stara i nova vrtložnost\nIsti fluid, ista evolucija, potpisani vektorski odziv',fontsize=17,fontweight='bold',x=.02,ha='left');fig.text(.99,.004,'64³ isprekidano · 80³ puno · 112³ točkasto',ha='right',fontsize=9);fig.savefig('DRNAS_stara_nova_vrtloznost.png',dpi=180)
