"""Cohort histories. No smoothing. SVG with selectable text and optional raster preview."""
import json,sys
import numpy as np
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
mpl.rcParams.update({'font.family':'DejaVu Sans','svg.fonttype':'none','svg.hashsalt':'04',
                    'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,
                    'axes.spines.bottom':False,'text.color':'#142d42','xtick.color':'#374d60','ytick.color':'#374d60',
                    'axes.labelcolor':'#253c51','font.size':11})
fig,(ax,ay)=plt.subplots(2,1,figsize=(10.5,7.3),sharex=True,gridspec_kw={'height_ratios':[1.8,1]})
fig.subplots_adjust(left=.085,right=.97,top=.81,bottom=.15,hspace=.28)
fig.text(.065,.935,'Dva naleta jake vrtložnosti',fontsize=21,weight='bold')
fig.text(.066,.89,'Pratimo iste čestice prije i poslije odabira. Sjenčanje obuhvaća srednjih 80 % svake skupine.',fontsize=11)
rows=json.loads(Path('lat-256-0.005.json').read_text())['rows'][:161]
for a in [ax,ay]:
    a.set_xlim(0,.8)
    a.tick_params(axis='both',length=0,pad=8)
    a.set_axisbelow(True);a.grid(axis='y',color='#d9e3ea',lw=.8)
ax.axhline(20,lw=1.2,ls='--',color='#465865')
ax.set_ylim(4,23.5)
ax.set_yticks([5,10,15,20])
ax.set_ylabel('Iznos vrtložnosti')
ay.set_ylabel('Udio skupine')
ay.set_title('Koliki dio svake skupine u tom trenutku prelazi 20?',loc='left',fontsize=12,weight='bold',pad=8)
ay.set_ylim(-3,105)
ay.set_yticks([0,25,50,75,100],[f'{i} %' for i in [0,25,50,75,100]])
ay.set_xticks(np.arange(9)/10)
ay.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:('%.1f'%x).replace('.',',')))
ay.set_xlabel('Vrijeme u simulaciji',labelpad=9)
for i,col,lab in [(52,'#00796f','Odabir u 0,26  ·  8.192'),(136,'#bd481e','Odabir u 0,68  ·  7.105')]:
    f=np.load(f'trace-256-128-10-{i}.npz');r=f['R'];t=f['T']
    low,med,high=np.quantile(r,[.1,.5,.9],axis=1)
    ax.fill_between(t,low,high,color=col,alpha=.17,linewidth=0)
    ax.plot(t,med,color=col,lw=2.4,label=lab)
    ax.scatter(t[i],med[i],color=col,s=54,edgecolor='white',zorder=8)
    for a in [ax,ay]:a.axvline(t[i],ls=':',lw=1.2,color=col,alpha=.75)
    ay.plot(t,(r>20).mean(axis=1)*100,color=col,lw=2.2)
ax.plot(t,[row['top'] for row in rows],color='#4f6378',ls=(0,(4,2)),lw=1.4,label='Vrh na mreži')
ax.legend(loc='lower left',bbox_to_anchor=(-.01,.99),frameon=False,ncol=3,fontsize=10.4,columnspacing=2.1,handlelength=2.4)
fig.text(.065,.025,'DRNAS   /   VORTEX-DECAY04      •      Periodičko polje, ν = 0,01      •      Crte u boji prikazuju medijane u gornjem grafu.',fontsize=9.4,color='#445d75')
fig.savefig('DECAY04.svg',metadata={'Date':None})
if '--preview' in sys.argv:fig.savefig('preview04v.png',dpi=108)
