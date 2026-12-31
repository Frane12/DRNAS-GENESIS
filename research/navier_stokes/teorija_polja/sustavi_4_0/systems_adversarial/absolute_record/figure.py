"""Diagnostic plots from the committed full-rate traces and original tensors."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from audit import NS, START, STOP, get, read

out = json.loads(Path('balances.json').read_text())
navy, teal, amber, plum = '#182F43','#00796E','#BD5819','#776099'
plt.rcParams.update({'text.color':navy,'axes.labelcolor':navy, 'axes.titleweight':'bold',
                     'font.family':'DejaVu Sans','font.size':10.5,'axes.titlesize':13,
                     'xtick.color':navy,'ytick.color':navy, 'axes.spines.right':False,
                     'axes.spines.top':False, 'axes.edgecolor':'#B3C5C6'})
fig,axes=plt.subplots(2,2,figsize=(13.6,8.4))
fig.subplots_adjust(left=.077,right=.966,top=.827,bottom=.123,hspace=.52,wspace=.265)
fig.text(.032,.945,'Apsolutni rekord i kasna primopredaja zona',size=21,weight='bold')
fig.text(.032,.902,'Taylor–Green   /   ν = 0,002   /   periodička MAC mreža   /   kontrolne putanje s pola koraka i arhivski presjeci',size=12)
for ax in axes.flat:
    ax.grid(axis='y',color='#DDE6EB',lw=.8)
    ax.set_axisbelow(True)
ax=axes[0,0]
a=read('tg_128_2')
ax.plot(a['t'],a['R'],color=amber,linestyle='--',label='R od početka',lw=2.3)
ax.plot(a['t'],a['Z'],color=teal,label='Z',lw=2)
ax.axvspan(START, STOP,color=plum,alpha=.16)
ax.text(37,1.1,'kasni prozor',rotation=90,ha='center',color=plum)
ax.set(xlim=(0,39.2),ylim=(0,3.2),xlabel='vrijeme',ylabel='enstrofija')
ax.set_title('1   Ukupni rekord ostaje isti nakon vrha na 128³',loc='left',pad=12)
ax.legend(frameon=False,loc='center right',bbox_to_anchor=(.89,.59))
ax=axes[0,1]
p=np.arange(3)
for i,n in enumerate(NS):
    rec=out['control'][f'{n}_2']['crossing']
    ax.bar(p[i]-.16,rec['dP'][2],.30,color=amber,label='ΔP visokog' if i==0 else '')
    ax.bar(p[i]+.16,rec['minus_dD'][2],.30,color=teal,label='−ΔD visokog' if i==0 else '')
ax.set_xticks(p,[f'{n}³' for n in NS])
ax.set_ylim(-.052,.001)
ax.set_ylabel('doprinos promjeni Z′')
ax.set_title('2   Prijelaz Z′ iz plusa u minus kod vrha',loc='left',pad=12)
ax.legend(frameon=False,loc='lower center',ncols=2)
ax=axes[1,0]
rows=get('channels_128_minmod_2.json')['rows']
t=np.array([r['t'] for r in rows])
s=np.array([r['Z_zone'] for r in rows])
h=s.sum(1)
b=s[:,1]/h
amp=np.r_[0,np.cumsum(.5*(b[:-1]+b[1:])*np.diff(h))]
move=np.r_[0,np.cumsum(.5*(h[:-1]+h[1:])*np.diff(b))]
for v,label,color in [(s[:,1]-s[0,1],'ukupno B',navy),(amp,'promjena H',teal),(move,'preraspodjela',plum)]:
    ax.plot(t,1e3*v,color=color,label=label,lw=2.2)
ax.axhline(0,color=navy,lw=.6)
ax.set(xlim=(START,STOP),xlabel='vrijeme',ylabel='promjena pohrane B   × 10³')
ax.set_title('3   Okolna zona B u arhivi na 128³',loc='left',pad=12)
ax.legend(loc='upper left',frameon=False)
ax=axes[1,1]
for i,(band,label,color) in enumerate(zip('LMH',['niski','srednji','visoki'],[plum,amber,teal])):
    ax.bar(p+(i-1)*.24,[1000*out['control'][f'{n}_2'][band]['late_Y_trap'] for n in NS],
           .23,label=label,color=color)
ax.set_xticks(p,[f'{n}³' for n in NS])
ax.set_ylabel('integral (P − D)   × 10³')
ax.axhline(0,color=navy,lw=.7)
ax.set_ylim(-18.5,2)
ax.set_title('4   Kasni potpisani saldo po pojasevima',loc='left',pad=12)
ax.legend(loc='lower center',frameon=False,ncols=3,fontsize=9.5)
fig.text(.032,.026,'Kasni prozor 35,095–38,935. Visoki pojas raste dok ukupni Z opada. Veličina kasnog prirasta nije prostorno konvergirala.',size=11,weight='bold',color=navy)
fig.savefig('diagnostic.png',dpi=155,facecolor='white')
