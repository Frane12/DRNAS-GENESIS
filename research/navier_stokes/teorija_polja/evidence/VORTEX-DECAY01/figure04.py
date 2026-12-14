"""Visualize sampled superlevel strength and peak in the original NS03 trajectory."""
import numpy as np
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import json
from review04 import records
plt.rcParams.update({'svg.fonttype':'none','font.family':'DejaVu Sans','svg.hashsalt':'NS04','axes.spines.top':False,'axes.spines.right':False})
base=json.loads(Path('core-original-128-60.json').read_text())
t,z,p,l,r,f=records(base,12)
om=np.array([v['omega_max'] for v in base['rows']])
ink='#142c40';mid='#466174'; teal='#00796b';blue='#3752b0';orange='#be4a20'
fig=plt.figure(figsize=(10.5,8),facecolor='white')
fig.text(.083,.938,'Jaka vrtložnost slabi, a vrh može opet rasti',color=ink,weight='bold',size=19)
fig.text(.083,.893,'Periodički 3D pokus    /    128³    /    ν = 0,01    /    prag vrtložnosti h = 12',size=12,color=mid)
def axes(box,title,top,yt):
    ax=fig.add_axes(box)
    ax.set_xlim(0,.60);ax.set_xticks(np.arange(7)/10,labels=['0','0,1','0,2','0,3','0,4','0,5','0,6'])
    ax.tick_params(length=0,pad=7,labelcolor=mid)
    for sp in ax.spines.values():sp.set_color('#c5d2d7')
    ax.grid(axis='y',color='#dfe6eb',lw=.8)
    ax.set_axisbelow(True)
    ax.set_title(title,loc='left',size=13,pad=11,color=ink,weight='bold')
    ax.set_ylim(0,top);ax.set_yticks(yt);ax.set_xlabel('Vrijeme t',color=mid,labelpad=5)
    return ax
a=axes([.083,.543,.855,.235],'Doprinosi promjeni jake vrtložnosti',47,[0,10,20,30,40])
a.plot(t,p,color=teal,lw=2.4,label='Rastezanje')
a.plot(t,l,color=orange,lw=2.4,label='Viskozni gubitak')
a.fill_between(t,p,l,where=l>p,color=orange,alpha=.16,interpolate=True)
a.legend(loc='upper left',bbox_to_anchor=(.55,1.31),ncol=2,frameon=False,fontsize=11)
fig.text(.083,.410,'Narančasto označava razdoblja u kojima viskoznost nadvlada rastezanje.',size=11,color=mid)
b=axes([.083,.124,.383,.192],'Mjera iznad praga  Z₁₂',4.6,[0,1,2,3,4])
c=axes([.556,.124,.382,.192],'Najveća vrtložnost na mreži',24,[0,6,12,18,24])
for ax,y,color in [(b,z,blue),(c,om,teal)]:
    ax.axvspan(.5,.60,color='#edd28d',alpha=.38)
    ax.plot(t,y,color=color,lw=2.6)
    for i in [-6,-1]:
        ax.scatter(t[i],y[i],s=28,c=color,zorder=3,clip_on=False)
        ax.text(t[i]+((.013 if ax==b else -.012) if i==-6 else .018),y[i]+(-3.2 if ax==c and i==-6 else (1.45 if ax==c else (1.07 if i==-6 else .48))),f'{y[i]:.2f}'.replace('.',','),ha='right',color=color,size=10,weight='bold')
fig.text(.083,.023,'Žuto označava interval od 0,50 do 0,60. Mjera iznad praga pada dok najviša vrijednost na mreži raste.',size=10.6,color=ink)
fig.savefig('NS04.svg',metadata={'Date':None})
fig.savefig('preview04.png',dpi=97)
