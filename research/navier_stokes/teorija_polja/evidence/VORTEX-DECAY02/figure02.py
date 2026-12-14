"""One figure comparing two stationary material points and the source of the turnaround."""
import numpy as np
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import json,sys
def read(p):return json.loads(Path(p).read_text())
d=read('lat-'+sys.argv[1]+'-0.005.json')
rows=[x for x in d['rows'] if .35-1e-8<=x['t']<=.80+1e-8]
t=np.array([r['t']for r in rows])
def arr(k,j=4):return np.array([q[k][j] for q in rows])
plt.rcParams.update({'svg.fonttype':'none','font.family':'DejaVu Sans','svg.hashsalt':'decay02','axes.spines.top':False,'axes.spines.right':False})
ink='#112d41';mid='#466174'; teal='#00796b';blue='#3752b0';orange='#be4a20'
fig=plt.figure(figsize=(10.5,8),facecolor='white')
fig.text(.083,.938,'Kako druga čestica preuzima vrh vrtložnosti',color=ink,weight='bold',size=19)
fig.text(.083,.891,'Periodički 3D pokus    /    rez kao na '+sys.argv[1]+'³    /    ν = 0,01    /    vremenski korak 0,005',size=11,color=mid)
def axes(h,title,lo,hi,y):
    ax=fig.add_axes([.083,h,.85,.247])
    x=[.35,.4,.45,.5,.55,.6,.65,.7,.75,.8]
    ax.set_xlim(.35,.8);ax.set_xticks(x,labels=[f'{i:.2f}'.replace('.',',') for i in x])
    ax.tick_params(length=0,pad=7,labelcolor=mid)
    for sp in ax.spines.values():sp.set_color('#c5d2d7')
    ax.grid(axis='y',color='#dfe6eb',lw=.8)
    ax.set_axisbelow(True)
    ax.set_title(title,loc='left',size=13,pad=11,color=ink,weight='bold')
    ax.set_ylim(lo,hi);ax.set_yticks(y)
    ax.axvspan(.5,.68,color='#edd28d',alpha=.29)
    ax.axvline(.68,color='#85734c',lw=1,ls='--')
    return ax
a=axes(.55,'Vrtložnost na dvjema česticama',6,23.2,[8,12,16,20])
a.plot(t,arr('rho',7),color=blue,lw=2.6,label='Prva čestica')
a.plot(t,arr('rho'),color=teal,lw=2.7,label='Druga čestica')
a.legend(loc='upper right',bbox_to_anchor=(1.03,1.26),ncol=2,frameon=False,fontsize=11)
i=np.argmax(arr('rho'))
a.scatter(t[i],arr('rho')[i],color=teal,zorder=3)
a.text(t[i],arr('rho')[i]+.95,f"{arr('rho')[i]:.2f}".replace('.',','),color=teal,ha='center',weight='bold')
fig.text(.083,.454,'Od 0,50 do 0,68 vrtložnost na drugoj čestici raste, a na prvoj nastavlja padati.',size=11,color=ink)
b=axes(.127,'Stope na drugoj čestici',1,4.32,[1,2,3,4])
b.plot(t,arr('alpha'),color=teal,lw=2.6,label='Rastezanje')
b.plot(t,arr('loss'),color=orange,lw=2.6,label='Viskozni gubitak')
b.legend(loc='upper right',bbox_to_anchor=(1.03,1.26),ncol=2,frameon=False,fontsize=11)
b.set_xlabel('Vrijeme t',labelpad=7,color=mid)
fig.text(.083,.019,'Viskozni gubitak sustiže rastezanje oko t = 0,68. Obje su stope u tom trenutku pozitivne.',size=10.6,color=ink)
fig.savefig('DECAY02.svg',metadata={'Date':None})
fig.savefig('preview02.png',dpi=97)
