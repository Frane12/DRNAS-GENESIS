"""Two different periodic runs. Time and the spatially averaged squared vorticity."""
import sys
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np
from audit07 import flow,shear,arr
mpl.rcParams.update({'font.family':'DejaVu Sans','svg.fonttype':'none','svg.hashsalt':'07',
    'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,
    'text.color':'#122e43','xtick.color':'#374d60','ytick.color':'#374d60','axes.labelcolor':'#253c51',
    'font.size':10.5})
fig,(ax,ay)=plt.subplots(2,1,figsize=(10,8.35),gridspec_kw={'height_ratios':[1,1.12]})
fig.subplots_adjust(left=.095,right=.953,top=.81,bottom=.132,hspace=.61)
teal='#00786f';red='#bb4b1f';blue='#33548a';gold='#946210';ink='#152f47'
fig.text(.057,.943,'Kad enstrofija ponovno obori rekord',size=20,weight='bold')
fig.text(.058,.901,'U oba pokusa kinetička energija opada. Vrhovi označavaju najveće vrijednosti u uzorkovanim naletima.',size=10.6)
r=flow(60,144,36,.01)
ax.set_title('1     Dva rekorda u strujanju koje ovisi o sve tri koordinate',loc='left',size=12,weight='bold',pad=14)
t=arr(r,'t');y=arr(r,'Y')
ax.axvspan(t[153],t[215],color='#e5f4ed',zorder=-5)
ax.hlines(y[87],t[87],t[215],color=blue,lw=1.2,ls='--')
ax.plot(t,y,lw=2.6,c=teal)
for p,label,off in [(87,'4,020',.16),(153,'3,427',-.29),(307,'4,787',.16)]:
    ax.scatter(t[p],y[p],s=56,color=teal,ec='white',zorder=4)
    ax.text(t[p],y[p]+off,label,c=teal,weight='bold',ha='center')
ax.scatter(t[215],y[215],s=52,ec='white',color=blue,zorder=4)
ax.annotate('Prelazak starog rekorda',xy=(t[215],y[215]),xytext=(5.65,3.55),
             arrowprops={'arrowstyle':'-','color':blue},color=blue,size=9.6)
ax.text((t[153]+t[215])/2,2.77,'−4,50 % energije',color=teal,size=9.5,ha='center',weight='bold')
ax.set_xlim(0,9);ax.set_ylim(2.6,5.25);ax.set_xticks(np.arange(10))
ay.set_title('2     Tri rekorda u posebnom smičnom toku',loc='left',size=12,weight='bold',pad=14)
r=shear(960)
t=arr(r,'t');y=arr(r,'Y');w=arr(r,'parts')
ay.plot(t,y,lw=2.4,c=ink,label='Ukupno')
for i,col,tag in [(2,red,'kₓ = 49'),(1,gold,'kₓ = 7'),(0,teal,'kₓ = 1')]:
    ay.plot(t,w[:,i],lw=1.8,color=col,label=tag)
for j,s in [(41,'2,415'),(155,'3,393'),(519,'4,055')]:
    ay.scatter(t[j],y[j],s=55,ec='white',color=ink,zorder=5)
    ay.text(t[j],y[j]+.23,s,weight='bold',ha='center',c=ink)
ay.set_xlim(0,80);ay.set_ylim(-.05,4.75)
ay.legend(ncol=4,frameon=False,loc='lower right',bbox_to_anchor=(1.017,1.01),handlelength=1.5,columnspacing=1.1,fontsize=9.2)
for a in [ax,ay]:
    a.set_ylabel('Enstrofija Y')
    a.set_xlabel('Vrijeme u simulaciji',labelpad=7)
    a.tick_params(length=0,pad=7);a.set_axisbelow(True);a.grid(axis='y',color='#d9e3ea',lw=.8)
    a.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:('%g'%x).replace('.',',')))
fig.text(.058,.022,'DRNAS   /   VORTEX-DECAY07       •       U donjem grafu ukupna enstrofija uključuje i doprinos osnovnog smicanja.',size=9.4,color='#445d75')
fig.savefig('DECAY07.svg',metadata={'Date':None})
if '--preview' in sys.argv:fig.savefig('preview07.png',dpi=105)
