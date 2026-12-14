"""Plot measured optima and peak values for the same restart. No interpolation beyond line segments."""
import sys
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np
from audit06 import data
mpl.rcParams.update({'font.family':'DejaVu Sans','svg.fonttype':'none','svg.hashsalt':'06',
                     'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,
                     'text.color':'#122e43','xtick.color':'#374d60','ytick.color':'#374d60',
                     'axes.labelcolor':'#253c51','font.size':10.5})
fig,(ax,ay)=plt.subplots(2,1,figsize=(10,7.4),sharex=True)
fig.subplots_adjust(left=.11,right=.95,top=.758,bottom=.15,hspace=.46)
fig.text(.065,.935,'Isto početno polje, različita viskoznost',size=20,weight='bold')
fig.text(.066,.89,'Sve tri evolucije kreću u t = 0,64. Gornji graf mjeri koncentraciju iznad 20, donji najvišu vrtložnost.',size=11)
for mu,col,txt in [(90,'#00796f','ν = 0,009'),(100,'#325694','ν = 0,010'),(115,'#b64419','ν = 0,0115')]:
    rows=data(256,mu)['rows']
    t=np.array([r['t'] for r in rows])
    f=np.array([r['F'] for r in rows])*1e6
    rho=np.array([r['peak'] for r in rows])
    ax.plot(t,f,c=col,lw=2.3,label=txt)
    ay.plot(t,rho,c=col,lw=2.3)
    if mu!=115:
        for a,w in [(ax,f),(ay,rho)]:
            p=w.argmax()
            a.scatter(t[p],w[p],s=48,ec='white',color=col,zorder=6)
            if a is ay and mu==100:
                a.annotate('20,49',(t[p],w[p]),xytext=(.666,21.03),arrowprops=dict(arrowstyle='-',color=col,lw=.8),color=col,size=10,weight='bold')
            else:
                a.text(t[p]+.003,w[p]+(.95 if a is ax else .13),('%.2f'%w[p]).replace('.',','),color=col,weight='bold',size=10)
ax.set_ylim(-.9,34);ay.set_ylim(17.5,21.3)
ax.set_title('Koncentracija F₂₀',loc='left',size=12,weight='bold',pad=10)
ay.set_title('Najveći iznos vrtložnosti',loc='left',size=12,weight='bold',pad=10)
ax.set_ylabel('F₂₀  (× 10⁻⁶)');ay.set_ylabel('Vrtložnost')
ay.axhline(20,color='#626f7b',lw=1,ls='--')
ay.set_xlabel('Vrijeme u simulaciji',labelpad=9)
fig.legend(loc='lower left',bbox_to_anchor=(.058,.800),ncol=3,frameon=False,handlelength=3,columnspacing=3.4)
for a in [ax,ay]:
    a.set_xlim(.64,.80)
    a.tick_params(length=0,pad=8)
    a.set_axisbelow(True);a.grid(axis='y',color='#d9e3ea',lw=.8)
    a.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:('%.2f'%x).replace('.',',')))
    a.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:('%g'%x).replace('.',',')))
ay.set_xticks(np.arange(64,81,2)/100)
fig.text(.065,.025,'DRNAS   /   VORTEX-DECAY06     •     Periodičko polje, rez 256. Za obrnuti smjer brzine vidi zasebnu kontrolu u tablici.',size=9.4,color='#445d75')
fig.savefig('DECAY06.svg',metadata={'Date':None})
if '--preview' in sys.argv:fig.savefig('preview06.png',dpi=105)
