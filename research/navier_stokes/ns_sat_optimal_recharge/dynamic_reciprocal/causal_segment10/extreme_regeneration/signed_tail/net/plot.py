"""One panel per separate initial condition, with matched fall markers."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FuncFormatter
from report import subset, HERE

bg='#fafbf9'
ink='#132f43'
muted='#455f70'
palette=['#007c7a','#b65723',ink]
plt.rcParams.update({'font.size':11, 'text.color':ink, 'axes.labelcolor':ink,
                     'xtick.color':muted,'ytick.color':muted,'font.family':'DejaVu Sans'})
fig,axes=plt.subplots(2,1,figsize=(11.5,8.5),sharex=True)
fig.patch.set_facecolor(bg)
fig.subplots_adjust(left=.095,right=.95,top=.81,bottom=.12,hspace=.38)
fig.text(.087,.94,'Koliko je rasta pokriveno do reza T?',fontsize=21,weight='bold')
fig.text(.087,.895,'Dvije zasebne periodičke putanje   /   doprinosi cilju s rubom   /   mreža 384²',color=muted)
for i,(c,ax) in enumerate(zip('AB',axes)):
    rows=subset('fine',c)
    n=len(rows)//7
    def a(k):
        return np.array([r[k] for r in rows])
    t=a('T')
    ax.set_facecolor(bg)
    ax.spines[:].set_visible(False)
    ax.set_xlim(0,t[-1]+.08)
    ax.tick_params(length=0,pad=7)
    ax.axvspan(t[3*n],t[5*n],color='#e4efea')
    ax.axvline(t[5*n],ls=':',lw=1,c='#728c80')
    ax.set_axisbelow(True)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:.1f}'.replace('.',',').replace('-','−')))
    ax.grid(axis='y',color='#d3e2e4',lw=.8)
    ax.axhline(0,color='#9ab1bd',lw=1)
    for k,j,label in zip(('D_target','N_target','target'),range(3),
                         ('Nenadoknađeni pad','Ostatak do reza','Potpisani zbroj Γ')):
        ax.plot(t,a(k),color=palette[j],lw=2.7 if j==2 else 1.8,label=label)
    ax.set_ylim([(-.16,.41),(-.52,.55)][i])
    ax.set_title('Putanja '+c,loc='left',size=13,weight='bold',pad=10)
    for p,direction in [(5*n,-1),(7*n,-1)]:
        v=rows[p]['target']
        ax.scatter(t[p],v,c=ink,zorder=6,s=28)
        ax.annotate(f'{v:+.5f}'.replace('.',',').replace('-','−'),xy=(t[p],v),
                    xytext=((-12,-20) if p==5*n else (-9,-24)),textcoords='offset points',
                    ha='right',weight='bold',bbox=dict(facecolor=bg,alpha=.9,edgecolor='none',pad=2))
    if i==0:
        ax.text((t[3*n]+t[5*n])/2,.36,'posljednji pad Z',ha='center',color='#356053')
        ax.text((t[5*n]+t[7*n])/2,.36,'povratak na rekord',ha='center',color=muted)
    else:
        p=3*n+a('target')[3*n:].argmax()
        ax.scatter(t[p],a('target')[p],c=ink,zorder=6,s=28)
        ax.annotate('vrh pri povratku  +0,04136',xy=(t[p],a('target')[p]),xytext=(8.05,.29),
                    arrowprops=dict(arrowstyle='-',lw=1,color=ink),
                    bbox=dict(facecolor=bg,edgecolor='none',pad=1))
axes[0].legend(loc='lower right',bbox_to_anchor=(1.,1.005),frameon=False,ncol=3,fontsize=10)
axes[1].set_xlabel('Završno vrijeme T',labelpad=9)
fig.text(.087,.028,'Oba dijela određena su iz povijesti do T. Pri povratku na rekord svi raniji padovi pripadaju ostatku.',size=10,color=muted)
fig.savefig(HERE/'balance.png',dpi=165,facecolor=bg)
