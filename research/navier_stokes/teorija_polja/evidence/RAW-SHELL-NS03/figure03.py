"""Plot measured filtered energies and powers. Supply two pair03 JSON files."""
from pathlib import Path
import sys,json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'svg.fonttype':'none','font.family':'DejaVu Sans','svg.hashsalt':'NS03','axes.spines.top':False,'axes.spines.right':False})
base,rev=[json.loads(Path(s).read_text()) for s in sys.argv[1:]]
assert base['case']=='original' and rev['case']=='reverse' and base['n']==rev['n'] and base['dt']==rev['dt']
def v(d,key,col):return np.array([r[col] for r in d['series'][str(key)]])
def hr(x):return f'{x:.2f}'.replace('.',',')
ink='#142c40';mid='#466174'; teal='#00796b';blue='#3752b0';orange='#be4a20'
fig=plt.figure(figsize=(10.5,8),facecolor='white')
fig.text(.083,.938,'Kad se energija na sitnoj skali počinje smanjivati?',color=ink,weight='bold',size=19)
fig.text(.083,.893,f"Periodički 3D pokus   /   N = {base['n']}³   /   ν = 0,01   /   T = 2",size=12,color=mid)
def axes(box):
    ax=fig.add_axes(box)
    ax.set_xlim(0,2);ax.set_xticks(np.arange(5)/2,labels=['0','0,5','1','1,5','2'])
    ax.tick_params(length=0,pad=7,labelcolor=mid)
    for sp in ax.spines.values():sp.set_color('#c5d2d7')
    ax.grid(axis='y',color='#dfe6eb',lw=.8)
    ax.set_axisbelow(True)
    return ax
for i,(d,title) in enumerate([(base,'Prvo polje'),(rev,'Polje s obrnutim redoslijedom')]):
    x=.083+.469*i
    ax=axes([x,.55,.386,.216])
    ax.set_ylim(0,1.22)
    ax.set_yticks([0,.5,1],labels=['0','50 %','100 %'])
    ax.set_title(title,loc='left',size=13,pad=5,color=ink,weight='bold')
    for k,color in ((8,teal),(16,blue)):
        yy=v(d,k,'A');tt=v(d,k,'t');ii=yy.argmax()
        ax.plot(tt,yy/yy.max(),color=color,lw=2.2)
        ax.scatter([tt[ii]],[1],color=color,s=32,zorder=3)
        ax.text(tt[ii]+((-0.076 if k==8 else .076) if i==0 else 0),1.085,hr(tt[ii]),color=color,ha='center',weight='bold',size=11)
    ax.set_xlabel('Vrijeme t',color=mid,labelpad=5)
fig.text(.083,.835,'K = 8',color=teal,weight='bold',size=11)
fig.text(.18,.835,'K = 16',color=blue,weight='bold',size=11)
fig.text(.291,.835,'Svaka krivulja prikazuje postotak vlastitog vrha ponderirane energije.',color=mid,size=10.4)
ax=axes([.083,.138,.855,.21]);ax.set_ylim(bottom=0,top=.062)
ax.set_yticks([0,.02,.04,.06],labels=['0','0,02','0,04','0,06'])
ax.set_title('Prvo polje na K = 16',loc='left',size=13,pad=10,color=ink,weight='bold')
t=v(base,16,'t');J=v(base,16,'J');loss=v(base,16,'visc')
ax.plot(t,J,color=teal,lw=2.4,label='Nelinearni dotok')
ax.plot(t,loss,color=orange,lw=2.4,label='Viskozni gubitak')
ax.fill_between(t,J,loss,where=(loss>=J),interpolate=True,color=orange,alpha=.16)
ax.legend(frameon=False,loc='upper right',fontsize=11)
ax.set_xlabel('Vrijeme t',color=mid)
fig.text(.083,.03,'Osjenčani dio pokazuje kada viskoznost uklanja više energije nego što je nelinearni prijenos dovodi.',color=ink,size=11)
fig.savefig('NS03.svg',metadata={'Date':None})
fig.savefig('preview.png',dpi=97)
