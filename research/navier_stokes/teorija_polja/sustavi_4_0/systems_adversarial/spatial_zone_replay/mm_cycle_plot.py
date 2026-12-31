"""Plot measured TG samples. No interpolation beyond line segments."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np

root=Path(__file__).resolve().parent
with (root/'mm_signed_samples.csv').open() as f:
    rows=[r for r in csv.DictReader(f) if r['N']=='128']
def v(name):
    return np.array([float(r[name]) for r in rows])
t=v('t')
navy,green,red,gold='#173552','#007971','#b83e35','#945d08'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,
    'axes.spines.bottom':False,'axes.spines.left':False,'axes.spines.right':False,
    'axes.labelcolor':navy,'xtick.color':navy,'ytick.color':navy,'text.color':navy})
fig,axs=plt.subplots(3,1,figsize=(11,9),sharex=True)
fig.subplots_adjust(left=.085,right=.71,bottom=.108,top=.835,hspace=.39)
fig.text(.075,.935,'Što ostaje nakon povratnog rada?',weight='bold',size=19)
fig.text(.075,.891,'Taylor–Green   /   128³   /   17 vremenskih presjeka   /   sve stope prikazane su u jedinicama 10⁻⁶',size=11)
def chart(ax,title,lines):
    ax.set_title(title,loc='left',size=12,weight='bold',pad=10)
    ax.tick_params(length=0,pad=6)
    ax.grid(axis='y',color='#dfe6ef',lw=.8)
    ax.axhline(0,color='#9dabba',lw=.9)
    for name,color,y in lines:
        ax.plot(t,y*1.e6,lw=2,marker='o',ms=3.6,color=color,label=name)
    ax.legend(loc='center left',bbox_to_anchor=(1,.5),frameon=False,labelspacing=1.1)
chart(axs[0],'1   /   Unos u visoki pojas okolne zone B',[
    ('Svi parovi iz A i B',navy,v('C_B_high')),('Svi parovi iz A',gold,v('AB_high')),
    ('Srednji par iz A',green,v('AB_MM'))])
chart(axs[1],'2   /   Lokalni saldo visokog pojasa B',[
    ('Puna stopa rasta',navy,v('Y_B_high')),('Promjena oznake',green,v('M_B_high')),
    ('Nelinearni + viskozni rad',red,v('C_B_high')+v('V_B_high'))])
chart(axs[2],'3   /   Sve zone, dva srednja i jedan visoki pojas',[
    ('M prenosi M u visoki',green,v('MM_to_H')),('M prenosi visoki u M',red,v('MH_to_M')),
    ('Visoki prenosi M u M',gold,v('HM_to_M')),('Zbroj tri člana',navy,v('cycle'))])
axs[2].set_xticks(t[::2])
axs[2].xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:.2f}'.replace('.',',')))
axs[2].set_xlabel('Vrijeme',labelpad=9)
axs[2].set_xlim(t[0]-.06,t[-1]+.06)
fig.text(.085,.021,'Globalni H negativan je na svih 17 presjeka. Točke su arhivirana mjerenja, spojnice služe čitanju.',size=10)
fig.savefig(root/'mm_cycle.png',dpi=165,facecolor='white')
