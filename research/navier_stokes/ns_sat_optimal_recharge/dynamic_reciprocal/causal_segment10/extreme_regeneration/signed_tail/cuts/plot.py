"""One figure from the actual original-time prefixes. No smoothing."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np

HERE=Path(__file__).resolve().parent
with (HERE/'prefixes.csv').open() as f:
    native=[row for row in csv.DictReader(f) if row['series']=='native']


def col(k,n=384):
    return np.array([float(row[k]) for row in native if row['n']==str(n)])


def hr(x,dec=2):
    return f'{x:.{dec}f}'.replace('.',',').replace('-','−')


bg, ink, muted = '#fafbf9','#192f41','#496270'
plt.rcParams.update({'font.size':11, 'text.color':ink,'axes.labelcolor':ink,
                     'xtick.color':muted,'ytick.color':muted,'font.family':'DejaVu Sans'})
fig=plt.figure(figsize=(12,8), facecolor=bg)
fig.text(.087,.937,'Potpisani doprinosi do završnog vremena T',size=21,weight='bold')
fig.text(.087,.893,'Periodičko polje iz §5   /   početak u 0   /   Z pada na cijelom intervalu   /   X = w = 1',size=12,color=muted)
ax=fig.add_axes([.09,.375,.63,.45])
low=fig.add_axes([.09,.116,.63,.153])
for a in (ax,low):
    a.set_facecolor(bg)
    a.set_xlim(0,.45)
    a.set_xticks(np.arange(10)*.05)
    a.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:hr(x)))
    a.spines[:].set_visible(False)
    a.tick_params(axis='both',length=0,pad=8)
    a.set_axisbelow(True)
    a.grid(axis='y',color='#d9e3e5',lw=.8)
    a.axhline(0,color='#98aeb4',lw=1)
ax.set_ylim(-.044,.025)
ax.set_yticks(np.arange(-4,3)/100)
ax.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:hr(x)))
ax.tick_params(labelbottom=False)
ax.text(0,1.022,'Prostorna sredina integrirana kroz vrijeme, mreža 384²',transform=ax.transAxes,weight='bold',size=11)
curves=[
    ('edge',1,'rub  ΔE','#007e82'),
    ('P_m',-1,'oduzeto  −Pₘ','#a96715'),
    ('lhs5',1,'lijeva strana §5','#77539b'),
    ('I_R_plus_edge',1,'$I_R$ + ΔE','#be4453'),
    ('int_K',1,'integral K','#517892'),
    ('I_R',1,'višak  $I_R$','#0e354e')]
for key,sgn,title,color in curves:
    v=sgn*col(key)
    ax.plot(col('T'),v,color=color,lw=2.8 if key=='I_R' else 1.95)
    ax.scatter(.45,v[-1],s=22,color=color,clip_on=False,zorder=4)
    ax.text(.462,v[-1],title,va='center',color=color,fontsize=10.6,weight='bold')
    ax.text(.629,v[-1],hr(v[-1],6),ha='right',va='center',fontsize=10.5,color=color)
low.text(0,1.11,'Potpisani rezidual §5  ·  lijeva strana − desna strana  (× 10⁻⁶)',transform=low.transAxes,weight='bold',size=11)
for n,color in [(96,'#a96715'),(192,'#007e82'),(384,'#0e354e')]:
    low.plot(col('T',n),1e6*col('residual5',n),lw=1.6,color=color,label=str(n)+'²')
low.legend(frameon=False,loc='center left',bbox_to_anchor=(1.017,.47))
low.set_ylim(-40,155)
low.set_yticks([-30,0,50,100,150])
low.set_xlabel('Završno vrijeme T',labelpad=9)
fig.text(.087,.022,'Svaki presjek koristi samo prethodne uzorke i T. Do T = 0,45 nema povratka na rekord.',color=muted,size=10)
fig.savefig(HERE/'cuts.png',dpi=180,facecolor=bg)
