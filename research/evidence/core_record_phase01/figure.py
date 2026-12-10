"""Plot the early-time record growth and the resolved palinstrophy tails."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

here = Path(__file__).parent
d = json.loads((here/'results/time-series.json').read_text())
plt.rcParams.update({'svg.fonttype':'none', 'font.family':'DejaVu Sans','axes.spines.top':False, 'axes.spines.right':False})
fig,(a,b)=plt.subplots(2,1,figsize=(7.1,5.1),sharex=True,gridspec_kw={'height_ratios':[2.2,1]},layout='constrained')
fig.suptitle('Isti početni spektar, različit rast enstrofije', x=.105, ha='left', weight='bold')
for n,color,style,label in [('packet128','#0c6681','-','Izvorno polje · 128³'),('packet96','#86b7c8',':','Izvorno polje · 96³'),('twin96','#b04b25','-','Promijenjene faze · 96³')]:
    r=[v for v in d[n] if v['t']<=.024+1e-10]
    a.plot([v['t'] for v in r],[v['G'] for v in r],color=color,ls=style,lw=2,label=label)
    b.plot([v['t'] for v in r],[100*v['Qtail'] for v in r],color=color,ls=style,lw=1.8)
a.axhline(1,color='#4c5257',ls='--',lw=1)
a.set_ylabel('Omjer rasta G'); b.set_ylabel('Udio Q u repu (%)'); b.set_xlabel('Vrijeme t')
a.legend(loc='upper right',fontsize=8,frameon=False)
for ax in (a,b):
    ax.grid(axis='y',alpha=.18)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos: f'{x:.3f}'.replace('.',',')))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda x,pos: f'{x:g}'.replace('.',',')))
a.set_xlim(0,.024)
fig.savefig(here/'results/fazni-par.svg')
