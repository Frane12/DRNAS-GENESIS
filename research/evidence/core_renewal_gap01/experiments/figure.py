"""Draw the complete cycle and paired phase interventions on a common enstrophy scale."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from summarize import read


def plot(root):
    fig,axes=plt.subplots(2,2,figsize=(10,6.6),sharey='row')
    fig.subplots_adjust(left=.095,right=.97,top=.81,bottom=.18,wspace=.16,hspace=.4)
    plt.rcParams['svg.fonttype']='none'
    fmt=FuncFormatter(lambda x,pos:f'{x:g}'.replace('.',','))
    fig.text(.095,.944,'Može li ponovna pobuda vratiti stari rekord?',size=18,weight='bold')
    fig.text(.095,.887,'Enstrofija u odnosu na prvi vrh · cijeli ciklus 128³ · promjena faze 96³',size=11,color='#455566')
    for i,nu in enumerate(('02','04')):
        a,b=axes[i]
        cycle=read(root/f'cycle128-{nu}.csv')
        growth=np.asarray([r['W']-float('.'+nu)*r['Q'] for r in cycle])
        turns=np.flatnonzero((growth[:-1]>0)!=(growth[1:]>0))
        extrema=[max(cycle[j:j+2],key=lambda row:row['Z']) for j in (turns[0],turns[-1])]
        H=extrema[0]['Z']
        a.plot([r['t'] for r in cycle],[r['Z']/H for r in cycle],lw=2.3,color='#086b77')
        a.scatter([r['t'] for r in extrema],[r['Z']/H for r in extrema],s=24,color='#086b77',zorder=3)
        a.set_ylabel(f'ν = 0,{nu}\nZ / prvi vrh')
        r=read(root/f'intervention96-{nu}.csv')
        for case,c,label in [('unchanged','#086b77','Izvorna putanja'),('flip_2_to_4','#bb4d28','Obrat faze, 2 < |k| ≤ 4'),('flip_4_to_8','#70568e','Obrat faze, 4 < |k| ≤ 8')]:
            s=[x for x in r if x['case']==case]
            b.plot([x['t'] for x in s],[x['Z']/x['historical_Z'] for x in s],color=c,lw=2,label=label)
        axis_start=.82
        a.set_xlim(axis_start,cycle[-1]['t']+.03)
        samples=[x['Z']/H for x in cycle if x['t']>=axis_start]+[x['Z']/x['historical_Z'] for x in r]
        y0,y1=min(min(samples),1.),max(max(samples),1.)
        a.set_ylim(y0-.035,y1+.045)
        for ax in (a,b):
            ax.axhline(1,ls='--',lw=1,color='#75818a',zorder=0)
            ax.grid(axis='y',alpha=.18);ax.xaxis.set_major_formatter(fmt);ax.yaxis.set_major_formatter(fmt)
            ax.spines[['right','top']].set_visible(False)
        b.set_xlim(r[0]['t'],1.50)
    axes[0,0].set_title('Do sljedećeg vrha',loc='left',size=12,weight='bold')
    axes[0,1].set_title('Učinak promjene faze',loc='left',size=12,weight='bold')
    for ax in axes[1]:ax.set_xlabel('Vrijeme t')
    fig.legend(*axes[0,1].get_legend_handles_labels(),loc='lower center',ncols=3,frameon=False,bbox_to_anchor=(.52,.04))
    fig.savefig(root/'povrat-rekorda.svg')


if __name__=='__main__':
    import sys
    plot(Path(sys.argv[1]))
