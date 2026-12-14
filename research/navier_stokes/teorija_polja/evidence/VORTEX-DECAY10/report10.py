"""Verify the sampled sign changes and plot pressure power vs spectral flux."""
import csv, json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np

def load(path):
    with open(path) as f:
        return [{k:float(v) for k,v in x.items() if v} for x in csv.DictReader(f)]

def changes(t,y):
    return [dict(interval=[x,z],linear=x-a*(z-x)/(b-a)) for x,z,a,b in
            zip(t,t[1:],y,y[1:]) if (a>0>b or b>0>a)]

def column(data,k):
    return np.array([r[k] for r in data])

def flux(data):
    out={}
    for i in range(2,7):
        a=column(data,'flux_above_'+str(i))
        out[i]=dict(start=a[0],end=a[-1],min_after_start=min(a[1:]))
        assert min(a[1:])>0.
    return out

results={}
for file in ['cross10-32-72.csv','cross10-42-72.csv','cross10-42-96.csv']:
    a=load(file)
    t=column(a,'t')
    assert all(np.diff(t)>0)
    out={k:changes(t,column(a,k)) for k in ['P1','P15']}
    assert len(out['P1'])==len(out['P15'])==1
    assert out['P15'][0]['interval'][1]<out['P1'][0]['interval'][0]
    results[file]=dict(count=len(t),crossings=out,flux=flux(a))

raw=load('series10.csv')
results['total_pressure']={}
blue='#206188'
red='#b94620'
ink='#172c3c'
plt.rcParams.update({'svg.fonttype':'none','font.family':'DejaVu Sans',
                    'svg.hashsalt':'drnas10','text.color':ink,'font.size':11})
fig,axs=plt.subplots(3,1,figsize=(10,8.7),sharex=True)
fig.subplots_adjust(left=.119,right=.96,bottom=.114,top=.858,hspace=.53)
fig.text(.04,.946,'Kada tlak prestaje hraniti brži dio toka?',fontsize=20,weight='bold')
fig.text(.04,.907,'Obrnuta početna brzina   /   periodički 3D tok   /   ν = 0,05   /   n = 42   /   M = 96',color='#46647b')
for i,(U,k,c) in enumerate([(1.5,'P15',red),(1.,'P1',blue)]):
    z=[r for r in raw if r['U']==U and r['sign']==-1]
    total=column(z,'pressure_work')+column(z,'boundary_p')
    ts=column(z,'t')
    results['total_pressure'][U]=dict(crossings=changes(ts,total),end=total[-1],min=min(total))
    assert max(column(z,'dH'))<0.
    x=results[file]['crossings'][k][0]['linear']
    ax=axs[i]
    ax.plot(t,1e6*column(a,k),'.-',ms=4.8,lw=2.1,color=c,label='Unutarnji rad tlaka')
    ax.plot(ts,1e6*total,'--',lw=1.8,color=ink,label='Zbroj s rubnim radom tlaka')
    ax.axvline(x,lw=1,ls=':',color=c)
    ax.scatter([x],[0],s=51,color=c,edgecolor='white',zorder=4)
    ax.text(x+.006,7 if i==0 else 52,('%.4f'%x).replace('.',','),color=c,weight='bold')
    ax.set_title('Prag brzine U = '+str(U).replace('.',','),loc='left',fontsize=12,weight='bold',pad=10)
    ax.set_ylabel('Snaga  ×  10⁶')
    ax.legend(loc='upper right',ncol=1,frameon=False,fontsize=10)
assert results['total_pressure'][1.]['min']>0.
assert len(results['total_pressure'][1.5]['crossings'])==1
axs[2].plot(t,column(a,'flux_above_3'),'.-',color='#087259',lw=2.3,ms=4.8)
axs[2].set_title('Nelinearni prijenos energije prema valnim brojevima |k| > 3',loc='left',fontsize=12,weight='bold',pad=10)
axs[2].set_ylabel('Snaga')
axs[2].set_xlabel('Vrijeme simulacije',labelpad=7)
axs[2].set_xticks(np.arange(0,.31,.05))
axs[2].xaxis.set_major_formatter(FuncFormatter(lambda x,pos:('%.2f'%x).replace('.',',')))
axs[2].yaxis.set_major_formatter(FuncFormatter(lambda x,pos:('%.2f'%x).replace('.',',')))
for ax in axs:
    ax.set_xlim(0,.30)
    ax.set_axisbelow(True)
    ax.grid(color='#dfe6ea',linewidth=.75)
    ax.axhline(0,color='#899da6',lw=1,zorder=1)
    ax.tick_params(length=0,pad=6,colors='#405e72',labelsize=10)
    for sp in ax.spines.values():sp.set_visible(False)
fig.text(.04,.023,'Prva dva prikaza mjere lokalni rad tlaka. Treći prikazuje prijenos na cijeloj periodičkoj domeni.',fontsize=10,color='#46647b')
fig.savefig('DECAY10.svg',metadata={'Date':None})
Path('crossings10.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
