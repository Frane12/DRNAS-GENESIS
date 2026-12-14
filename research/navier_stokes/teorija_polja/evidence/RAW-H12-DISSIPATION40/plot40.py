from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import json,csv
from fractions import Fraction as F
root=Path(__file__).parent
rows=list(csv.DictReader((root/'dns-96-256.csv').open()))
x=[float(r['t']) for r in rows]
T=float(F(json.loads((root/'results.json').read_text())['results']['40-weight1920']['both16']['negative_time']))
data=lambda k:[float(r[k]) for r in rows]
plt.rcParams.update({'font.size':11,'svg.fonttype':'none','font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False})
fig,(ax,bx)=plt.subplots(2,1,figsize=(10,6.6),sharex=True)
fig.subplots_adjust(left=.085,right=.974,top=.81,bottom=.115,hspace=.35)
fig.text(.083,.935,'H12  /  Enstrofija i bilanca istezanja',fontsize=20,weight='bold',color='#142e46')
fig.text(.083,.875,'Krivulje prikazuju numerički tok na 96³. Zeleno područje označuje interval s ogradom za Z′ < 0.',color='#334e60')
for a in (ax,bx):
    a.axvspan(0,T,color='#def3e9');a.axvline(T,ls='--',color='#21876c',lw=1.2)
    a.set_xlim(0,x[-1]);a.grid(axis='y',color='#8298a7',alpha=.25)
    a.spines['bottom'].set_color('#c5d0d5')
    a.tick_params(length=0,pad=7,colors='#405469')
    a.yaxis.set_major_formatter(FuncFormatter(lambda t,p:f'{t:g}'.replace('.',',')))
ax.plot(x,data('Z'),color='#17528c',lw=2.7)
ax.set_ylim(0,.8);ax.set_yticks([0,.2,.4,.6,.8]);ax.set_title('Enstrofija Z',loc='left',weight='bold',fontsize=12,color='#17528c')
ax.text(T+.08,.69,'t = 1,21257',color='#12614d')
ax.text(5.47,.15,'Z(T) ≈ 0,03315',ha='right',color='#17528c')
bx.plot(x,data('nuJ'),color='#17528c',lw=2.5,label='Viskozni gubitak νJ')
bx.plot(x,data('P'),color='#bb500a',lw=2.6,label='Proizvodnja P')
bx.set_ylim(-.009,.46);bx.set_yticks([0,.1,.2,.3,.4]);bx.set_xticks([0,1,2,3,4,5,50/9],['0','1','2','3','4','5','50/9'])
bx.set_title('Doprinosi promjeni enstrofije',loc='left',weight='bold',fontsize=12,color='#142e46')
bx.legend(frameon=False,loc='upper right');bx.set_xlabel('Vrijeme t',labelpad=7)
fig.savefig(root/'H12.svg',metadata={'Date':None})
fig.savefig('/tmp/h12check.png',dpi=92)
