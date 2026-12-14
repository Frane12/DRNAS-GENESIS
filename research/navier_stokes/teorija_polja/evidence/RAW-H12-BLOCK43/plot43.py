"""Plot the accumulated gradient bound and the sign test for the last subinterval."""
from pathlib import Path
import json
from fractions import Fraction as F
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
root=Path(__file__).resolve().parent
info=json.loads((root/'results.json').read_text())['results']
res=json.loads((root/'refinement.json').read_text())
navy='#142e46';gray='#455d71';mint='#06775f';gold='#AD4C11'
plt.rcParams.update({'font.size':11,'svg.fonttype':'none','font.family':'DejaVu Sans','svg.hashsalt':'h12-43',
                     'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False})
fig,(ax,bx)=plt.subplots(1,2,figsize=(11.9,5.25),gridspec_kw={'width_ratios':[1.18,1]})
fig.subplots_adjust(left=.077,right=.965,top=.715,bottom=.22,wspace=.31)
fig.text(.032,.907,'H12   /   Što je omogućilo provjeru do kraja 43. ćelije',fontsize=19,weight='bold',color=navy)
fig.text(.032,.836,'Lijevo je promijenjen izbor modova reference. Desno je dodatno sužena ograda deformacije i profinjen vremenski korak.',color=gray,fontsize=10.4)
for a in (ax,bx):
    a.grid(axis='y',color='#8298a7',alpha=.23)
    a.spines['bottom'].set_color('#c5d0d5')
    a.tick_params(length=0,pad=7,colors=gray)
    a.set_axisbelow(True)
    a.yaxis.set_major_formatter(FuncFormatter(lambda t,p:f'{t:g}'.replace('.',',')))
ax.set_title('Ograda gradijenta pogreške b',loc='left',fontsize=13,color=navy,weight='bold',pad=12)
x=[20,24,28,32,36]
ax.set_xticks(x);ax.set_ylim(0,.107);ax.set_yticks([0,.025,.05,.075,.1])
for k,color,name,mark in [('base',gray,'1 920  ·  početna','o'),('early','#2a67b0','2 560  ·  od početka','^'),('deep',mint,'3 200  ·  od 21. ćelije','s')]:
    y=[float(F(info[k]['b'][str(j)])) for j in x]
    ax.plot(x,y,marker=mark,color=color,lw=2.2,label=name,markersize=5)
ax.legend(frameon=False,loc='upper left',labelcolor='linecolor',fontsize=10)
ax.set_xlabel('Kraj ćelije',color=gray,labelpad=9)
bx.set_title('Gornja ograda za Z′ na zadnjem dijelu',loc='left',fontsize=12.3,color=navy,weight='bold',pad=12)
xx=list(range(len(res)));yy=[float(F(r['worst']['hi']))*1000 for r in res]
assert all(F(r['worst']['end'])==43 for r in res)
bx.axhline(0,color=navy,lw=1)
cl=[gold if v>=0 else mint for v in yy]
bx.bar(xx,yy,width=.57,color=cl)
for i,v in enumerate(yy):
    bx.text(i,v+(.36 if v>=0 else -.36),f'{v:+.3f}'.replace('.',','),ha='center',va='bottom' if v>=0 else 'top',fontsize=10,color=cl[i],weight='bold')
bx.set_xticks(xx,[str(x['parts_per_cell']) for x in res]);bx.set_yticks([-2,0,2,4,6,8,10]);bx.set_ylim(-3.3,11)
bx.set_xlabel('Podjela svake od ćelija 41–43',color=gray,labelpad=9)
bx.text(.97,.90,'vrijednosti × 10⁻³',color=gray,transform=bx.transAxes,ha='right',fontsize=10)
fig.text(.032,.032,'Svaka negativna ograda potvrđuje pad na pripadnom dijelu. Pozitivna ograda ostavlja predznak otvoren.',color=gray,fontsize=10)
fig.savefig(root/'H12-43.svg',metadata={'Date':None})
