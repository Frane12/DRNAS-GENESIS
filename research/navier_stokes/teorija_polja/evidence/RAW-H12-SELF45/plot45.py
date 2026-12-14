"""Reproduce the two controlled comparisons from the audited output."""
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from fractions import Fraction as F
from pathlib import Path
import json
root=Path(__file__).resolve().parent
r=json.loads((root/'results.json').read_text())
d=r['cases'];s=r['self_at_43']
blue='#275e9a';green='#00725b';gray='#455d71';dark='#142e46';amber='#ab5019'
plt.rcParams.update({'font.size':11,'font.family':'DejaVu Sans','svg.fonttype':'none','svg.hashsalt':'h12-45',
                     'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False})
fig,(ax,bx)=plt.subplots(1,2,figsize=(11.5,5.45),gridspec_kw={'width_ratios':[1.18,1]})
fig.subplots_adjust(left=.081,right=.96,top=.72,bottom=.22,wspace=.31)
fig.text(.032,.907,'H12   /   Raniji početak i nova ograda samointerakcije',fontsize=19,weight='bold',color=dark)
fig.text(.032,.837,'Isti početni podatak, istih 3 200 modova nakon aktivacije i 16 podkoraka po ćeliji. Lijevo je prikazan završni dio intervala.',color=gray,fontsize=10.4)
for a in (ax,bx):
    a.grid(axis='y',color='#8298a7',alpha=.23)
    a.spines['bottom'].set_color('#c5d0d5')
    a.tick_params(length=0,pad=7,colors=gray)
    a.set_axisbelow(True)
    a.yaxis.set_major_formatter(FuncFormatter(lambda t,p:f'{t:g}'.replace('.',',')))
ax.set_title('Trajanje strogog pada enstrofije',loc='left',fontsize=13,color=dark,weight='bold',pad=13)
for y,l,c,m in [(.968,'Od 1. ćelije',green,'o'),(.895,'Od 21. ćelije',blue,'s')]:
    ax.plot(.04,y,color=c,marker=m,transform=ax.transAxes,clip_on=False)
    ax.text(.085,y,l,transform=ax.transAxes,color=c,va='center',weight='bold',fontsize=10)
for k,c,marker in [('late',blue,'s'),('early',green,'o')]:
    vals=[float(F(d[k+str(i)]['negative'])) for i in range(2)]
    ax.plot([0,1],vals,lw=2.7,color=c,marker=marker,ms=8)
    for i,v in enumerate(vals):
        ax.text(i,v+(.22 if k=='early' else -.47),f'{v:.4f}'.rstrip('0').replace('.',','),color=c,ha='center',weight='bold',fontsize=11)
ax.set_xticks([0,1],['LAP44','SELF45']);ax.set_xlim(-.27,1.27)
ax.set_ylim(42,47.9);ax.set_yticks(range(42,48));ax.set_ylabel('Broj ćelija',color=gray,labelpad=9)
bx.set_title('Doprinos samointerakcije u 43. ćeliji',loc='left',fontsize=12.4,color=dark,weight='bold',pad=13)
colors=[gray,amber,green]
ys=[float(F(s[k])) for k in ('old','same_input','propagated_cost')]
bx.bar(range(3),ys,color=colors,width=.56)
bx.set_xticks(range(3),['LAP44','SELF45 uz\nisti ulaz','SELF45 od\npočetka'])
bx.set_yticks([0,.02,.04,.06,.08,.10]);bx.set_ylim(0,.106)
for i,v in enumerate(ys):
    bx.text(i,v+.0035,f'{v:.5f}'.replace('.',','),ha='center',color=colors[i],weight='bold')
fig.text(.032,.046,'Desno su sva tri računa na zadnjem dijelu 43. ćelije uz aktivaciju modova od 21. ćelije. Visina je doprinos gornjoj ogradi za Z′.',color=gray,fontsize=10)
fig.savefig(root/'H12-45.svg',metadata={'Date':None})
