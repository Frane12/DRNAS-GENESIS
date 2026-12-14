"""Generate the figure from results.json and sensitivity.json."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import json
from fractions import Fraction
root=Path(__file__).parent
d=json.loads((root/'results.json').read_text())['results']
s=json.loads((root/'sensitivity.json').read_text())['blocks']
def hr(x,k=2):return f'{x:.{k}f}'.replace('.',',')
plt.rcParams.update({'font.size':11,'svg.fonttype':'none','font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False})
fig,(a,b)=plt.subplots(2,1,figsize=(10,7.5))
fig.subplots_adjust(left=.215,right=.94,top=.81,bottom=.11,hspace=.79)
navy='#16334b';teal='#087568';blue='#306598'
fig.text(.04,.934,'H12  /  Koliko dugo enstrofija pada prema ogradi',fontsize=20,weight='bold',color=navy)
fig.text(.04,.882,'Sve reference imaju 1 920 modova i isti vremenski korak. Puni prozor ima 128 ćelija.',color='#334e60')
names=['Polazište CORE40','Novi izbor modova','Dodane faze','Dodana lokalizacija','Dodana ograda brzine']
vals=[d[k]['negative'] for k in ('41-r16-gram','41-r24-gram','41-r24-phase','42-r24-phase')]
vals.append(float(Fraction(json.loads((root/'slope.json').read_text())['42-r24-phase']['negative_cells'])))
a.barh(range(5),vals,color=['#70879a',blue,blue,blue,teal],height=.57)
for i,x in enumerate(vals):a.text(x+.45,i,hr(x),va='center',color=navy,weight='bold')
a.set_yticks(range(5),names);a.invert_yaxis();a.set_xlim(0,40)
a.set_title('Broj uzastopnih ćelija sa strogom ogradom Z′ < 0',loc='left',pad=10,fontsize=12,weight='bold',color=navy)
vals=[100*x['reduction'] for x in s]
b.bar(range(6),vals,color=[blue]*5+[teal],width=.65)
b.set_xticks(range(6),[f"{x['first']}–{x['last']}" for x in s])
b.set_ylim(0,28);b.set_yticks(range(0,26,5));b.yaxis.set_major_formatter(FuncFormatter(lambda x,i:f'{x:g} %'))
for i,x in enumerate(vals):b.text(i,x+.8,hr(x)+' %',ha='center',color=navy,weight='bold')
b.set_title('Pad ograde pogreške na kraju 24. ćelije u testu osjetljivosti',loc='left',pad=22,fontsize=12,weight='bold',color=navy)
b.text(0,1.04,'U svakom stupcu hipotetski je prepolovljen rezidual samo u označenim ćelijama.',transform=b.transAxes,fontsize=10,color='#334e60')
b.set_xlabel('Skupina ćelija',labelpad=9)
for ax in (a,b):
    ax.spines['bottom'].set_color('#c5d0d5')
    ax.tick_params(length=0,pad=7,colors='#405469')
    ax.set_axisbelow(True)
    ax.grid(axis='x' if ax is a else 'y',color='#8298a7',alpha=.25)
fig.savefig(root/'H12-41-42.svg',metadata={'Date':None})
