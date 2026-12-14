"""Two separate tests on the same field. SVG with selectable text."""
import json,sys
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
mpl.rcParams.update({'font.family':'DejaVu Sans','svg.fonttype':'none','svg.hashsalt':'05',
                 'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,
                 'text.color':'#142d42','xtick.color':'#374d60','ytick.color':'#374d60','axes.labelcolor':'#253c51',
                 'font.size':10.5})
def get(p,k):
    d=json.loads(Path(p).read_text())['rows'];rows=[r for r in d if .5999<=r['t']<=.7601]
    return np.array([r['t'] for r in rows]),lambda key:np.array([r['k'][k][key] for r in rows])
fig,(top,bot)=plt.subplots(2,1,figsize=(10,7.3),sharex=True)
fig.subplots_adjust(left=.105,right=.957,top=.798,bottom=.15,hspace=.6)
fig.text(.065,.934,'Zašto se drugi nalet gasi?',weight='bold',size=21)
fig.text(.066,.89,'Isto periodičko polje promatramo s dva različita praga vrtložnosti.',size=11)
t,a=get('signed05-256-1.json','20')
x,b=get('moving05-256-2.json','16')
teal='#00786f';red='#bd481e';gray='#455f79'
top.set_title('1     Uz stalni prag 20 viskoznost sustiže rastezanje',loc='left',size=12,weight='bold',pad=12)
top.plot(t,a('P')*1000,lw=2.5,color=teal,label='Rastezanje')
top.plot(t,(a('Ldir')+a('Ledge'))*1000,lw=2.25,color=red,ls=(0,(4,2)),label='Viskozni gubitak')
top.set_ylim(-.03,2.65);top.set_ylabel('Doprinos stopi  (× 10⁻³)')
top.legend(frameon=False,loc='upper left',fontsize=10)
top.axvline(.68,lw=1,ls=':',color=gray)
top.text(.683,2.4,'t = 0,68',size=10,color=gray)
bot.set_title('2     Uz rastući prag treba izdvojiti učinak njegova pomaka',loc='left',size=12,weight='bold',pad=12)
bot.axvspan(.66,.68,facecolor='#f6e8cd',zorder=-2)
bot.axhline(0,color='#8698ac',lw=1)
bot.plot(x,b('signed'),color=teal,lw=2.1,marker='o',ms=3.7,label='Samo dinamika fluida')
bot.plot(x,b('full'),color=red,lw=2.1,marker='o',ms=3.7,label='Zajedno s pomakom praga')
bot.set_ylim(-.075,.075);bot.set_yticks([-.06,-.03,0,.03,.06])
bot.set_ylabel('Stopa promjene')
bot.legend(frameon=False,loc='upper right',fontsize=10)
bot.set_xlabel('Vrijeme u simulaciji',labelpad=9)
for ax in [top,bot]:
    ax.set_xlim(.6,.76);ax.tick_params(length=0,pad=7);ax.set_axisbelow(True)
    ax.grid(axis='y',color='#d9e3ea',lw=.8)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v,p:('%g'%v).replace('.',',').replace('-','−')))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v,p:('%.2f'%v).replace('.',',')))
bot.set_xticks(np.arange(60,77,2)/100)
fig.text(.065,.025,'DRNAS   /   VORTEX-DECAY05       •       U osjenčanom intervalu pomicanje praga mijenja predznak izmjerene stope.',size=9.6,color=gray)
fig.savefig('DECAY05.svg',metadata={'Date':None})
if '--preview' in sys.argv:fig.savefig('preview05.png',dpi=107)
