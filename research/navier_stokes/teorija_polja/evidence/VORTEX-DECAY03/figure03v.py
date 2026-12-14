"""Visual comparison of a level set volume and a pointwise peak on two separated intervals."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'svg.fonttype':'none','font.family':'DejaVu Sans','svg.hashsalt':'decay03','axes.spines.top':False,'axes.spines.right':False})
a=json.loads(Path('layers-256.json').read_text())
t=np.array([r['t']for r in a['rows']])
p=np.array([r['peak'] for r in a['rows']])
v=np.array([r['V'][a['H'].index(20.)] for r in a['rows']])*100
ink='#102f44';mid='#466174'; teal='#00796b';blue='#3752b0';orange='#ad4522'
fig=plt.figure(figsize=(10.5,8.35),facecolor='white')
fig.text(.087,.937,'Gotovo jednaki vrhovi, različiti volumeni',color=ink,weight='bold',size=20)
fig.text(.087,.889,'Periodički 3D pokus    /    fizički rez kao na 256³    /    ν = 0,01    /    prag vrtložnosti 20',size=11,color=mid)
def axes(box,title,tx,ty,ylim):
    ax=fig.add_axes(box)
    ax.set_xlim(tx[0],tx[-1]);ax.set_xticks(tx,labels=[f'{i:.1f}'.replace('.',',') for i in tx])
    ax.tick_params(length=0,pad=7,labelcolor=mid)
    for sp in ax.spines.values():sp.set_color('#c5d2d7')
    ax.grid(axis='y',color='#dfe6eb',lw=.8)
    ax.set_axisbelow(True)
    ax.set_title(title,loc='left',size=12.8,pad=12,color=ink,weight='bold')
    ax.set_ylim(*ylim);ax.set_yticks(ty,labels=[str(i).replace('.',',')for i in ty])
    return ax
a=axes([.087,.563,.851,.235],'Najveća vrtložnost u polju',np.arange(9)/10,[16,18,20,22],[15.4,23.1])
a.plot(t,p,color=ink,lw=2.2)
a.axhline(20,color='#9c673a',ls='--',lw=1.1)
for l,r,c in [(0,.5,blue),(.5,.8,teal)]:
    sel=(t>=l)&(t<=r)&(p>=20)
    a.fill_between(t,20,p,where=sel,interpolate=True,color=c,alpha=.16)
for x,y,c in [(.4,20.3841,blue),(.64,20.3732,teal)]:
    a.scatter([x],[y],s=35,color=c,zorder=3)
    a.text(x-.012,y+.63,f'{y:.3f}'.replace('.',','),color=c,weight='bold',size=11,ha='left')
a.text(.799,20.23,'Prag 20',ha='right',size=10,color='#8d5023')
fig.text(.087,.468,'Udio volumena iznad praga (%)',color=ink,weight='bold',size=13)
fig.text(.46,.468,'Desni graf ima 100 puta finiju okomitu skalu.',color=orange,size=11,weight='bold')
for i,(l,r,name,color,scale) in enumerate([(0,.5,'Prvi nalet',blue,1),(.5,.8,'Drugi nalet',teal,100)]):
    z=axes([.087+.467*i,.177,.382,.206],name,np.linspace(l,r,6-2*i),[0]+[round(y/scale,3)for y in [1,2,3,4,5]],(0,5.45/scale))
    take=(t>=l)&(t<=r);T=t[take];V=v[take];im=V.argmax()
    z.fill_between(T,0,V,color=color,alpha=.16)
    z.plot(T,V,color=color,lw=2.3);z.set_xlabel('Vrijeme t',labelpad=7,color=mid)
    z.text(T[im],V[im]+.25/scale,('4,740 %','0,0424 %')[i],color=color,ha='center',weight='bold',size=11)
fig.text(.087,.068,'Pri t = 0,40 i t = 0,64 vrh se razlikuje za samo 0,054 %. Volumen iznad 20 je 24,65 puta veći u 0,40.',size=10.6,color=ink)
fig.text(.087,.026,'Pri usporedbi cijelih naleta integral tog volumena kroz vrijeme veći je 230,45 puta u prvom naletu.',size=10.6,color=ink)
fig.savefig('DECAY03.svg',metadata={'Date':None})
fig.savefig('preview03v.png',dpi=97)
