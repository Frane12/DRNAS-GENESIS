"""Reproducible plot from DNS JSON records, not an interpolated simulation."""
import json,sys,numpy as np
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(sys.argv[1] if len(sys.argv)>1 else '.')
load=lambda name:json.loads((root/'fine'/name).read_text())
plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold','figure.facecolor':'white','axes.grid':True,'grid.alpha':.22})
blue='#187994';green='#008877';red='#bd482d';violet='#66438f';gray='#69788c'
fig,axs=plt.subplots(2,2,figsize=(12,8.5),layout='constrained')
fig.get_layout_engine().set(rect=(0,.06,1,.94))
fig.suptitle("DRNAS | Najteži troosni protivnici",fontsize=19,fontweight='bold',color='#17354b')
d=json.load(open(root/'ic'/'optimization.json'));r=next(x for x in d if x['seed']==9)
labels=['Slučajno','K5','K8','K12','K16'];values=[r['P_initial'],r['P']]
for s in ('freeK8','freeK12','freeK16'):
 m=json.loads(str(np.load(root/'ic'/f'{s}.npz')['meta']));values.append(m['P'])
bars=axs[0,0].bar(labels,values,color=[gray,blue,blue,blue,violet])
for b,v in zip(bars,values):axs[0,0].text(b.get_x()+b.get_width()/2,v+2,f'{v:.2f}',ha='center',fontsize=10,fontweight='bold')
axs[0,0].set(title='A · Početna proizvodnja P pri istom E i Z',ylabel='P',ylim=(0,103))
axs[0,0].text(.03,.94,'E = 0,5   •   Z₀ = 4,89256',transform=axs[0,0].transAxes,va='top',color=gray,fontsize=10)
series=[('random09_N64.json','Slučajno, ν=10⁻⁵',gray,'--'),('freeK8_N96.json','K8, 96³',blue,'-'),('freeK12_N96.json','K12, 96³',green,'-'),('freeK16_N128.json','K16, 128³',violet,'-'),('freeK16_visc01_N64.json','K16, ν=0,1',red,'--')]
for name,label,col,style in series:
 d=load(name);r=d['rows'];t=np.array([v['t'] for v in r]);z=np.array([v['Z'] for v in r])/r[0]['Z']
 axs[0,1].plot(t,z,style,color=col,label=label)
 if d.get('termination')=='spectral edge warning':axs[0,1].scatter(t[-1],z[-1],facecolors='none',edgecolors=col,s=42,linewidths=1.5)
axs[0,1].axhline(2,color=gray,lw=.8,ls=':');axs[0,1].axhline(4,color=gray,lw=.8,ls=':')
axs[0,1].set(title='B · Puna evolucija do spektralnog upozorenja',xlabel='t',ylabel='Z/Z₀',xlim=(0,.30));axs[0,1].legend(frameon=False,fontsize=9,loc='upper left')
r=load('freeK16_N96half_pressure.json')['rows']
if (root/'fine/freeK16_N128_pressure.json').exists():
 r128=load('freeK16_N128_pressure.json')['rows']
 if any(abs(x['t']-.04)<1e-8 and 'dp_pressure' in x for x in r128):r=r128
samples=[next(x for x in r if abs(x['t']-t)<1e-8 and 'dp_pressure' in x) for t in (0,.04)]
mat=np.array([x['dp_pressure'] for x in samples]);diag=np.trace(mat,axis1=-2,axis2=-1);total=mat.sum((1,2));mix=total-diag
x=np.arange(2);width=.24
for i,(vals,label,col) in enumerate([(diag,'Dijagonalni',red),(mix,'Mješoviti',green),(total,'Puni zbroj',blue)]):
 axs[1,0].bar(x+(i-1)*width,vals/1000,width,color=col,label=label)
axs[1,0].set_xticks(x,['t = 0','t = 0,04']);axs[1,0].axhline(0,color=gray,lw=.8);axs[1,0].set(title='C · K16: isti tlak, suprotni članovi',ylabel='DₜP, tlačni dio × 10⁻³');axs[1,0].legend(frameon=False,fontsize=9)
for name,style in [('packet_box1.json','-'),('packet_box2.json','--'),('packet_box1_N96.json',':')]:
 d=load(name);r=d['rows'];t=[x['t'] for x in r]
 globp=np.array([x['P'] for x in r])/r[0]['P'];loc=np.array([x['marker_P'] for x in r])/r[0]['marker_P']
 axs[1,1].plot(t,globp,style,color=green,label='Cijeli paket' if style=='-' else None)
 axs[1,1].plot(t,loc,style,color=red,label='Ista čestica' if style=='-' else None)
axs[1,1].axhline(0,color=gray,lw=.8);axs[1,1].set(title='D · Kompaktni paket: lokalno i globalno',xlabel='t',ylabel='P/P₀');axs[1,1].legend(frameon=False,fontsize=9)
axs[1,1].text(.03,.96,'Dvije kutije + točkasta: gušća mreža',transform=axs[1,1].transAxes,va='top',color=gray,fontsize=9)
fig.text(.5,.015,'Periodički DNS; prazni kružić = upozorenje spektralnog ruba, NE singularnost. Kompaktni paket: aproksimacija ℝ³.',ha='center',fontsize=9,color=gray)
fig.savefig(root/'DRNAS_najtezi_troosni_NS.png',dpi=180,bbox_inches='tight',pad_inches=.2)
