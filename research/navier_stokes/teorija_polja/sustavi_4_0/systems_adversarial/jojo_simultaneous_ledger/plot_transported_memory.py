"""Generate the figure from completed/partially checkpointed replay JSONs."""
import json,sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold','figure.facecolor':'white','axes.grid':True,'grid.alpha':.22})
root=Path(sys.argv[1] if len(sys.argv)>1 else '.')
load=lambda s:json.loads((root/s).read_text())['rows']
blue='#16758a';green='#008878';red='#bd482d';gray='#69788c'
fig,axs=plt.subplots(2,2,figsize=(12,8.5),layout='constrained')
fig.get_layout_engine().set(rect=(0,.055,1,.945));fig.suptitle("DRNAS | Tlak mijenja rast i zakret na istoj putanji",fontsize=18,fontweight='bold',color='#17354b')
for name,col,style in [('tor36.json',gray,'--'),('tor42.json',blue,'-')]:
 r=load(name);t=np.array([v['t'] for v in r]);p=np.array([v['P'] for v in r]);mask=t>=4.68-1e-8
 axs[0,0].plot(t[mask],p[mask],style,color=col,label='36×384×36' if '--'==style else '42×448×42')
axs[0,0].axhline(0,color='#9aa8b2',lw=.8);axs[0,0].axvspan(6.4,7,color='#e7d0b1',alpha=.4)
axs[0,0].set(title='A · Proizvodnja P iste čestice',xlabel='t',ylabel='P');axs[0,0].legend(frameon=False)
for name,style in [('tor36.json','--'),('tor42.json','-')]:
 r=load(name);t=np.array([v['t'] for v in r]);a=np.array([v['scores'] for v in r]);mask=(t>=4.68-1e-8)&(t<=7+1e-8)
 for i,(label,col) in enumerate([('tlak',blue),('viskoznost',red),('projekcija',gray)]):
  axs[0,1].plot(t[mask],a[mask,i],style,color=col,label=label if style=='-' else None)
axs[0,1].axhline(0,color='#9aa8b2',lw=.8);axs[0,1].axvspan(6.4,7,color='#e7d0b1',alpha=.4)
axs[0,1].set(title='B · Doprinos Dₜ|J|² (prije drugog povrata)',xlabel='t',ylabel='Potpisani iznos');axs[0,1].legend(frameon=False)
r=next(x for x in load('n24m2.json') if abs(x['t']-4.68)<1e-8)
old=r['zone'][0]*1e3;total=r['zone'][4]*1e3;vals=[old,total-old,total]
bars=axs[1,0].bar(['Vlastiti stari\nkanal','Sve ostalo\niz okoline','Ukupno\nokolina'],vals,color=[red,green,blue],width=.62)
axs[1,0].axhline(0,color='#9aa8b2',lw=.8)
for b,v in zip(bars,vals):axs[1,0].text(b.get_x()+b.get_width()/2,v+(.1 if v>0 else -.1),f'{v:+.3f}',ha='center',va='bottom' if v>0 else 'top',fontweight='bold')
axs[1,0].set(title='C · Preneseni zapis, prvi povrat t=4,68',ylabel='Zonski doprinos DₜP × 10³',ylim=(-1.5,4.7))
axs[1,0].text(.03,.99,'24×256×24, dvostruki cutoff',transform=axs[1,0].transAxes,fontsize=9,va='top',color=gray)
r=load('n12m2norm.json');t=np.array([v['t'] for v in r]);o=np.array([v['old_norm'] for v in r]);i=np.argmin(abs(t-4.68));mask=t>=4.68-1e-8
axs[1,1].plot(t[mask],100*o[mask]/o[i],color=green,lw=2.2);axs[1,1].scatter([t[-1]],[100*o[-1]/o[i]],color=green);axs[1,1].annotate(f'{100*o[-1]/o[i]:.1f}%',(t[-1],100*o[-1]/o[i]),xytext=(-42,15),textcoords='offset points',fontweight='bold')
axs[1,1].set(title='D · Stari zapis nakon prekida izvora',xlabel='t',ylabel='½ ‖h_stari‖² / početna vrijednost (%)',ylim=(0,110))
axs[1,1].text(.03,.88,'12×128×12, gruba dijagnostika (REFINE)',transform=axs[1,1].transAxes,fontsize=9,va='top',color=gray)
fig.text(.5,.012,'Periodički DNS. A–B ista materijalna čestica; C pokretna zona; D pasivna norma (nije energija fluida). Drugi povrat REFINE.',ha='center',fontsize=9,color=gray)
fig.savefig(root/'DRNAS_prenesena_memorija.png',dpi=180,bbox_inches='tight',pad_inches=.2)
