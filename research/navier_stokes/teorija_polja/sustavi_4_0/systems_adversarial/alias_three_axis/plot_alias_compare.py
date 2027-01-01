import os,json,sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(sys.argv[1] if len(sys.argv)>1 else '.')
load=lambda f:json.loads((root/'results'/f).read_text())
plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold','figure.facecolor':'white','axes.grid':True,'grid.alpha':.22})
blue='#187994';green='#008877';red='#bd482d';violet='#66438f';gray='#69788c'
fig,axs=plt.subplots(2,2,figsize=(12,8.5),layout='constrained');fig.get_layout_engine().set(rect=(0,.06,1,.94))
fig.suptitle("DRNAS | Kad puca numerika, a ne fluid",fontsize=19,fontweight='bold',color='#17354b')
curves=[('beltrami_N13_adv.json','Adv. bez dealiasinga',red,'-'),('beltrami_N13_adv_dt.0025.json','Četvrtina dt',violet,'--'),('beltrami_N13_rot.json','Rotacijski, ista mreža',green,'-'),('beltrami_N19_adv.json','Adv. s dealiasingom',blue,':')]
for file,label,col,style in curves:
 r=load(file)['rows'];t=[x['t'] for x in r];E=[x['Eratio'] for x in r];axs[0,0].plot(t,E,style,color=col,label=label,lw=2)
axs[0,0].set(title='A · Točno glatko Beltramijevo polje',xlabel='t',ylabel='E/E₀',xlim=(0,2),ylim=(.7,10.8))
axs[0,0].annotate('Lažni bijeg energije\nt ≈ 0,53',(.53,10.2),xytext=(.77,7.8),arrowprops=dict(arrowstyle='->',color=red),color=red,fontweight='bold');axs[0,0].legend(frameon=False,fontsize=9,loc='lower right')
for file,label,col,style in [('beltrami_N13_skew.json','Skew, bez dealiasinga',violet,'-'),('beltrami_N13_rot.json','Rotacijski, ista mreža',green,'-'),('beltrami_N19_adv.json','Adv. s dealiasingom',blue,'--')]:
 r=load(file)['rows'];t=[x['t'] for x in r];err=[max(x['relative_exact_error'],1e-17) for x in r];axs[0,1].semilogy(t,err,style,color=col,label=label,lw=2)
axs[0,1].set(title='B · Pogreška stanja čak i uz očuvanu energiju',xlabel='t',ylabel='Relativna L² pogreška',xlim=(0,2),ylim=(1e-17,10));axs[0,1].legend(frameon=False,fontsize=9,loc='center right')
p=load('adversary_pair_K31.json')['rows']
t=[x['t'] for x in p];z=[x['rot']['Zratio'] for x in p];axs[1,0].plot(t,z,'o-',color=green,label='Puna, pravilna 96³ (obje forme)',lw=2)
ref=load('adversary_reference_128.json')['rows'];axs[1,0].plot([x['t'] for x in ref],[x['Z']/ref[0]['Z'] for x in ref],':',color='#17354b',label='Fina prethodna 128³',lw=2)
for form,col in [('adv',red),('rot',blue),('skew',violet)]:
 r=load(f'adversary_alias_K31_{form}.json')['rows'];t=[x['t'] for x in r];z=[x['Zratio'] for x in r];axs[1,0].plot(t,z,'--',color=col,label=form+' bez dealiasinga')
axs[1,0].set(title='C · Stvarno nelinearno K16 polje, isti modovi K=31',xlabel='t',ylabel='Z/Z₀');axs[1,0].legend(frameon=False,fontsize=9,loc='upper left')
r=load('alias_exact_audit.json');a=r['alias_mode_exact'];v=np.array([p[1] for p in a['measured']])
bars=axs[1,1].bar(['x','y','z'],v,color=[red,blue,green],width=.58)
for b,vv in zip(bars,v):axs[1,1].text(b.get_x()+b.get_width()/2,vv-.016,f'{vv:.4f}',ha='center',va='top',fontweight='bold')
axs[1,1].axhline(0,color=gray,lw=.8);axs[1,1].set(title='D · Izmišljeno ubrzanje u modu (−1, 6, 6)',ylabel='Imaginarni Fourierov koeficijent',ylim=(-.64,.08))
axs[1,1].text(.03,.94,'Pravi mod (12, 6, 6) pogrešno se preslika.',transform=axs[1,1].transAxes,va='top',color=gray,fontsize=10)
fig.text(.5,.015,'Ista puna 3DNS jednadžba. Nema fizičkog blow-upa u egzaktnom Beltramijevom primjeru. Kriva kvadratura ne znači singularnost.',ha='center',fontsize=9,color=gray)
fig.savefig(root/'DRNAS_pucanje_numerike.png',dpi=180,bbox_inches='tight',pad_inches=.2)
