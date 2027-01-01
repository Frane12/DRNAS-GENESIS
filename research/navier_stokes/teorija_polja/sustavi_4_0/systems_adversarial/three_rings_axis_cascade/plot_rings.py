import os,json,sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(sys.argv[1] if len(sys.argv)>1 else '.')
load=lambda f:json.loads((root/f).read_text())
d=load('n80.json');r=d['rows'];p=load('particles64.json')['rows'];C=load('sectors80.json');c=C['rows']
plt.rcParams.update({'font.size':10.5,'axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold','figure.facecolor':'white','axes.grid':True,'grid.alpha':.22})
blue='#187994';green='#008877';red='#bd482d';violet='#66438f';gray='#69788c'
fig=plt.figure(figsize=(12,8.5),layout='constrained');fig.get_layout_engine().set(rect=(0,.06,1,.94));fig.suptitle("DRNAS | Tri kosa prstena i energija sitnih skala",fontsize=18,fontweight='bold',color='#17354b')
a=fig.add_subplot(2,2,1,projection='3d');b=fig.add_subplot(2,2,2);cax=fig.add_subplot(2,2,3);qax=fig.add_subplot(2,2,4)
meta=d['meta'];theta,phi=np.meshgrid(np.linspace(0,2*np.pi,45),np.linspace(0,2*np.pi,15),indexing='ij')
for i,col in enumerate((blue,red,green)):
 cen=np.array(meta['centers'][i]);n=np.array(meta['normals'][i]);e=np.cross(n,[0,0,1.]);e/=np.linalg.norm(e);f=np.cross(n,e)
 tor=cen[:,None,None]+(e[:,None,None]*np.cos(theta)+f[:,None,None]*np.sin(theta))*(meta['radius']+.11*np.cos(phi))+n[:,None,None]*(.11*np.sin(phi))
 a.plot_surface(*tor,color=col,alpha=.55,linewidth=0,shade=True)
 ctr=np.array([v['metrics'][-1]['centroid'][i] for v in p]);a.plot(*ctr.T,'o-',color=col,lw=2,ms=3,label=f'Prsten {i+1}')
 a.quiver(*cen,*n,length=.45,color=col,arrow_length_ratio=.18)
a.set(xlabel='x',ylabel='y',zlabel='z',title='A · Početni prsteni i put materijalnih središta');a.set_box_aspect((1,1,.65));a.view_init(22,-55);a.legend(frameon=False,fontsize=8,loc='upper left')
t=np.array([v['t'] for v in r]);Et=np.array([v['E'] for v in r]);eh=np.array([np.trace(np.array(v['shell_E'])[4:].sum(0)) for v in r])
b.plot(t,Et/Et[0],color=gray,lw=2,label='Ukupna energija');b.plot(t,eh/eh[0],color=green,lw=2,label='Energija |k|≥8');b.axvspan(.6,1.2,color='#d9efdf',alpha=.5)
b.set(title='B · Sitne skale rastu dok ukupna energija pada',xlabel='t',ylabel='E / vlastiti E₀');b.legend(frameon=False,fontsize=9)
F=np.array([np.array(v['shell_transfer']['adv'])[4:,:4].sum((0,1)) for v in r]);ev=np.linalg.eigvalsh(F)
for j,col in enumerate((red,blue,green)):cax.plot(t,ev[:,j]*1000,color=col,lw=2,label=f'Vlastiti smjer {j+1}')
cax.plot(t,np.trace(F,axis1=-2,axis2=-1)*1000,color=gray,ls='--',label='Trag (ukupno)');cax.axhline(0,color=gray,lw=.9);cax.axvspan(.6,1.2,color='#d9efdf',alpha=.5)
cax.set(title='C · Advektivni dotok |k|≥8, sva tri smjera',xlabel='t',ylabel='Potpisani flux ×10³');cax.legend(frameon=False,fontsize=9,ncol=2)
x=next(v for v in c if abs(v['t']-.6)<1e-8);y=next(v for v in c if abs(v['t']-1.2)<1e-8);I=np.array(y['sector_integrals'])-np.array(x['sector_integrals']);v=np.trace(I[:,1,1:],axis1=-2,axis2=-1)*1e3
xx=np.arange(7);ww=.24
for i,(vals,label,col) in enumerate([(v[0],'Dotok',green),(v[2],'Viskoznost',red),(v.sum(0),'Neto',blue)]):qax.bar(xx+(i-1)*ww,vals,ww,color=col,label=label)
qax.set_xticks(xx,C['sector_names'][1:]);qax.axhline(0,color=gray,lw=.8);qax.set(title='D · Sektori po prostornim osima (κ=8, .6→1.2)',ylabel='Integral ×10³');qax.legend(frameon=False,fontsize=9)
fig.text(.5,.015,'Periodički DNS 80³ + pozitivne materijalne oznake 64³. Središta nisu puni deformirani prsteni. Kasni dijelovi REFINE.',ha='center',fontsize=9,color=gray)
fig.savefig(root/'DRNAS_tri_prstena_energija.png',dpi=180,bbox_inches='tight',pad_inches=.2)
# Separate 8×8 signed donor map and normalized cost.
fig,axs=plt.subplots(1,2,figsize=(11,4.7),layout='constrained');fig.get_layout_engine().set(rect=(0,.07,1,.93));fig.suptitle('DRNAS | Prostorni prijenos i cijena preraspodjele',fontsize=16,fontweight='bold')
T=np.trace(np.array(y['sector_donor_map_k8']),axis1=-2,axis2=-1)*1e3
im=axs[0].imshow(T,cmap='RdBu',vmin=-max(abs(T).ravel()),vmax=max(abs(T).ravel()))
axs[0].set_xticks(range(8),C['sector_names'],rotation=30);axs[0].set_yticks(range(8),C['sector_names']);axs[0].set(title='A · Tko kome daje energiju? t=1,2, κ=8',xlabel='Davatelj',ylabel='Primatelj')
for i in range(8):
 for j in range(8):
  axs[0].text(j,i,f'{T[i,j]:+.2f}',ha='center',va='center',fontsize=7,color='white' if abs(T[i,j])>.55*abs(T).max() else 'black')
fig.colorbar(im,ax=axs[0],label='flux ×10³',shrink=.8)
cost=load('sector_cost.json')
for name,col,sty in [('sectors64.json',gray,'--'),('sectors80.json',blue,'-')]:
 rr=cost[name]['rows'];t=[z['t'] for z in rr];z=[z['costs'][1] for z in rr];axs[1].plot(t,[np.sqrt(a['K_sector']) for a in z],sty,color=col,label=('64³' if sty=='--' else '80³')+' samo sektori');axs[1].plot(t,[np.sqrt(a['K_sector_component']) for a in z],sty,color=green,label=('64³' if sty=='--' else '80³')+' + komponente')
axs[1].set(title='B · Brzina normirane preraspodjele κ=8',xlabel='t',ylabel='√K');axs[1].legend(frameon=False,fontsize=9)
fig.text(.5,.015,'Svaki mod pripada jednoj klasi. Duljina promjene raspodjele nije nova energetska disipacija.',ha='center',fontsize=9,color=gray)
fig.savefig(root/'DRNAS_troosni_sektori_cijena.png',dpi=180,bbox_inches='tight',pad_inches=.2)
