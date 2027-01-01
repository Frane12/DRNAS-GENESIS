import json,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,'axes.titlecolor':'#143349','axes.labelcolor':'#334a5a','font.size':11})
def get(f):
 d=json.load(open(f+'.json'));r=d['rows'];t=np.array([v['t'] for v in r]);z=[v['zones'][0] for v in r];G=np.array([v['gram'] for v in z]);T=np.array([v['total'] for v in z]);eta=np.array([v['eta'] for v in z]);rms=np.sqrt(np.trace(G,axis1=-1,axis2=-2)[:,[0,1],[0,1]]) if False else np.sqrt(np.column_stack([np.trace(G[:,i,i],axis1=-1,axis2=-2) for i in [0,1]]));total=np.sqrt(np.trace(T,axis1=-1,axis2=-2));return t,rms,total,eta,G,T
t,rms,total,eta,G,T=get('refined');tc,rc,pc,ec,Gc,Tc=get('base');tf,rf,pf,ef,Gf,Tf=get('fine')
fig,axs=plt.subplots(3,1,figsize=(10,10.6),gridspec_kw={'height_ratios':[1.25,1.05,1.2]})
fig.subplots_adjust(top=.84,bottom=.075,left=.12,right=.95,hspace=.57)
fig.text(.1,.966,'DRNAS / CORE 0.42.0  •  FIZIKA FIRST',weight='bold',size=13,color='#008b80')
fig.text(.1,.923,'Tlak nastaje iz razlike dviju velikih grana',weight='bold',size=21,color='#143349')
fig.text(.1,.892,'ε = 0,002  •  ν = 0,0005  •  ista puna 3DNS evolucija  •  24 × 256 × 24',size=11,color='#435b6c')
ax=axs[0];ax.set_title('1  Velike grane gotovo se potpuno poništavaju',loc='left',weight='bold')
ax.plot(t,rms[:,0],'-o',c='#117f91',label='Deformacija |S|²');ax.plot(t,rms[:,1],'--s',c='#bc4b24',label='Rotacija −|ω|²/2',mfc='white');ax.plot(t,total,'-o',c='#16324b',label='Stvarna tlačna sila');ax.set_yscale('log');ax.set_ylabel('RMS sile (log)');ax.legend(frameon=False,ncol=2,fontsize=9);ax.grid(axis='y',alpha=.2)
ax=axs[1];ax.set_title('2  Ostatak nakon poništenja – kontrola rezolucije',loc='left',weight='bold');ax.plot(tc,ec,'--o',color='#aaa6a4',label='12 × 128 × 12');ax.plot(tf,ef,'-o',color='#8474ac',label='18 × 192 × 18');ax.plot(t,eta,'-s',color='#16324b',label='24 × 256 × 24');ax.set_yscale('log');ax.set_ylabel('η = ||F||² / zbroj grana');ax.legend(frameon=False,fontsize=9);ax.grid(axis='y',alpha=.2);ax.annotate('Iznosi pri povratu: REFINE',(4.68,eta[-2]),xytext=(-135,15),textcoords='offset points',arrowprops=dict(arrowstyle='->',color='#435b6c'),size=9,color='#435b6c')
ax=axs[2];ax.set_title('3  Smjer rezultante može biti drugi od smjera obiju grana',loc='left',weight='bold');diag=np.diagonal(T,axis1=1,axis2=2);share=diag/diag.sum(1,keepdims=True)
for i,(c,l) in enumerate(zip(['#157f97','#bc4b24','#664eac'],['X','Y','Z'])):ax.plot(t,share[:,i],'-o',label=l,color=c)
ax.set_ylabel('Udio sile² po osi');ax.set_xlabel('Vrijeme t');ax.set_ylim(0,1.04);ax.grid(axis='y',alpha=.2);ax.legend(frameon=False,ncol=3,loc='upper right');ax.annotate('Obje grane: Y\nRezultant: Z',(3.88,share[5,2]),xytext=(-85,-32),textcoords='offset points',arrowprops=dict(arrowstyle='->',color='#435b6c'),size=9,color='#435b6c')
for ax in axs:
 for tm in [2.06,2.32,4.68]:ax.axvline(tm,c='#a7b9bf',ls='--',lw=.8,zorder=0)
 ax.set_xlim(0,5)
fig.text(.1,.021,'Numerički pokus na punoj periodičnoj 3DNS, bez resetiranja. Sive linije označavaju ključne jojo trenutke.',size=9,color='#435b6c')
fig.savefig('DRNAS_tlacni_izvor.png',dpi=150,bbox_inches='tight',pad_inches=.15)
