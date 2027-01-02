import json,numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
s=json.load(open('whole_summary.json'));r=json.load(open('whole_K5_64_.01.json'))['records'];t=np.array([x['t'] for x in r]);Gp=np.linalg.eigvalsh([x['Gp'] for x in r]);G=np.array([x['G'] for x in r]);K=np.array([x['K'] for x in r]);dG=np.linalg.eigvalsh(G-G[0]);dK=np.linalg.eigvalsh(K-K[0])
fig,axs=plt.subplots(3,1,figsize=(10,11),layout='constrained');fig.suptitle('DRNAS | Od lokalne razmjene do cijelog fluida',fontsize=18,fontweight='bold')
cs=['#b44025','#008b81','#2878a0']
for i,c in enumerate(cs):axs[0].plot(t,Gp[:,i],color=c,label=f'Svojstvena stopa {i+1}',lw=2)
axs[0].axhline(0,color='#8695a7',lw=1);axs[0].axvspan(.03,.04,color='#008b81',alpha=.15);axs[0].set_title('K5: oko t=0,04 cijelo polje raste u svim smjerovima',loc='left',fontweight='bold');axs[0].legend(ncol=3,fontsize=9);axs[0].set_ylabel('Svojstvene vrijednosti G′');axs[0].grid(alpha=.25)
for i,c in enumerate(cs):axs[1].plot(t,dK[:,i],color=c,lw=2,label=f'Svojstveni prirast {i+1}')
axs[1].plot(t,np.trace(K-K[0],axis1=1,axis2=2),'--',color='#17354c',lw=2,label='Ukupna energija ΔE');axs[1].axhline(0,color='#8695a7',lw=1);axs[1].grid(alpha=.25);axs[1].set_title('K5: dva kosa kinetička prirasta uz pad ukupne energije',loc='left',fontweight='bold');axs[1].set_ylabel('K(t) − K(0)');axs[1].set_xlabel('Vrijeme t');axs[1].legend(ncol=2,fontsize=9)
z=s['material_zones']['flux_64_.02.json']['intervals'][1]['zones']
d=json.load(open('whole_decay_64_.02.json'))['records'];g0=np.array(next(r['G'] for r in d if abs(r['t']-.76)<1e-8));g1=np.array(d[-1]['G']);vals=[z[0]['dG_eig'],z[1]['dG_eig'],z[2]['dG_eig'],np.linalg.eigvalsh(g1-g0)]
x=np.arange(4)
for i,c in enumerate(cs):axs[2].bar(x+(i-1)*.23,[v[i] for v in vals],width=.22,color=c,label=f'Svojstveni prirast {i+1}')
axs[2].set_xticks(x,['Jezgra A','Prsten B','Ostatak C','Cijeli fluid']);axs[2].axhline(0,color='#8695a7',lw=1);axs[2].set_title('Drugi pokus, 0,76→1,10: lokalni rast, globalni pad',loc='left',fontweight='bold');axs[2].set_ylabel('ΔG / vlastiti volumen / ε²');axs[2].legend(ncol=3,fontsize=9);axs[2].grid(axis='y',alpha=.25)
fig.savefig('cijeli_fluid.png',dpi=180)
