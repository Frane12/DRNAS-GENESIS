import json,numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
s=json.load(open('joint_summary.json'))['joint_64_.01.json']['intervals']
fig,axs=plt.subplots(2,2,figsize=(11,9),layout='constrained');fig.suptitle('DRNAS | Jedan fluid, istodobno zone i prostorne skale',fontsize=18,fontweight='bold')
for j,it in enumerate(s[:2]):
 T=np.array(it['TG']); ax=axs[0,j];m=np.max(abs(T));im=ax.imshow(T,cmap='RdBu',vmin=-m,vmax=m)
 for i in range(4):
  for k in range(4):ax.text(k,i,f'{T[i,k]:+.2f}',ha='center',va='center',fontsize=9,color='white' if abs(T[i,k])>.6*m else 'black')
 ax.set_xticks(range(4),['<5','5–8','8–15','≥15']);ax.set_yticks(range(4),['<5','5–8','8–15','≥15']);ax.set_xlabel('Donor c');ax.set_ylabel('Primatelj b');ax.set_title(f'{j+1}. udvostručenje — potpisani adv. prijenos')
 d=np.array([it['local_Z_lowonly'],it['local_Z_fineonly'],it['local_Z_cross']]);ax=axs[1,j];x=np.arange(3)
 for i,(v,c,lab) in enumerate(zip(d,['#52758b','#008b81','#c55334'],['Krupni dio','Sitni dio','Miješano krupno/sitno'])):ax.bar(x+(i-1)*.24,v,.23,color=c,label=lab)
 ax.scatter(x,it['local_dZ'],c='#142d3e',marker='D',label='Ukupna ΔZ zone',zorder=4)
 ax.axhline(0,color='#899aa5',lw=1);ax.set_xticks(x,['Jezgra A','Prsten B','Ostatak C']);ax.set_ylabel('Promjena enstrofije');ax.set_title(f'{j+1}. udvostručenje — lokalni saldo');ax.grid(axis='y',alpha=.2);ax.legend(fontsize=8,loc='upper left')
fig.savefig('zone_skale.png',dpi=180)
