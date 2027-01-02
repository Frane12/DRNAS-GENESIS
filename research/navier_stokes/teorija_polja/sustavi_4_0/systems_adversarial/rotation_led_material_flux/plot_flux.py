import json,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
s=json.load(open('flux_summary.json'))['files'];d=s['flux_48_.01.json']['rows'];t=np.array([r['t'] for r in d]);a=np.array([r['FA'] for r in d]);w=np.array([r['FW'] for r in d]);l=np.array([r['LA'] for r in d]);v=np.array([r['DA'] for r in d])
fig,axs=plt.subplots(3,1,figsize=(10,10),layout='constrained');fig.suptitle('DRNAS | Jedna granica, tri simultana smjera',fontsize=18,fontweight='bold')
for i,c in enumerate(['#008b81','#3876a5','#ba4222']):
 axs[0].plot(t,a[:,i],color=c,label=f'B → A, smjer {i+1}',lw=2.2)
 axs[1].plot(t,w[:,i],color=c,label=f'C → B, smjer {i+1}',lw=2.2)
axs[0].axhline(0,color='#687e8b',lw=1);axs[0].axvspan(.18,.22,color='#ba4222',alpha=.1);axs[0].set_title('Treći smjer mijenja znak, druga dva ostaju ulazna',loc='left',fontweight='bold');axs[0].legend(ncol=2,fontsize=9);axs[0].set_ylabel('Potpisani tok / V_A ε²');axs[0].grid(alpha=.25)
axs[1].axhline(0,color='#687e8b',lw=1);axs[1].axvspan(.18,.22,color='#ba4222',alpha=.1);axs[1].set_title('I vanjska granica mijenja treći smjer',loc='left',fontweight='bold');axs[1].legend(ncol=3,fontsize=9);axs[1].set_ylabel('Potpisani tok / V_A ε²');axs[1].grid(alpha=.25)
ax=axs[2];m=t>=.5
ax.plot(t[m],a[m,0],label='Dotok B → A',color='#008b81',lw=2.4);ax.plot(t[m],l[m,0],label='Lokalni gradijentski gubitak',color='#ba4222',lw=2.4)
ax2=ax.twinx();ax2.plot(t[m],v[m,0],label='Neto viskozni saldo',color='#17354c',lw=2.3);ax2.axhline(0,color='#687e8b',lw=.8);ax.axvspan(.74,.76,color='#008b81',alpha=.12);ax.set_title('Dotok i gubitak padaju; gubitak pada brže',loc='left',fontweight='bold');ax.set_ylabel('Dotok i gubitak / V_A ε²');ax2.set_ylabel('Saldo / V_A ε²');ax.set_xlabel('Vrijeme t');ax.grid(alpha=.25)
h,lbl=ax.get_legend_handles_labels();h2,l2=ax2.get_legend_handles_labels();ax.legend(h+h2,lbl+l2,loc='upper right',fontsize=9)
fig.savefig('materijalni_tokovi.png',dpi=180)
