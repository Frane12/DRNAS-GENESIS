import json,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
s=json.load(open('dyad_summary.json'));fig,ax=plt.subplots(2,2,figsize=(11,9),layout='constrained');fig.suptitle('DRNAS | Migracija skale i stvarna cijena reorganizacije',fontsize=18,fontweight='bold')
for N,c in zip([64,96,128,144],['#70869b','#3386a5','#008f83','#bb4428']):
 r=s['h'+str(N)]['intervals'];L0=s['h'+str(N)]['rows'][0]['L'];ax[0,0].plot([0,1,2],[0,r[0]['L']-L0,r[1]['L']-L0],'-o',label=f'{N}³',color=c,lw=2)
ax[0,0].plot([0,1,2],[0,.5,1.],'--',color='#374151',label='J/2 (referenca, ne stroga donja bez C₀)');ax[0,0].set_title('Logaritamski pomak po rekordima');ax[0,0].set_xlabel('J, redni broj udvostručenja');ax[0,0].set_ylabel('L−L₀');ax[0,0].legend(fontsize=8);ax[0,0].grid(alpha=.25)
r=s['h144']['intervals'];x=np.arange(2)
for i,(c,l) in enumerate(zip(['#008f83','#3386a5','#bb4428'],['Prijenos','Rastezanje','Viskoznost'])):ax[0,1].bar(x+(i-1)*.23,[q['signed_terms'][i] for q in r],.22,label=l,color=c)
ax[0,1].set_xticks(x,['1. rekord','2. rekord']);ax[0,1].set_title('144³ dt/2, potpisani L′ na hitu');ax[0,1].legend(fontsize=9);ax[0,1].axhline(0,color='#87929e',lw=.8);ax[0,1].grid(axis='y',alpha=.2)
ax[1,0].bar([0,1],[7.996997985,16.0876819217],label='Puni materijalni integral A',color='#17354c',width=.35);ax[1,0].bar([.36,1.36],[2.183952907,.955149413778],label='Samo joint share cijena',color='#008f83',width=.35)
ax[1,0].set_xticks([.18,1.18],['1. rekord','2. rekord']);ax[1,0].set_title('64³: puna akcija raste, udjeli se manje mijenjaju');ax[1,0].legend(fontsize=8);ax[1,0].grid(axis='y',alpha=.2)
x=np.arange(4);ax[1,1].bar(x-.18,[s['h'+str(n)]['intervals'][1]['local_Bphys'][0] for n in [64,96,128,144]],.35,label='Puni fizički RHS',color='#bb4428');ax[1,1].bar(x+.18,[s['h'+str(n)]['intervals'][1]['local_Bk'][0] for n in [64,96,128,144]],.35,label='Galerkin putanja',color='#70869b')
ax[1,1].set_xticks(x,['64³','96³','128³','144³']);ax[1,1].axhline(0,color='#87929e',lw=.8);ax[1,1].set_title('Kasna jezgra: fizički puni trag negativan');ax[1,1].legend(fontsize=8);ax[1,1].grid(axis='y',alpha=.2)
fig.savefig('dyad_rezultati.png',dpi=180)
