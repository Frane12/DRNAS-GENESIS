import numpy as np,json,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
j=json.load(open('dense_summary.json'));rows=[next(x for x in j[f]['record'] if x['record']==2 and x['zone']==1)for f in ['dense48half','dense64']]
fig,axes=plt.subplots(2,1,figsize=(10,8))
series=[[x['inherit']['trace'],*[x['simpson']['second'][k]['trace']for k in ['aa','pressure','visc','projection']],x['simpson']['second_residual']['trace'],x['gain']['trace']]for x in rows]
labels=['Naslijeđena\nbrzina','Kvadrat\nDₜω','Tlak','Viskozni\ntrzaj','Projekcija /\ninterpolacija','Ostatak','Stvarni\nprirast']
for i,c in enumerate(['#008a7c','#2c4965']):axes[0].bar(np.arange(7)+(i-.5)*.37,series[i],width=.37,color=c,label=['48³, dt/2','64³'][i])
axes[0].set_xticks(range(len(labels)),labels,fontsize=9);axes[0].axhline(0,color='.55');axes[0].legend();axes[0].set_ylabel('Doprinos promjeni Gramove trase');axes[0].set_title('Vremenski račun: G(b)−G(a) = τG′(a) + ponderirani odziv')
series=[[x['simpson']['first'][k]['trace']for k in ['stretch','diss','flux_volume','projection']]+[x['simpson']['face'][1]['trace'],x['simpson']['first_residual']['trace'],x['gain']['trace']]for x in rows]
labels=['Rastezanje','Unutarnja\ndisipacija','Viskozni tok\n(volumen)','Projekcija /\ninterpolacija','Rubni tok\n(neovisno)','Ostatak','Stvarni\nprirast']
for i,c in enumerate(['#008a7c','#2c4965']):axes[1].bar(np.arange(7)+(i-.5)*.37,series[i],width=.37,color=c)
axes[1].set_yscale('symlog',linthresh=.005,linscale=.65);axes[1].axhline(0,color='.55');axes[1].set_xticks(range(len(labels)),labels,fontsize=9);axes[1].set_ylabel('Potpisani integral (simetrični log)');axes[1].set_title('Stvarni materijalni saldo: rastezanje, disipacija i rubni tok')
for a in axes:a.grid(axis='y',alpha=.2)
fig.suptitle('DRNAS | Zašto susjedstvo B raste dok ga tlak koči?\nDrugi rekord K5, ista povijest materijalnih čestica',fontsize=15,fontweight='bold')
fig.text(.5,.015,'Rubni tok ne pribraja se dvaput: neovisna kontrola volumenskog toka. Kasna prostorna konvergencija REFINE.',ha='center',fontsize=9)
fig.tight_layout(rect=(0,.04,1,.93));fig.savefig('B_material_temporal_ledger.png',dpi=150)
