import json,numpy as np
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
D=Path(__file__).parent
d=json.loads((D/'all_results.json').read_text())
fig,ax=plt.subplots(2,2,figsize=(11,8),layout='constrained')
fig.suptitle('DRNAS | Troosno gašenje, povrat i globalni prijenos',fontsize=16,fontweight='bold')
for n,color in [('40','#ca6e2b'),('48','#087e83')]:
 r=d['tube'][n]['rows'];t=[a['t'] for a in r];rho=[a['rho'] if a['rho'] is not None else np.nan for a in r];ax[0,0].plot(t,rho,label=f'{n}³',color=color,lw=2)
ax[0,0].axhline(1,color='#26394b',ls='--',label='Prag otvaranja');ax[0,0].set_title('A  Cijev ν=.035: rotacijski prag ρ');ax[0,0].legend(fontsize=8);ax[0,0].set_ylabel('ρ kad sve tri glavne stope <0')
r=d['joint']['64']['rows'];r48=d['joint']['48']['rows'];t=[a['t'] for a in r];c=['#b84724','#087e83','#725ab1']
for k,lab,col in zip(['core','near','outer'],['Početna jezgra','Početna bliska zona','Početna vanjska zona'],c):
 ax[0,1].plot(t,[a['zones'][k]['r'] for a in r],label=lab,color=col,lw=2)
 ax[0,1].plot([a['t'] for a in r48],[a['zones'][k]['r'] for a in r48],color=col,alpha=.35,ls='--')
ax[0,1].axhline(0,color='gray',lw=1);ax[0,1].set_title('B  K5: ista materijalna područja (64³; 48³ isprekidano)');ax[0,1].set_ylabel('Najveća relativna stopa r');ax[0,1].legend(fontsize=8)
r=d['miller']['64']['rows'];t=[a['t'] for a in r]
ax[1,0].plot(t,[a['bands'].get('8-15',{}).get('X',0) for a in r],label='Dotok X',color='#087e83',lw=2)
ax[1,0].plot(t,[a['bands'].get('8-15',{}).get('Pself',0) for a in r],label='Vlastiti P',color='#b84724',lw=2)
ax[1,0].set_title('C  K5: fini pojas [8,15), isti puni tok');ax[1,0].set_ylabel('Potpisana stopa');ax[1,0].legend(fontsize=8)
rec=d['summary']['64']['records']
for k,lab,col,i in zip(['core','near','outer'],['Jezgra','Bliska','Vanjska'],c,range(3)):
 ax[1,1].bar(np.arange(2)+(i-1)*.23,[v['material_log_contributions'][i] for v in rec],width=.22,label=lab,color=col)
ax[1,1].axhline(np.log(2),color='#26394b',ls='--',label='log 2 (zbroj)');ax[1,1].set_xticks([0,1],['Prvi rekord','Drugi rekord']);ax[1,1].set_title('D  Zajednički materijalni signed log saldo (REFINE)');ax[1,1].legend(fontsize=8)
for a in [ax[0,0],ax[0,1],ax[1,0]]:a.set_xlabel('Vrijeme t')
for a in ax.flat:a.grid(alpha=.2)
fig.savefig(D/'DRNAS_troosni_povrat_globalno.png',dpi=180)
