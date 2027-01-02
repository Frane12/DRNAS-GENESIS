import json,numpy as np
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
D=Path(__file__).parent
d=json.loads((D/'band_results.json').read_text());runs=d['runs']
fig,ax=plt.subplots(2,2,figsize=(11,8),layout='constrained')
fig.suptitle('DRNAS | Četiri sloja istog troosnog povrata jezgre',fontsize=16,fontweight='bold')
for n,color in [('48','#bb4b2b'),('64','#735ba7'),('80','#087e83')]:
 r=runs[n]['rows'];t=[x['t'] for x in r];ax[0,0].plot(t,[x['zones']['core']['r'] for x in r],label=f'{n}³',color=color,marker='o',ms=3)
ax[0,0].axhline(0,color='gray',lw=1);ax[0,0].set_title('A  Ista materijalna jezgra');ax[0,0].set_ylabel('Relativna stopa r');ax[0,0].legend()
r=runs['80']['rows'];t=[x['t'] for x in r];cols=['#c54b27','#07847f','#8263b7','#d6a22a']
for i,(k,c) in enumerate(zip(['[0,5)','[5,8)','[8,15)','[15,∞)'],cols)):
 ax[0,1].plot(t,[x['zones']['core']['rprime_parts'][i] for x in r],label=k,color=c,marker='o',ms=3)
ax[0,1].plot(t,[x['zones']['core']['rprime'] for x in r],label='Zbroj r′',color='#203348',ls='--')
ax[0,1].axhline(0,color='gray',lw=1);ax[0,1].set_title('B  Potpisano ubrzanje r po svim pojasevima (80³)');ax[0,1].legend(fontsize=8);ax[0,1].set_ylabel("Potpisani R_b")
for data,label,col in [([x['spectral'][2]['X'] for x in r],'Globalni X','#087e83'),([x['zones']['core']['rate'][2] for x in r],'Lokalni r doprinos','#d6a22a'),([x['zones']['core']['rprime_parts'][2] for x in r],"Lokalni r′ doprinos",'#b84724')]:
 v=np.array(data);ax[1,0].plot(t,v/np.max(abs(v)),color=col,marker='o',label=label)
ax[1,0].axhline(0,color='gray',lw=1);ax[1,0].legend(fontsize=8);ax[1,0].set_title('C  Fini [8,15): različiti predznaci (80³)');ax[1,0].set_ylabel('Svaka krivulja / vlastiti max |·|')
w=next(x for x in d['summary']['80']['windows'] if x['a']==.15 and x['b']==.25);mat=np.array(w['material_delta'])
for k,col,i in zip(['Jezgra','Bliska početna zona','Vanjska početna zona'],['#b84724','#087e83','#725ab1'],range(3)):
 ax[1,1].bar(np.arange(4)+(i-1)*.23,mat[i],width=.22,label=k,color=col)
ax[1,1].set_xticks(range(4),['0–5','5–8','8–15','15+']);ax[1,1].set_title('D  Δ lokalne band-gram mase, 0,15→0,25 (80³)');ax[1,1].legend(fontsize=8)
for a in ax.flat:a.grid(alpha=.2)
for a in [ax[0,0],ax[0,1],ax[1,0]]:a.set_xlabel('Vrijeme t')
fig.savefig(D/'DRNAS_spektralni_materijalni_povrat.png',dpi=180)
