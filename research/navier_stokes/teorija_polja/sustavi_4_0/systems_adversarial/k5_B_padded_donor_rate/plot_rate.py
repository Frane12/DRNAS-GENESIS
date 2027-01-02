import json,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
d=json.load(open('padded_summary.json'))
fig,axs=plt.subplots(1,2,figsize=(11,6.1))
for j,ax in enumerate(axs):
 data=[]
 for n in ('48','64'):
  r=d[n]['records'][j]
  data.append([np.trace(np.array(r[k])[1,1]) for k in ['receiver_rate','strain_rate','residual','delta']])
 A=np.array(data);x=np.arange(4);width=.34
 for i in range(2):
  bars=ax.bar(x+(i-.5)*width,A[i],width,label=['48³, dt/2','64³'][i],color=['#50a5a8','#20496c'][i])
  for b,v in zip(bars,A[i]):
   depth=0.035*max(abs(A).ravel())
   # labels on positive/negative big components, small net text offset
   ax.text(b.get_x()+b.get_width()/2+(-.08 if i==0 else .08),v+(depth if v>=0 else -depth),f'{v:+.2f}'.replace('.',','),ha='center',va='bottom' if v>=0 else 'top',fontsize=8)
 ax.axhline(0,color='#17334b',lw=.8);ax.set_xticks(x,['Promjena ω\nčestica B','Promjena S_B\nizvora B','Ostatak','Stvarna\npromjena']);ax.set_ylim(-1.22*max(abs(A).ravel()),1.22*max(abs(A).ravel()));ax.set_title(f'Rekord {j+1}',loc='left',fontweight='bold',fontsize=14);ax.grid(axis='y',alpha=.2)
axs[0].set_ylabel('Promjena trenutne proizvodnje enstrofije');axs[0].legend(loc='upper right',frameon=False)
fig.suptitle('Rast vlastitog doprinosa B skriva snažnu protureakciju',fontsize=18,fontweight='bold',x=.05,ha='left')
fig.text(.05,.892,'Potpisani integral dvaju dijelova derivacije rastezanja; ista evolucija i glatka oznaka B.',fontsize=10)
fig.text(.05,.035,'Ostatak = razlika od izmjerene promjene. Periodički DNS; fizička i vremenska konvergencija REFINE.',fontsize=9)
fig.tight_layout(rect=(.03,.075,.99,.86));fig.savefig('DRNAS_B_promjena_rastezanja.png',dpi=180)
