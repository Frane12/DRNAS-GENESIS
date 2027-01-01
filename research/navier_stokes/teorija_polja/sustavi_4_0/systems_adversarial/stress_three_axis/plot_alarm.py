import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
D=Path(__file__).parent
x=json.load(open(D/'stress_results.json'));fig,ax=plt.subplots(figsize=(8,5),layout='constrained')
for k,label,color in [('k5_n25_adv','N25 alias advektivni','#c44423'),('k5_n49_rot','N49 ispravni rotacijski','#087e83')]:
 r=x['runs'][k]['rows'];f=x['fits'][k];t=np.array([v['t'] for v in r]);y=1/np.array([v['omega_max'] for v in r]);ax.plot(t,y,marker='o',ms=4,c=color,label=label)
 tt=np.linspace(.4,f['T_pred'],100);ax.plot(tt,f['slope']*tt+f['intercept'],ls='--',c=color)
 ax.scatter([f['T_pred']],[0],marker='x',s=75,c=color);ax.annotate(f"T fit = {f['T_pred']:.5f}\nR² = {f['R2']:.4f}",(f['T_pred'],0),xytext=(-48,20),textcoords='offset points',ha='center',color=color,fontsize=9)
ax.axvspan(.4,.553,color='gray',alpha=.1,label='Prozor fitanja');ax.set(xlim=(.35,.84),ylim=(-.001,.025),xlabel='Vrijeme t',ylabel='1 / max |ω|',title='DRNAS | Visok R² nije dokaz blow-upa');ax.legend(fontsize=9);ax.grid(alpha=.2);fig.savefig(D/'DRNAS_lazni_alarm.png',dpi=180)
