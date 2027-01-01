import json,numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'text.color':'#16334c','axes.labelcolor':'#25374b','axes.titleweight':'bold'})
D={f:json.loads(Path(f+'.json').read_text())['rows'] for f in ('K5_80','K5_112','K5_144')};fig,ax=plt.subplots(2,2,figsize=(11,8),layout='constrained');colors=['#aa4327','#007b79','#7852a0'];styles={'K5_80':'--','K5_112':'-','K5_144':':'}
for key,r in D.items():
 t=np.array([v['t'] for v in r]);s=[v['sect'][1] for v in r];ls=styles[key];label=key.replace('K5_','')+'³';
 ax[0,0].plot(t,[v['Z']/r[0]['Z'] for v in r],label=label,color='#183f59' if key=='K5_112' else '#629597',ls=ls,marker='o' if key=='K5_144' else None,ms=3)
 ax[0,1].plot(t,[np.trace(v['E'],axis1=-2,axis2=-1)[1:].sum() for v in s],label=label,color='#183f59' if key=='K5_112' else '#629597',ls=ls,marker='o' if key=='K5_144' else None,ms=3)
 for i,c in enumerate(colors):
  ax[1,0].plot(t,[np.trace(v['M'][i]) for v in r],color=c,ls=ls,label=['Jezgra','Okolina','Ostatak početne kocke'][i] if key=='K5_112' else None,marker='o' if key=='K5_144' else None,ms=3)
  ax[1,1].plot(t,[np.trace(v['local'][2][i]) for v in s],color=c,ls=ls,label=['Jezgra','Okolina','Ostatak početne kocke'][i] if key=='K5_112' else None,marker='o' if key=='K5_144' else None,ms=3)
for a in ax.flat:
 a.axvline(.275,color='#809dad',lw=1,ls='--');a.set_xlabel('Vrijeme t');a.grid(alpha=.22)
for v in [2,4]:ax[0,0].axhline(v,color='#9cabb7',lw=1)
ax[0,0].set_title('A  Dva rekorda enstrofije');ax[0,0].set_ylabel('Z/Z₀');ax[0,0].legend()
ax[0,1].set_title('B  Fina globalna energija, κ=8');ax[0,1].set_ylabel('E fine');ax[0,1].legend()
ax[1,0].set_title('C  Iste materijalne zone');ax[1,0].set_ylabel('Materijalna enstrofija');ax[1,0].legend(fontsize=8)
ax[1,1].set_title('D  Križni doprinos krupnih i sitnih skala');ax[1,1].axhline(0,color='#9cabb7',lw=1);ax[1,1].set_ylabel('C = ⟨ω_L · ω_H⟩');ax[1,1].legend(fontsize=8)
fig.suptitle('DRNAS / K5   •   Rast sitnih skala i materijalna predaja\nJedna evolucija kroz sve tri osi',fontsize=17,fontweight='bold',x=.02,ha='left');fig.savefig('DRNAS_K5_kaskada_preuzimanje.png',dpi=180)
