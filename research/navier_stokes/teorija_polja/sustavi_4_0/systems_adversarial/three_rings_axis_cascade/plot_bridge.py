import json,numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':'#25374b','text.color':'#122e44','axes.edgecolor':'#b0c2d0','axes.titleweight':'bold','figure.facecolor':'white'})
D={f:json.loads(Path(f+'.json').read_text())['rows'] for f in ('n48','n64','n48half','n40c0','n48rich')};fig,ax=plt.subplots(2,2,figsize=(11,8),layout='constrained');colors={'n48':'#087f85','n64':'#182f49','n48half':'#7caead','n40c0':'#b84722','n48rich':'#7759a2'};names={'n48':'48³','n64':'64³','n48half':'48³ dt/2','n40c0':'40³, bez bočne sprege','n48rich':'48³, više čestica'}
for key,r in D.items():
 t=np.array([v['t'] for v in r]);sec=[v['sectors'][1] for v in r];c=colors[key];ls='--' if key in ['n40c0','n48half'] else '-';lw=2 if key in ['n64','n40c0'] else 1.3
 ax[0,0].plot(t,[v['eig'][-1]*100 for v in r],label=names[key],color=c,ls=ls,lw=lw);ax[0,1].plot(t,[np.trace(v['E_tensor'],axis1=-2,axis2=-1)[1:].sum()*1000 for v in sec],color=c,ls=ls,lw=lw)
 ax[1,0].plot(t,[np.trace(v['local_parts'][2]) for v in sec],color=c,ls=ls,lw=lw);ax[1,1].plot(t,[np.trace(v['local_rates'][2]) for v in sec],color=c,ls=ls,lw=lw)
for a in ax.flat:
 a.axvspan(.4,1,color='#e2f0ef',alpha=.6);a.grid(alpha=.22);a.set_xlabel('Vrijeme t')
ax[0,0].set_title('A  Udio najbolje materijalne osi');ax[0,0].set_ylabel('% enstrofije');ax[0,0].legend(fontsize=8,loc='lower left')
ax[0,1].set_title('B  Energija sitnijih prostornih sektora');ax[0,1].set_ylabel('E fine × 1000')
ax[1,0].set_title('C  Miješana lokalna enstrofija');ax[1,0].set_ylabel('Križni doprinos (L, H)');ax[1,0].axhline(0,color='#7393a6',lw=1)
ax[1,1].set_title('D  Promjena miješanog člana');ax[1,1].set_ylabel('Materijalni vremenski saldo');ax[1,1].axhline(0,color='#7393a6',lw=1)
fig.suptitle('DRNAS / 3DNS   •   Jedna cijev i cijeli fluid\nKaskada energije nije isto što i raspad orijentacije',fontsize=17,fontweight='bold',x=.02,ha='left');fig.savefig('DRNAS_cijev_i_troosna_kaskada.png',dpi=180)
