import numpy as np,json,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def r(f,k):
 d=json.load(open(f));return (np.array([q['t'] for q in d['times']]),np.array([q['rows'][k]['Beig'][0] for q in d['times']]),np.array([q['rows'][k]['Ieig'][1] for q in d['times']]),np.array([q['rows'][k]['Oeig'][0] for q in d['times']]))
fig,ax=plt.subplots(2,1,figsize=(10,8),layout='constrained')
fig.suptitle('DRNAS | Može li zakret otvoriti rast dok intenzitet slabi?',fontsize=17,fontweight='bold')
for i,name in enumerate(['Uža materijalna zona (četiri kocke)','Šira materijalna zona (četiri kocke)']):
 a=ax[i]
 t,b,ii,o=r('construct_48_.005_.01_10.json',i)
 a.plot(t,b,label='Najslabiji smjer punog salda B',color='#17354c',lw=2.5)
 a.plot(t,ii,label='Najveći svojstveni intenzitet I',color='#b44221',lw=2)
 a.plot(t,o,label='Najmanji svojstveni zakret O',color='#008c83',lw=2)
 for fname,label,st in [('construct_32_.02_.01_10.json','32³',':'),('construct_64_.01_.01_11.json','64³','--')]:
  s,bb,_,_=r(fname,i);a.plot(s,bb,st,label=label,color='#64788b',lw=1.5)
 a.axhline(0,color='#9aa8ad',lw=1);a.set_title(name,loc='left',fontweight='bold');a.set_xlabel('Vrijeme t');a.set_ylabel('Saldo / ε²');a.grid(alpha=.22);a.set_xlim(0,1.1);a.legend(loc='lower right',fontsize=8,ncol=2)
 a.axvspan(.56 if i==0 else .58,.76 if i==0 else .88,color='#008c83',alpha=.09)
fig.savefig('rotation_opening.png',dpi=180)
