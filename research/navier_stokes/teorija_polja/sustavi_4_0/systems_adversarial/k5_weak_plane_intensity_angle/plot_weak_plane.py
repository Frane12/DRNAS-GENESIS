import json,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig,axs=plt.subplots(1,2,figsize=(11,6),width_ratios=[1,1])
colors=['#162f46','#087b78','#bd4e2e'];labs=['Stvarni rast','Intenzitet ω','Zakret ω']
ax=axs[0]
for f,style,label in [('actual48.json','--','48³, dt/2'),('actual64half.json','-','64³, dt/2')]:
 d=json.load(open(f));r=d['rows'];t=[x['t'] for x in r];Y=np.array([[x[k][0] for k in ['weak_eigen','intensity_on_weak_eigen','angle_on_weak_eigen']] for x in r])
 for i in range(3):ax.plot(t,Y[:,i],style,color=colors[i],lw=2 if style=='-' else 1.2,label=labs[i] if style=='-' else None)
ax.axvspan(.02,.025,color=colors[1],alpha=.10);ax.axvspan(.03,.035,color=colors[0],alpha=.11);ax.axvspan(.05,.055,color=colors[2],alpha=.09)
ax.axhline(0,color='#17334b',lw=.8);ax.set_title('Prvo otvaranje slabe ravnine',loc='left',fontweight='bold');ax.set_xlabel('Vrijeme t');ax.set_ylabel('Potpisana brzina promjene G');ax.legend(frameon=False,loc='upper left',fontsize=9);ax.grid(alpha=.18)
ax=axs[1]
for f,style in [('k48half.json','--'),('k64.json','-')]:
 d=json.load(open(f));r=d['rows'];i0=next(i for i,x in enumerate(r) if x['event']==1);Q=np.linalg.eigh(np.array(r[i0]['particle_B'])[1])[1][:,:2];t=[];Y=[]
 for x in r[i0:]:
  B=Q.T@np.array(x['particle_B'])[1]@Q;e,V=np.linalg.eigh(B);n=Q@V[:,0];Y.append([e[0], n@np.array(x['particle_I'])[1]@n,n@np.array(x['particle_O'])[1]@n]);t.append(x['t'])
 Y=np.array(Y)
 for i in range(3):ax.plot(t,Y[:,i],style,color=colors[i],lw=2 if style=='-' else 1.2)
ax.axvspan(.275,.35,color='#d2e6e5',alpha=.5);ax.axhline(0,color='#17334b',lw=.8);ax.set_title('Drugi rekord: bez novog otvaranja',loc='left',fontweight='bold');ax.set_xlabel('Vrijeme t');ax.grid(alpha=.18)
fig.suptitle('Intenzitet prvi otvara slabi smjer; zakret još koči',fontsize=18,fontweight='bold',x=.05,ha='left')
fig.text(.05,.89,'Sve tri komponente zadržane; iste materijalne čestice B. Svaka krivulja u stvarnom najslabijem smjeru unutar fiksne ravnine.',fontsize=9)
fig.text(.05,.035,'Isprekidano 48³, puno 64³ (lijevo dt/2, desno izvorni korak). Periodički DNS; predznaci i redoslijed, ne univerzalni signal.',fontsize=9)
fig.tight_layout(rect=(.03,.07,.99,.86));fig.savefig('DRNAS_otvaranje_intenzitet_zakret.png',dpi=180)
