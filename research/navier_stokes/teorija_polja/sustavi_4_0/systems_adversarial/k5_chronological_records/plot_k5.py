import json,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
d=json.load(open('k48half.json'));r=d['rows'];t=np.array([i['t'] for i in r]);ev=[i['t'] for i in r if i['event']]
Z=np.array([i['Z'] for i in r]);G=np.array([i['particle_G'] for i in r]);B=np.array([i['particle_B'] for i in r]);eig=np.linalg.eigvalsh(G[:,0]);diag=np.diagonal(G[:,0],axis1=-2,axis2=-1);slopes=np.array([i['particle_slopes'][0] for i in r])
P=[]
for x in r:
 p=np.trace(np.array(x['particle_pressure_tensor'])[:,0],axis1=-2,axis2=-1)
 P.append([p[:3].sum(),p[3:6].sum(),p[6:9].sum() if len(p)==10 else 0,p[-1]])
P=np.array(P);fig,ax=plt.subplots(3,1,figsize=(10,10),sharex=True)
ax[0].plot(t,Z/Z[0],label='Ukupna enstrofija / početna',color='#17354d',lw=3)
z=np.trace(G[:,0],axis1=-2,axis2=-1);ax[0].plot(t,z/z[0],label='Ista jezgra / početna',color='#b9472b',lw=2.2);ax[0].axhline(2,color='.7',ls='--');ax[0].axhline(4,color='.7',ls='--');ax[0].legend();ax[0].set_ylabel('Normalizirana enstrofija')
for i,c,l in [(0,'#b9472b','Početni izvor'),(1,'#008a7c','Nastao do prvog rekorda'),(2,'#6453a0','Nastao do drugog rekorda'),(3,'#17354d','Puni tlak')]:ax[1].plot(t,P[:,i],color=c,label=l,lw=2.5 if i==3 else 1.8)
ax[1].axhline(0,color='.6');ax[1].legend(ncol=2,fontsize=9);ax[1].set_ylabel('Tlačni član u DₜP, jezgra')
# zoomed rate panel; ordinary eigenvalue slopes vs fixed Cartesian slopes, near record 2.
for i,c in enumerate(['#008a7c','#6552a2','#b9472b']):ax[2].plot(t[t>=.35],slopes[t>=.35,i],color=c,lw=2,label=f'Glavna {i+1}')
for i,c in enumerate(['#008a7c','#6552a2','#b9472b']):ax[2].plot(t[t>=.35],np.diagonal(B[:,0],axis1=-2,axis2=-1)[t>=.35,i],color=c,ls='--',alpha=.7,label=['X','Y','Z'][i])
ax[2].set_title('Kasni prozor: glavne naspram fiksnih komponenti',fontsize=10);ax[2].axhline(0,color='.6');ax[2].axvspan(.425,.475,color='#008a7c',alpha=.08);ax[2].legend(ncol=3,fontsize=9);ax[2].set_ylabel('Brzina promjene Gram vrijednosti');ax[2].set_xlabel('Vrijeme t')
for a in ax:
 for e in ev:a.axvline(e,color='.4',ls=':',lw=1)
 a.grid(alpha=.2)
fig.suptitle('DRNAS | Jedan fluid, dva rekorda\nTlačna povijest i simultana obnova smjerova • K5, 48³, dt/2',fontsize=15,fontweight='bold')
fig.text(.5,.015,'Periodički DNS; kasni modalni rep REFINE. Globalna regularnost OPEN.',ha='center',fontsize=9)
fig.tight_layout(rect=(0,.04,1,.94));fig.savefig('K5_tlacna_povijest.png',dpi=150)
