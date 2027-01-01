import os,json,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,'axes.titlecolor':'#143349','axes.labelcolor':'#334a5a','font.size':11})
r=json.load(open('r3_swirl.json'))['rows'];rr=[x for x in r if x['order']==64 and np.linalg.norm(x['d'])==3]
c=['#157f97','#bc4b24','#664eac'];fig,axs=plt.subplots(3,1,figsize=(10,11),gridspec_kw={'height_ratios':[1.15,.85,1.3]});fig.subplots_adjust(top=.865,bottom=.07,left=.125,right=.95,hspace=.6)
fig.text(.1,.973,'DRNAS / CORE 0.42.0  •  FIZIKA FIRST',weight='bold',size=13,color='#008b80');fig.text(.1,.933,'Udaljeni fluid mijenja reakciju jezgre',weight='bold',size=22,color='#143349');fig.text(.1,.903,'ℝ³: udaljeni E = 60, d = 3  •  zasebna stvarna 3DNS putanja',size=11,color='#435b6c')
ax=axs[0];ax.set_title('1  Ista jezgra, ista udaljena energija, drukčiji Hessian',loc='left',weight='bold');x=np.arange(3)
for i,l in enumerate(['X','Y','Z']):ax.bar(x+(i-1)*.23,[z['H'][i][i] for z in rr],width=.21,color=c[i],label=l)
ax.set_xticks(x,['Os Z, položaj Z','Os X, položaj X','Os Z, položaj X']);ax.set_ylabel('Dijagonala H udaljenog vrtloga');ax.axhline(0,color='#87929e',lw=.8);ax.legend(frameon=False,ncol=3,loc='upper center',bbox_to_anchor=(.5,-.13));ax.grid(axis='y',alpha=.2)
ax=axs[1];ax.set_title('2  Početna materijalna reakcija P′ u istoj jezgri',loc='left',weight='bold');vals=[-1.6]+[z['core_Pdot'] for z in rr];bs=ax.bar(range(4),vals,color=['#8593a0','#008b80','#bc4b24','#967749']);ax.set_xticks(range(4),['Bez udaljenog','Os Z, položaj Z','Os X, položaj X','Os Z, položaj X']);ax.axhline(0,color='#87929e',lw=.8);ax.set_ylim(-3,.7)
for b,v in zip(bs,vals):ax.text(b.get_x()+b.get_width()/2,v+(.1 if v>=0 else -.12),f'{v:+.3f}',ha='center',va='bottom' if v>=0 else 'top',fontsize=10)
ax.set_ylabel('DₜP u t=0');ax.grid(axis='y',alpha=.2)
ax=axs[2];ax.set_title('3  Stvarni jojo: potpisana reakcija na istoj čestici',loc='left',weight='bold');a=json.load(open('fixed_refined.json'));rows=a['rows'];ts=[r['t'] for r in rows];y=np.array([[b['total']['P'] for b in r['material']['bands']] for r in rows]);xx=np.arange(len(ts));cols=['#bc4b24','#157f97','#664eac','#008b80'];labs=['Neposredna okolina','Srednji prsten 1','Srednji prsten 2','Udaljeni ostatak']
for j in range(4):ax.bar(xx+(j-1.5)*.16,y[:,j],width=.15,color=cols[j],label=labs[j])
ax.scatter(xx+.36,y.sum(1),marker='D',s=30,c='#143349',label='Ukupno');ax.set_xticks(xx,[f't = {t:g}' for t in ts]);ax.axhline(0,c='#87929e',lw=.8);ax.set_ylabel('−ω·Hω');ax.grid(axis='y',alpha=.2);ax.legend(frameon=False,fontsize=9,ncol=2,loc='upper left');ax.text(.01,.02,'24 × 256 × 24; iznosi pri povratu REFINE',transform=ax.transAxes,color='#435b6c',fontsize=9)
fig.text(.1,.025,'ℝ³: početni uvjet, bez vanjske sile. Periodični pokus: ista materijalna čestica, bez resetiranja.',size=9,color='#435b6c')
fig.savefig('DRNAS_udaljeni_fluid.png',dpi=150,bbox_inches='tight',pad_inches=.15)
