import json,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,'axes.titlecolor':'#143349','axes.labelcolor':'#334a5a','font.size':11})
def get(f):
 d=json.load(open(f+'.json'));r=d['rows'];return np.array([a['t'] for a in r]),{k:np.array([a['budget'][k] for a in r]) for k in ['P','q','omega2','iso','pressure','iso_dot']},np.array([a['tail'] for a in r])
t,a,tail=get('marker36_half_cycle');T,b,TAIL=get('marker42_cycle');fig,axs=plt.subplots(3,1,figsize=(10,10.6),gridspec_kw={'height_ratios':[1.1,1.05,1.1]});fig.subplots_adjust(top=.85,bottom=.07,left=.125,right=.94,hspace=.6)
fig.text(.1,.966,'DRNAS / CORE 0.42.0  •  FIZIKA FIRST',weight='bold',size=13,color='#008b80');fig.text(.1,.925,'Drugi povrat: ista čestica, nova geometrija',weight='bold',size=20,color='#143349');fig.text(.1,.894,'36 × 384 × 36, dt/2  •  42 × 448 × 42  •  bez resetiranja',size=11,color='#435b6c')
ax=axs[0];ax.set_title('1  Ponovni pozitivan P potvrđen, promjena predznaka q nije',loc='left',weight='bold');sel=t>=7;Sel=T>=7
ax.plot(t[sel],a['P'][sel],'-o',color='#157f97',label='P, 36 dt/2');ax.plot(T[Sel],b['P'][Sel],'--s',color='#157f97',mfc='white',label='P, 42');ax.plot(t[sel],a['q'][sel],'-o',color='#bc4b24',label='q, 36 dt/2');ax.plot(T[Sel],b['q'][Sel],'--s',color='#bc4b24',mfc='white',label='q, 42');ax.axhline(0,c='#87929e',lw=.8);ax.set_ylabel('P / q');ax.legend(frameon=False,ncol=2,fontsize=9);ax.axvspan(8.7,8.8,color='#008b80',alpha=.07)
ax=axs[1];ax.set_title('2  Ograničeni omjer rotacijskog viška θ raste pa se smanjuje',loc='left',weight='bold')
ax.plot(t,np.maximum(-a['q']/a['omega2'],0),'-o',color='#664eac',label='36 dt/2');ax.plot(T,np.maximum(-b['q']/b['omega2'],0),'--s',color='#008b80',mfc='white',label='42');ax.set_ylabel('θ = (−q)₊/|ω|²');ax.legend(frameon=False);ax.axvline(8.5,c='#a7b9bf',ls='--',lw=.8)
ax=axs[2];ax.set_title('3  Devijatorski tlak nadvlada negativni izotropni dio',loc='left',weight='bold')
ax.plot(T[Sel],b['iso'][Sel],'-o',color='#bc4b24',label='Izotropni, 42');ax.plot(T[Sel],(b['pressure']-b['iso'])[Sel],'-s',color='#008b80',label='Devijatorski, 42');ax.plot(T[Sel],b['pressure'][Sel],'-d',color='#143349',label='Puni tlak, 42');ax.axhline(0,color='#87929e',lw=.8);ax.set_ylabel('Tlačni član DₜP');ax.legend(frameon=False,fontsize=9);ax.text(.01,.03,'Drugi ciklus: REFINE iznosi (rep 0,46% na 42 pri t=8,8).',transform=ax.transAxes,color='#435b6c',fontsize=9)
for ax in axs:ax.grid(axis='y',alpha=.2);ax.set_xlabel('Vrijeme t')
fig.text(.1,.021,'Numerički periodični pokus; ne predstavlja globalni dokaz regularnosti.',size=9,color='#435b6c')
fig.savefig('DRNAS_drugi_povrat.png',dpi=150,bbox_inches='tight',pad_inches=.15)
