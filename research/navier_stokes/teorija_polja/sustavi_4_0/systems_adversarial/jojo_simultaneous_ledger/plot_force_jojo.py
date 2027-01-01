import json,numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter
phase=json.load(open('phase_base.json'));force=json.load(open('force_base.json'));pr=phase['rows'];fr=force['rows'];t=np.array([r['t'] for r in pr]);tf=np.array([r['t'] for r in fr]);s=np.array([r['state'] for r in pr]);beta=s[:,0,2,0,0]/s[:,1,2,0,0];hi=np.array([r['Zhigh'] for r in pr])
G=np.array([r['zones'][0]['gram'] for r in fr]);work=np.array([r['zones'][0]['work'] for r in fr]);cross=G[:,0,1]+G[:,1,0];P=G[:,0,0];V=G[:,1,1]
colors=['#157f97','#bc4b24','#664eac'];labels=['X (prva kosa os)','Y (druga kosa os)','Z (treća kosa os)']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':'#233849','xtick.color':'#34495a','ytick.color':'#34495a','axes.titlecolor':'#142d43','figure.facecolor':'white','savefig.facecolor':'white'})
fig,axs=plt.subplots(5,1,figsize=(10,15.2),gridspec_kw={'height_ratios':[1.45,1.15,1.10,1.10,1.15]})
fig.subplots_adjust(top=.882,bottom=.065,left=.12,right=.91,hspace=.64)
fig.text(.1,.972,'DRNAS / 3DNS   •   FIZIKA FIRST',size=13,color='#037f72',weight='bold')
fig.text(.1,.945,'Jojo: ista evolucija, tri osi, sve sile',size=25,weight='bold',color='#142d43')
fig.text(.1,.920,'Periodično koso polje  •  ν = 0,0005  •  ε = 0,002  •  12 × 128 × 12  •  Δt = 0,02',size=10.4,color='#435b6c')
events=[(2.06,'Visoki minimum'),(2.32,'Faza ≈ 0'),(4.68,'Povrat')]
def style(ax,xlabel=False):
 ax.set_xlim(0,5);ax.grid(axis='y',alpha=.2);ax.set_xticks(np.arange(0,5.1,1))
 for tm,_ in events:ax.axvline(tm,c='#a7b9bf',lw=.8,ls='--',zorder=0)
 ax.axvspan(2.06,2.32,color='#037f72',alpha=.07,zorder=0)
 if xlabel:ax.set_xlabel('Vrijeme t')
ax=axs[0];ax.set_title('1  Odmotavanje i ponovno namotavanje',loc='left',weight='bold',pad=8);ax.plot(t,hi,color='#142d43',lw=2.5,label='Visoka enstrofija |k|≥4');ax.set_yscale('log');ax.set_ylabel('Visoka Z (log)');style(ax);ax2=ax.twinx();ax2.plot(t,beta,color='#037f72',lw=2.2,label='Izmjerena fazna modulacija β');ax2.axhline(0,color='#037f72',alpha=.3,lw=.8);ax2.set_ylabel('Faza β',color='#037f72');ax2.tick_params(axis='y',colors='#037f72');ax2.spines['right'].set_visible(True);ax2.spines['right'].set_color('#037f72')
for tm,lab in events:
 i=np.argmin(abs(t-tm));ax.scatter(t[i],hi[i],c='#142d43',s=30,zorder=5);ax.annotate(lab,(t[i],hi[i]),xytext=(0,12 if tm!=2.32 else 30),textcoords='offset points',ha='center',fontsize=9,color='#142d43',arrowprops=dict(arrowstyle='-',color='#66808f',lw=.7))
ax.legend(loc='lower left',frameon=False,fontsize=9);ax2.legend(loc='upper center',frameon=False,fontsize=9)
ax=axs[1];ax.set_title('2  Tlačna sila kroz tri istodobne komponente',loc='left',weight='bold',pad=8)
for i in range(3):ax.plot(tf,np.sqrt(P[:,i,i]),c=colors[i],lw=2,label=labels[i])
ax.plot(tf,np.sqrt(np.trace(V,axis1=-1,axis2=-2)),c='#526779',ls='--',lw=1.6,label='Viskozna sila ukupno');ax.set_ylabel('RMS sile');style(ax);ax.legend(loc='upper left',ncol=2,frameon=False,fontsize=8.5)
ax=axs[2];ax.set_title('3  Tlačna snaga po osima: zbroj = 0, razmjena ≠ 0',loc='left',weight='bold',pad=8)
for i in range(3):ax.plot(tf,work[:,0,i],c=colors[i],lw=2,label=labels[i])
ax.plot(tf,work[:,0].sum(1),c='#34495a',ls='--',lw=1,label='Zbroj');ax.set_ylabel('Tlačna snaga');style(ax);ax.ticklabel_format(axis='y',style='sci',scilimits=(-3,-3));ax.legend(loc='upper left',ncol=2,frameon=False,fontsize=8.5)
ax=axs[3];ax.set_title('4  Križni tenzor tlaka i viskoznosti: trag = 0, tenzor ≠ 0',loc='left',weight='bold',pad=8)
for i in range(3):ax.plot(tf,cross[:,i,i],c=colors[i],lw=2,label=labels[i])
ax.plot(tf,np.trace(cross,axis1=-1,axis2=-2),c='#34495a',ls=':',lw=1,label='Trag');ax.plot(tf,np.linalg.norm(cross,axis=(1,2)),c='#526779',ls='--',lw=1.6,label='Norma cijelog T');ax.set_ylabel('Dijagonala križnog T');style(ax);ax.ticklabel_format(axis='y',style='sci',scilimits=(-5,-5));ax.legend(loc='upper left',ncol=2,frameon=False,fontsize=8.5)
ax=axs[4];ax.set_title('5  Ista materijalna čestica: zbroj impulsa daje Δu',loc='left',weight='bold',pad=8);idx=np.argmin(abs(tf-4.68));r=fr[idx];C=np.array(r['cum_force'])[:,0,:];du=np.array(r['u'])[0]-np.array(fr[0]['u'])[0];x=np.arange(3)
for j,(lab,c) in enumerate([('Tlak','#037f72'),('Viskoznost','#bc4b24'),('Projekcijski ostatak','#82939e')]):ax.bar(x+(j-1)*.21,C[j],width=.20,color=c,label=lab)
ax.scatter(x+.27,du,color='#142d43',marker='D',s=43,label='Stvarna Δu',zorder=5);ax.axhline(0,color='#748e9c',lw=.7);ax.set_xticks(x,labels=['X','Y','Z']);ax.set_ylabel('Impuls do t=4,68');ax.grid(axis='y',alpha=.2);ax.legend(loc='lower left',ncol=2,fontsize=8.5,frameon=False)
fig.text(.1,.026,'Isti početni uvjet, bez resetiranja. Tlak i viskoznost obračunani vektorski; ostatak projekcije zasebno.',fontsize=9,color='#435b6c')
fig.text(.1,.013,'Numerički pokus na punoj periodičnoj 3DNS; ne predstavlja globalni dokaz regularnosti.',fontsize=9,color='#435b6c')
fig.savefig('DRNAS_jojo_sile_3D.png',dpi=155,bbox_inches='tight',pad_inches=.18)
