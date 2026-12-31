"""Plot measured data only. Times here always use the unscaled clock."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from blocks import Path,pd,np,json
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.spines.left':False,'axes.spines.bottom':False,'axes.titleweight':'bold',
                     'axes.labelcolor':'#13304a','text.color':'#13304a','xtick.color':'#3e5b72','ytick.color':'#3e5b72'})
r={(d['name'],d['scale']):d for d in json.loads(Path('histories.json').read_text())}
n='quickBtime'
a=r[n,1]; b=a['blocks'][1]; c=r[n,.005]['blocks'][1]
d=pd.read_csv('data/'+n+'.csv')
t=d.t.to_numpy()
z=d.Z.to_numpy()/d.Z.iloc[0]
h=d.Y.to_numpy()/(2*d.Z.to_numpy()**2)
f=d.F0.to_numpy()
front=a['Y_zeros'][1],a['front_rejoins'][1]
navy,teal,red,gold='#17476a','#00736a','#b54531','#fff0d6'
fig,ax=plt.subplots(3,1,figsize=(10.5,8),sharex=True)
fig.subplots_adjust(left=.095,right=.96,top=.83,hspace=.41,bottom=.13)
fig.text(.087,.94,'Četiri udvostručenja s povratkom ispod rekorda',size=18,weight='bold')
fig.text(.087,.89,'T³   /   quickBtime   /   J = 2   /   žuto označava vrijeme ispod prethodnog rekorda',size=11)
for q in ax:
    q.axvspan(*front,color=gold,lw=0)
    q.grid(axis='y',color='#d4e0e5',lw=.6)
    for x in [b['start'],b['end']]:q.axvline(x,color=navy,lw=1,ls=':')
    q.tick_params(length=0,pad=6)
    q.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:g}'.replace('.',',')))
ax[0].plot(t,np.maximum.accumulate(z),color=navy,ls='--',label='Tekući rekord')
ax[0].plot(t,z,color=teal,lw=2,label='Z / Z₀')
ax[0].set_title('Enstrofija i prethodni maksimum',loc='left',size=12)
ax[0].set_yticks([4,8,12,16])
ax[0].legend(loc='lower right',bbox_to_anchor=(.94,0),ncol=2,frameon=False)
ax[1].plot(t,h,color=navy,lw=2)
ax[1].axhline(0,color='#65879c',lw=.8)
ax[1].axhline(.05,color=red,lw=1,ls='--')
ax[1].text(10.,.054,'prag 0,05',color=red)
ax[1].set_ylim(-.009,.095)
ax[1].set_title('H se obnavlja prije povratka Z na rekord',loc='left',size=12)
inset=ax[1].inset_axes([.32,.42,.36,.57])
inset.axvspan(*front,color=gold,lw=0)
inset.plot(t,1000*h,color=navy,lw=1.6)
inset.axhline(0,color='#65879c',lw=.8)
inset.set_xlim(7.7,13.05)
inset.set_ylim(-1.5,2.7)
inset.set_yticks([-1,0,1,2])
inset.set_xticks([8,10,12])
inset.set_ylabel('1000 H',fontsize=8)
inset.tick_params(length=0,pad=2,labelsize=8)
inset.spines['bottom'].set_visible(True)
inset.spines['bottom'].set_color('#c5d0d5')
inset.text(8.15,1.7,'Uvećani dio',size=8,color=navy)
ax[2].set_title('Neto nelinearni primitak kinetičke energije ispod |k| = 2',loc='left',size=12)
ax[2].fill_between(t,0,f,where=f>0,color=teal,interpolate=True)
ax[2].fill_between(t,0,f,where=f<0,color=red,interpolate=True)
ax[2].axhline(0,color=navy,lw=.6)
ax[2].set_xlim(2.35,13.3)
ax[2].set_xticks(range(3,14))
ax[2].set_xlabel('Vrijeme u izvornom pokusu')
fig.text(.095,.023,'Točkaste linije označavaju drugi i četvrti doseg. Integrali uključuju cijeli prefiks od t = 0.',size=10)
fig.savefig('quick.png',dpi=165,facecolor='white')
