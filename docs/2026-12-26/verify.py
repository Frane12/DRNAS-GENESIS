"""Check the published summaries and optionally regenerate the figures."""
from pathlib import Path
from fractions import Fraction as F
import json, sys, math
root = Path(__file__).resolve().parent
d = json.loads((root/'evidence.json').read_text())
p = d['51961746119']
x = [F(0)]
for interval in p['intervals']:
    assert interval['status']=='accepted_recenter' and F(interval['start']['exact'])==x[-1]
    x.append(F(interval['end']['exact']))
    assert x[-1]>x[-2]
assert len(x)==39 and x[-1]==F(79,400) and x[32]==F(1884,10000)
rows = [s.split() for s in d['160672829238'] if s.startswith('DYNAMIC_SEGMENT_PASS ')]
assert len(rows)==38
for i,row in enumerate(rows):
    assert int(row[1])==i and int(row[2])==10000*x[i+1]
a,b=d['51963391715'],d['160663373857']
assert list(a[k] for k in ('positive','negative','undecided'))==[557,0,1327]
assert b['actual_Gamma_signs']==dict(positive=1884,negative=0,undecided=0)
assert len(b['segments'])==32
for i,s in enumerate(b['segments']):
    assert s['positive']==10000*(x[i+1]-x[i]) and s['segment']==i
for mask in ('1','1/2'):
    z=b['totals'][mask]['J_over_AX']
    assert [F(v['exact']) for v in z['signed']]==[F('0.04406566592692'),F('0.04543071723418')]
    assert all(F(v['exact'])==0 for v in z['negative_magnitude'])
for i,k in enumerate(['160673011942','160673012211','160673012207','160673012167']):
    m=d[k]
    assert (m['first_index'],m['last_index_exclusive'])==(471*i,471*(i+1))
    assert m['counts']['upper_winner']['mixed']==471 and m['counts']['improved_prior']==0
    assert m['counts']['actual_dominance']['undecided']==471
t=d['51964777703']
assert math.isclose(t['r'],-t['J']/t['ellP'],abs_tol=1e-14)
for v in t['two_scales']:
    assert abs(sum(v['rprime_terms'])-v['rprime'])<1e-12
assert abs(t['two_scales'][0]['rprime']-t['two_scales'][1]['rprime'])<1e-12
assert d['51963206438']['negative_inner']==41
print('PASS | 38 / 1975 | 32 / 1884 | 4 x 471 | tangent x 2 | N384 half')
if '--plots' not in sys.argv:
    sys.exit()
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
mpl.rcParams.update({'font.size':12,'svg.fonttype':'none','svg.hashsalt':'drnas26','font.family':'DejaVu Sans'})
ink,teal,red,gray='#112e43','#00796d','#b54028','#cfdae3'
def canvas(title,sub):
    fig=plt.figure(figsize=(10,3.8))
    fig.text(.04,.88,title,fontsize=18,weight='bold',color=ink)
    fig.text(.04,.79,sub,fontsize=12,color='#435c70')
    ax=fig.add_axes([.19,.16,.74,.54])
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=8,colors=ink)
    return fig,ax
def save(f,name):
    f.savefig(root/(name+'.svg'),metadata={'Date':None})
    f.savefig(root/(name+'.png'),dpi=85)
f,ax=canvas('P4   /   Doseg periodičkog nastavka','Svaka točka označava kraj jednog prihvaćenog segmenta. Vodoravna os prikazuje redni broj.')
ax.set_position([.13,.16,.81,.54])
ax.set_axisbelow(True)
ax.grid(axis='y',color='#e4eaef')
ax.plot(range(1,39),list(map(float,x[1:])),color=teal,marker='o',ms=4)
ax.set_xticks([1,5,10,15,20,25,30,35,38])
ax.set_yticks([0,.05,.1,.15,.2],['0','0,05','0,10','0,15','0,20'])
ax.set_ylabel('Vrijeme t')
ax.set_xlim(0,39)
ax.set_ylim(0,.222)
for i,offset in [(32,-44),(38,-26)]:
    ax.annotate(str(float(x[i])).replace('.',','),(i,x[i]),xytext=(-16,offset),textcoords='offset points',ha='center',color=ink,arrowprops=dict(arrowstyle='-',color=ink))
save(f,'p4')
f,ax=canvas('Predznak Γ   /   Ista 1.884 mikrointervala','Periodički P4 do t = 0,1884   ·   Nijedan negativan interval u obje provjere')
ax.barh([1,0],[1884,1884],color=gray,height=.6)
ax.barh([1,0],[557,1884],color=teal,height=.6)
ax.set_yticks([1,0],['Izvorno','Profinjeno'])
ax.set_xticks([])
ax.set_xlim(0,1884)
for xx,y,s,c in [(278,1,'557 pozitivnih','white'),(1220,1,'1.327 neodlučenih',ink),(942,0,'1.884 pozitivnih','white')]:
    ax.text(xx,y,s,ha='center',va='center',weight='bold',color=c)
save(f,'gamma')
f,ax=canvas('Ekstremno polje   /   Zašto omjer r raste?','N384   ·   t = 0,08635   ·   Doprinosi derivaciji r′ u Galerkinovu modelu')
vals=t['two_scales'][0]['rprime_terms']+[t['two_scales'][0]['rprime']]
ax.set_position([.20,.1,.76,.60])
ax.axvline(0,color=ink,lw=1)
ax.barh([3,2,1,0],vals,color=[red,teal,teal,ink],height=.56)
ax.set_xlim(-82,60)
ax.set_yticks([3,2,1,0],['Član s G′A','Član s ℓ′','Član s P′','Zbroj r′'])
ax.set_xticks([])
for i,v in enumerate(vals):
    ax.text(v+(2 if v>0 else -2),3-i,format(v,'+.6f').replace('.',','),ha='left' if v>0 else 'right',va='center',color=ink)
save(f,'tangent')
