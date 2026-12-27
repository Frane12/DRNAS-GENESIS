"""Generate compact comparison directly from native and audit logs of existing N224 run."""
import json,csv,sys
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
data=json.loads(p.read_text())
rows=[]
for lane,d in data.items():
    for a,b in zip(d['native'],d['audit'],strict=True):
        assert abs(a['t']-b['t'])<1e-14
        rows.append(dict(lane=lane,**a,**{k:v for k,v in b.items() if k!='t'}))
with (out/'N224-matched-signed-audit.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
fig,ax=plt.subplots(2,2,figsize=(11,7),layout='constrained')
styles={'primary':'-','half':'--'}
for lane,d in data.items():
    a=d['native'];b=d['audit'];t=[r['t'] for r in a];style=styles[lane]
    ax[0,0].plot(t,[r['H'] for r in a],style,label=lane)
    ax[0,1].plot(t,[r['tail'] for r in a],style,label=lane)
    for key,label,c in [('F0','F₀','tab:blue'),('gradient_B0_norm2','joint gradient','tab:green'),('gram_anisotropic_norm2','Gram anisotropy','tab:orange')]:
        ax[1,0].plot(t,[r[key]/b[0][key] for r in b],style,color=c,label=f'{label} ({lane})')
    ax[1,1].plot(t,[r['remaining_visc_after_quarter']/b[0]['remaining_visc_after_quarter'] for r in b],style,color='tab:purple',label=f'retained mixed response ({lane})')
    ax[1,1].plot(t,[r['H']/a[0]['H'] for r in a],style,color='tab:red',label=f'H ({lane})')
ax[0,0].set(title='H = P − D (still positive)',ylabel='H')
ax[0,1].axhline(1e-4,color='black',linestyle=':',label='spectral guard')
ax[0,1].set(title='Dissipation-weighted spectral tail',yscale='log',ylabel='tail fraction')
ax[1,0].set(title='Raw storage and gradient, normalized at anchor',ylabel='ratio')
ax[1,1].set(title='Actual reaction vs production surplus',ylabel='ratio')
for a in ax.ravel():a.set_xlabel('physical time');a.grid(alpha=.22);a.legend(fontsize=7)
fig.suptitle('DRNAS N224 same-field continuation, ν=10⁻⁸ — temporal control only',fontsize=15)
fig.savefig(out/'N224-matched-signed-audit.png',dpi=180)
print(len(rows),out)
