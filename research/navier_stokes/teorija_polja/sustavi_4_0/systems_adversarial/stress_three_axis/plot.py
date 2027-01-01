import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
D=Path(__file__).parent
x=json.load(open(D/'stress_results.json'));z=x['runs']
fig,ax=plt.subplots(2,2,figsize=(11,8),layout='constrained')
fig.suptitle('DRNAS | Stress test pune 3DNS: isti fluid, različita kvadratura',fontsize=15,fontweight='bold')
for key,label,clr,style in [('n13_k6_adv_e.05','Advektivni, N=13 (alias)','#c44423','-'),('n13_k6_adv_e.05_half','Advektivni, pola koraka','#c44423','--'),('n13_k6_rot_e.05','Rotacijski, N=13','#e5a331','-'),('n19_k6_rot_e.05','Rotacijski, N=19 (ispravno)','#087e83','-'),('n19_k6_adv_e.05','Advektivni, N=19 (ispravno)','#153b59',':')]:
 r=z[key]['rows'];t=[d['t'] for d in r];ax[0,0].plot(t,[d['E']/r[0]['E'] for d in r],label=label,c=clr,ls=style,lw=2)
ax[0,0].set_title('A  Perturbacija Beltramijeva polja, ε = 0,05');ax[0,0].set_ylabel('E/E₀');ax[0,0].legend(fontsize=8);ax[0,0].axhline(1,color='gray',lw=.8)
for key,label,clr,style in [('k5_n25_adv','Adv N25 (alias)','#c44423','-'),('k5_n25_adv_half','Adv N25 dt/2','#c44423','--'),('k5_n25_rot','Rot N25 (alias)','#e5a331','-'),('k5_n37_adv','Adv N37','#153b59',':'),('k5_n37_rot','Rot N37','#087e83','-'),('k5_n49_rot','Rot N49','#7454a2','-')]:
 r=z[key]['rows'];t=[d['t'] for d in r];ax[0,1].plot(t,[d['Z']/r[0]['Z'] for d in r],label=label,c=clr,ls=style,lw=2)
for k,n in [('native80',80),('native112',112)]:
 if k in x['native']:
  r=x['native'][k]['rows'];ax[0,1].plot([d['t'] for d in r],[d['Z']/r[0]['Z'] for d in r],label=f'Native rot {n}³',lw=2)
ax[0,1].set_yscale('log');ax[0,1].set_ylabel('Z/Z₀ (log)');ax[0,1].set_title('B  K5, neforsirano, ν=10⁻⁵');ax[0,1].legend(fontsize=7)
r=x['same_state'];t=[d['t'] for d in r]
for i,form,c in [(0,'adv','#c44423'),(0,'rot','#e5a331'),(1,'adv','#153b59'),(1,'rot','#087e83')]:
 ax[1,0].semilogy(t,[max(d['rows'][i][form+'_ref_error'],1e-18) for d in r],marker='o',label=f"{form} N{r[0]['rows'][i]['N']}",color=c)
ax[1,0].set_title('C  Ista stanja: vektorski RHS prema N49');ax[1,0].set_ylabel('Relativna L² greška');ax[1,0].legend(fontsize=8)
for j,c in enumerate(['#087e83','#c44423','#7454a2']):
 ax[1,1].plot(t,[d['rows'][-1]['pressure_axis'][j] for d in r],label='XYZ'[j],color=c,marker='o')
ax[1,1].set_title('D  Puni Hessian: −ωᵢ(Hω)ᵢ (N49)');ax[1,1].set_ylabel('Tlačni doprinos DₜP, prostorni prosjek');ax[1,1].axhline(0,color='gray',lw=.8);ax[1,1].legend()
for a in ax.flat:a.set_xlabel('Vrijeme t');a.grid(alpha=.2)
fig.savefig(D/'DRNAS_stress_troosno.png',dpi=180)
