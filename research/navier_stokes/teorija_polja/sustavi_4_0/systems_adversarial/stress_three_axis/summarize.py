import os,json,glob
from pathlib import Path
import numpy as np
from audit import embed,Grid
D=Path(__file__).parent
files=sorted(D.glob('n*_k*_*.json'))+sorted(D.glob('k5_n*.json'))
allruns={p.stem:json.loads(p.read_text()) for p in files}
natives={}
for k in ('native80','native112'):
 p=D/k/'run.json'
 if p.exists():natives[k]=json.loads(p.read_text())
cmp={}
for e in ['.005','.05','.2']:
 a=np.load(D/f'n13_k6_rot_e{e}.npz')['v'];b=np.load(D/f'n19_k6_rot_e{e}.npz')['v'];c=np.load(D/f'n19_k6_adv_e{e}.npz')['v'];g=Grid(19,6)
 cmp[e]=dict(aliased_rot_error=float(np.linalg.norm(embed(a,g)-b)/np.linalg.norm(b)),correct_adv_rot_error=float(np.linalg.norm(c-b)/np.linalg.norm(b)))
for pa,pb in [('k5_n37_adv','k5_n37_rot'),('n19_k6_rot_e.05','n19_k6_rot_e.05_half')]:
 a=np.load(D/(pa+'.npz'))['v'];b=np.load(D/(pb+'.npz'))['v'];cmp[pa+' vs '+pb]=float(np.linalg.norm(a-b)/np.linalg.norm(b))
fits={}
for k in ('k5_n25_adv','k5_n25_adv_half','k5_n25_rot','k5_n37_rot','k5_n49_rot'):
 r=[a for a in allruns[k]['rows'] if .4<=a['t']<=.553];t=np.array([a['t'] for a in r]);y=1/np.array([a['omega_max'] for a in r]);a,b=np.polyfit(t,y,1)
 fits[k]=dict(t=t.tolist(),inverse_omega=y.tolist(),intercept=float(b),slope=float(a),T_pred=float(-b/a),R2=float(1-np.sum((y-a*t-b)**2)/np.sum((y-y.mean())**2)))
axes={str(n):json.loads((D/f'native_axis{n}.json').read_text()) for n in (80,112) if (D/f'native_axis{n}.json').exists()}
out=dict(runs=allruns,comparisons=cmp,fits=fits,native_axes=axes,same_state=json.loads((D/'same_state_audit.json').read_text()),native=natives)
(D/'stress_results.json').write_text(json.dumps(out,separators=(',',':')))
