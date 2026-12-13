import json, numpy as np
from pathlib import Path
ROOT=Path(__file__).parent

def analyze(a):
 t=np.array([r['t'] for r in a['records']]); F=np.array([r['F'] for r in a['records']]); Q=np.array([r['Q'] for r in a['records']]); K=np.array(a['cuts']); nu=a['nu']; e=np.column_stack((F[:,:-1]-F[:,1:],F[:,-1]))
 def interp(x,arr):
  j=np.clip(np.searchsorted(t,x)-1,0,len(t)-2); w=(x-t[j])/(t[j+1]-t[j]); return (1-w)*arr[j]+w*arr[j+1]
 def cycle(y):
  p=int(np.argmax(y)); h=y[p]/2; l=np.flatnonzero(y[:p]<h); r=np.flatnonzero(y[p+1:]<h)
  s=float(t[l[-1]]+(h-y[l[-1]])*(t[l[-1]+1]-t[l[-1]])/(y[l[-1]+1]-y[l[-1]])) if len(l) else 0.
  if len(r):
   j=p+1+r[0]; z=float(t[j-1]+(h-y[j-1])*(t[j]-t[j-1])/(y[j]-y[j-1]))
  else: z=float(t[-1])
  return dict(peak=float(y[p]),peak_t=float(t[p]),start=s,end=z,lifetime=z-s,censored=not(len(l) and len(r)))
 cs=[cycle(e[:,j]) for j in range(1,len(K))]; s=min(c['start'] for c in cs); z=max(c['end'] for c in cs); dq=interp(z,Q)-interp(s,Q); df=interp(z,F)-interp(s,F); j=1
 I=float(dq[2,j]); O=float(dq[3,j]); V=float(nu*dq[1,j]); occ=float(dq[4,j]); delta=float(df[j]); shells=[]
 for l in range(j,len(K)):
  ds=(dq[:,l]-dq[:,l+1]) if l+1<len(K) else dq[:,l]
  shells.append(dict(K=int(K[l]),diss=float(nu*ds[1]),occupancy=float(ds[4]),net_in=float(dq[0,l]),net_out=float(dq[0,l+1]) if l+1<len(K) else 0.,balance=float(df[l]-(df[l+1] if l+1<len(K) else 0)-ds[0]+nu*ds[1])))
 return dict(n=a['n'],nu=nu,dt=a['dt'],T=a['T'],cycles=cs,chain_start=s,chain_end=z,chain_lifetime=z-s,censored=any(c['censored'] for c in cs),input=I,backflow=O,diss=V,delta_storage=delta,initial_storage=float(interp(s,F)[j]),final_storage=float(interp(z,F)[j]),balance=I-O-V-delta,occupancy=occ,effective_lifetime=occ/float(np.max(F[:,j])),internal_gross_forward=[float(x) for x in dq[2,j+1:]],internal_gross_backward=[float(x) for x in dq[3,j+1:]],shells=shells,max_tail_time_balance_error=a['max_tail_time_balance_error'],max_shell_algebra_error=a['max_shell_algebra_error'])
if __name__=='__main__':
 old=json.load(open(ROOT/'DRNAS_BLOCK_CLOSURE06_results.json')); out=[analyze(a) for a in old];
 import sys
 if '--rerun' in sys.argv:
  from DRNAS_BLOCK_CLOSURE06 import run
  a=run(24,.03,.04,T=12,preload=False)
  (ROOT/'DRNAS_BLOCK_CLOSURE07_raw.json').write_text(json.dumps(a))
 else:
  a=json.loads((ROOT/'DRNAS_BLOCK_CLOSURE07_raw.json').read_text())
 out.append(analyze(a))
 p=ROOT/'DRNAS_BLOCK_CLOSURE07_results.json'; p.write_text(json.dumps(out,indent=2)); print(json.dumps(out),flush=True)
