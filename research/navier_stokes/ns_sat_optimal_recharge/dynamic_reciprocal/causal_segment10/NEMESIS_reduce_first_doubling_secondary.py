#!/usr/bin/env python3
"""Read only existing rejected numerical first-doubling archives. No grid evolution."""
import csv,json,pathlib,numpy as np,sys
def variation(v):
 d=np.diff(v)
 return dict(initial=float(v[0]),final=float(v[-1]),signed=float(v[-1]-v[0]),up=float(np.maximum(d,0).sum()),down=float(np.minimum(d,0).sum()),defect=float(d.sum()-(v[-1]-v[0])))
def data(p):
 x=np.load(p);return x['k'],x['u']
def spectral(p):
 k,u=data(p);l=(k*k).sum(axis=1);r=np.sqrt(l);w=np.where(k[:,2]>0,2.,1.);q=w*l*l*np.sum(abs(u)**2,axis=0);qn=q.sum()
 cuts=[45,48,50,53,55,57,60,61,62,63,64,65,66,67,68,69,70,71,72]
 tail={str(c):float(np.sqrt(q[r>c].sum()/qn)) for c in cuts}
 shells=[]
 for c in range(45,74):
  b=float(np.sqrt(q[(r>=c)&(r<c+1)].sum()/qn))
  shells.append((c,b))
 # Fit only amplitude of actual shell mass away from cutoff; extrapolation heuristic, not certified.
 fits=[]
 for lo,hi in [(48,62),(50,67),(55,68),(57,70)]:
  rr=np.array([i for i,v in shells if lo<=i<=hi and v>0]);ss=np.array([np.log(v) for i,v in shells if lo<=i<=hi and v>0])
  slope,intercept=np.polyfit(rr,ss,1)
  # Sum-squared geometric shell estimate; only predicts omitted shell amplitude.
  radii=[c for c in range(70,121) if slope<0 and np.exp(intercept+slope*c)/np.sqrt(1-np.exp(2*slope))<1e-6]
  fits.append(dict(lo=lo,hi=hi,slope=float(slope),intercept=float(intercept),first_cut_heuristic=min(radii) if radii else None))
 return dict(tail_H2=tail,shell_H2=shells,decay_fits=fits,max_r=float(r.max()))
def split_error(p,q):
 k,u=data(p);K,v=data(q);i={tuple(a):n for n,a in enumerate(k)};j={tuple(a):n for n,a in enumerate(K)}
 same=set(i)&set(j);add=set(j)-set(i);diff=out=norm=0.
 for a in j:
  l=sum(x*x for x in a);w=2 if a[2]>0 else 1;vv=v[:,j[a]];norm+=w*l*l*float(np.vdot(vv,vv).real)
  if a in same:
   d=vv-u[:,i[a]];diff+=w*l*l*float(np.vdot(d,d).real)
  else:out+=w*l*l*float(np.vdot(vv,vv).real)
 return dict(common_H2=float(np.sqrt(diff/norm)),extra_H2=float(np.sqrt(out/norm)),combined=float(np.sqrt((diff+out)/norm)))
def main():
 p=pathlib.Path(sys.argv[1]);out={}
 for tag in ['N192-primary','N192-half','N224-spatial']:
  d=p/tag;rr=list(csv.DictReader(open(d/'signed_history.csv')))
  def col(s):return np.array([float(r[s]) for r in rr])
  t=col('t');O,T,H,OT,OH,TH=[col(x) for x in ['gram_old','gram_transition','gram_high','gram_old_transition','gram_old_high','gram_transition_high']]
  total=O+T+H+2*(OT+OH+TH);fresh=T+H+2*TH
  js={k:float(np.trapezoid(col(k),x=t)) for k in ['J','J_old','J_transition','J_high','low','high']}
  out[tag]=dict(scope='strictly rejected native stage, no R3 inference',samples=len(rr),Gram=dict(old=variation(O),transition=variation(T),high=variation(H),twice_old_transition=variation(2*OT),twice_old_high=variation(2*OH),twice_transition_high=variation(2*TH),fresh=variation(fresh),total=variation(total),joint_delta_defect=float(np.diff(total).sum()-sum(np.diff(x).sum() for x in [O,T,H,2*OT,2*OH,2*TH]))),J=js,temporal_regen=dict(diagonal=float(col('diag').sum()),positive_cross=float(np.maximum(col('cross'),0).sum()),negative_cross=float(np.minimum(col('cross'),0).sum()),positive_old_cross=float(np.maximum(col('old_cross'),0).sum()),negative_old_cross=float(np.minimum(col('old_cross'),0).sum())))
 out['spectral_estimate_N224_terminal']=spectral(p/'N224-spatial'/'terminal.npz')
 out['matched_spatial_split_terminal']=split_error(p/'N192-primary'/'terminal.npz',p/'N224-spatial'/'terminal.npz')
 out['warning']='Spectral fits from finite native polynomial are heuristic; no omitted >73 modes measured by them. No resolution promotion or new evolution.'
 print('NEMESIS_EXISTING_GRAM_AND_TAIL',json.dumps(out),flush=True);pathlib.Path('secondary.json').write_text(json.dumps(out,indent=2,sort_keys=True))
if __name__=='__main__':main()
