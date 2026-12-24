import csv,glob,json,hashlib,numpy as np
out=[]
for p in sorted(glob.glob('git_csv/*.csv')):
 with open(p) as f:a=list(csv.DictReader(f));v=lambda k:np.array([float(x[k]) for x in a]);t=v('t');Y=v('Y');Z=v('enstrophy_mean');E=v('energy_mean');j=v('J_plus');rate=np.maximum(Y,0)**2/Z**3;J=np.trapezoid(rate,t);pos=Y>0;start=np.flatnonzero(pos & ~np.r_[False,pos[:-1]]);end=np.flatnonzero(pos & ~np.r_[pos[1:],False]);ep=[]
 for x,y in zip(start,end):
  L=max(0,x-1);R=min(y+1,len(t)-1);ep.append(dict(t_start=float(t[x]),t_last_positive=float(t[y]),dJ_app=float(j[R]-j[L]),E_loss=float(E[L]-E[R]),max_H=float(Y[x:y+1].max())))
 peak=int(np.argmax(Z));last=int(end[-1]);out.append(dict(path=p,sha256=hashlib.sha256(open(p,'rb').read()).hexdigest(),N=a[0]['N'],scene=a[0]['scene'],nu=a[0]['nu'],seed_id=a[0]['seed_id'],perturbation=a[0]['perturbation'],dt_divisor=a[0].get('dt_divisor'),version=a[0]['version'],rows=len(a),T=float(t[-1]),Zpeak=float(Z[peak]),t_peak=float(t[peak]),t_last_positive=float(t[last]),t_cross_interp=float(t[last]+(t[last+1]-t[last])*Y[last]/(Y[last]-Y[last+1])) if last+1<len(t) else None,tail_rows=len(t)-1-last,tail_J_range=float(np.ptp(j[last+1:])) if last+1<len(t) else None,J_app_recalc=float(J),J_app=float(j[-1]),J_full=float(J/8),Jdiff=float(J-j[-1]),episodes=ep,resolution_at_peak=a[peak]['resolution_flag'],highZ_at_peak=a[peak]['high_Z_fraction']))
print(json.dumps(out,indent=2))
