import csv,zipfile,glob,hashlib,io,json,numpy as np
from pathlib import Path
z=zipfile.ZipFile(next(Path('.').glob('*.zip')));assert z.testzip() is None
meta=json.loads(z.read('state.json'));p=next(Path('.').glob('*192x3.csv'));h=z.read('history.csv');assert h.startswith(p.read_bytes())
def load(f):return list(csv.DictReader(f))
a=load(io.TextIOWrapper(z.open('history.csv')));b=load(open(next(Path('.').glob('*256x3.csv'))));
def v(a,k):return np.array([float(r[k]) for r in a]);
def analysis(a):
 t=v(a,'t');Z=v(a,'enstrophy_mean');E=v(a,'energy_mean');P=v(a,'P_mac');D=v(a,'D');Y=v(a,'Y');j=v(a,'J_plus');rate=np.maximum(Y,0)**2/Z**3;last=np.flatnonzero(Y>0)[-1];peak=int(np.argmax(Z));lastpos=last;cross=t[last]+(t[last+1]-t[last])*Y[last]/(Y[last]-Y[last+1]);# use fullnorm Z=2Z_mobile
 J=np.r_[0,np.cumsum((rate[:-1]+rate[1:])*.5*np.diff(t))];L=np.log(np.maximum.accumulate(Z)/Z[0]);M=np.maximum.accumulate(Z);JR=np.zeros_like(J)
 for i in range(1,len(t)):
  dZ=Z[i]-Z[i-1]; frac=np.clip((Z[i]-M[i-1])/max(dZ,1e-300),0,1) if dZ>0 else 0;JR[i]=JR[i-1]+(J[i]-J[i-1])*frac/8
 C=JR/(1+L*L);rpeak=int(np.argmax(C));ip=int(np.argmax(P));id=int(np.argmax(D));
 def sample(i):
  return {k:float(v(a,k)[i]) for k in ['t','energy_mean','enstrophy_mean','P_mac','D','Y','Ydot','Pdot_mac','Ddot','stretch2','pressure_signed','pressure_iso','pressure_aniso','visc_omega','visc_strain','R_center','R_mac','high_E_fraction','high_Z_fraction','h_over_eta','resolution_flag','J_plus','helicity','angular_alignment']}
 return {'N':a[0]['N'],'scene':a[0]['scene'],'nu':a[0]['nu'],'version':a[0]['version'],'initial':sample(0),'rows':len(a),'t_end':t[-1],'Z_peak':sample(peak),'P_peak':sample(ip),'D_peak':sample(id),'last_positive':sample(last),'first_negative':sample(last+1),'cross_interp':cross,'tail_rows':len(t)-1-last,'tail_Y_max':float(Y[last+1:].max()),'tail_J_range':float(np.ptp(j[last+1:])),'J_app':float(J[-1]),'J_full':float(J[-1]/8),'logged_J':float(j[-1]),'J_max_difference':float(np.max(abs(J-j))),'Jr_full_sampled':float(JR[-1]),'C_max':float(C[rpeak]),'C_peak_t':float(t[rpeak]),'C_at_Z_peak':float(C[peak]),'C_drop_pct':float(100*(1-C[peak]/C[rpeak])),'end':sample(len(t)-1),'energy_loss_fraction':float((E[0]-E[-1])/E[0]),'energy_balance_max':float(np.max(abs(v(a,'energy_balance')))), 'Y_P_minus_D_maxerr':float(np.max(abs(Y-(P-D)))), 'peak_window':[sample(i) for i in range(max(0,peak-2),min(len(a),peak+4))]}
x=analysis(a);y=analysis(b)
# compare common time window using interpolation, not rerun or full-field convergence.
T=np.linspace(7.5,9.5,401);A=v(a,'t');B=v(b,'t');compar={}
for k in ['energy_mean','enstrophy_mean','P_mac','D','Y','J_plus','pressure_signed','visc_omega','high_Z_fraction']:
 x1=np.interp(T,A,v(a,k));y1=np.interp(T,B,v(b,k));compar[k]={'max_abs':float(np.max(abs(x1-y1))),'relative_to_max_256':float(np.max(abs(x1-y1))/max(np.max(abs(y1)),1e-300))}
out={'state_meta':meta,'history_ext_prefix':True,'N192':x,'N256':y,'crossing_shift_N256_minus_N192':y['cross_interp']-x['cross_interp'],'J_ratio_N256_over_N192':y['J_app']/x['J_app'],'peak_window_history_comparison':compar}
print(json.dumps(out,indent=2,default=lambda v:v.item()))
