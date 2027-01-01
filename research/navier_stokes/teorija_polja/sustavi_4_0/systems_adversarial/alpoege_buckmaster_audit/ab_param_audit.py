from fractions import Fraction as Q
import os,json,pathlib,math,collections,hashlib,numpy as np
data=pathlib.Path(os.environ.get('AB_DATA','ab_data'));p=data/'SHA256SUMS'; manifest=[line.split('  ',1) for line in p.read_text().splitlines()]
o=json.load(open(data/'orbit/parameters.json')); f=json.load(open(data/'count/final_parameters.json')); ix=json.load(open(data/'orbit/fields/state/index.json'))
k=o['k'];m=f['par']['m'];radius=list(map(Q,f['radii']));s=list(map(Q,f['s']));rho=list(map(Q,f['rho_shape']));da=list(map(Q,o['da']));U=[list(map(Q,row)) for row in o['U']]
omega=Q(float.fromhex(ix['beta_c']))/2;delta=sum(m*abs(a)*r for a,r in zip(da,radius));kap=2*delta; kap0=min(Q(o['kappa_bound']),Q(f['kappa_bound']))
tau=Q(f['par']['tau_max']);tn=Q(f['par']['tau']);tl=list(map(Q,f['par']['tl']));tlpi=list(map(Q,f['par']['tl_xpi']));lo,hi=map(Q,f['Omega1_interval'])
F2=sum((sum(U[l][i]*U[l][j] for l in range(k))-(1 if i==j else 0))**2 for i in range(k) for j in range(k))
tests=dict(k_and_m=k==48 and m==19,parameters_dim=len(radius)==len(rho)==len(s)==len(da)==len(U)==k and all(len(row)==k for row in U),same_s=s==list(map(Q,o['s'])),positive_radius=min(radius)>0,positive_rho=min(rho)>0,scale_nonzero=all(x!=0 for x in s),partition=f['J_a']==list(range(1,k+1)) and not f['J_s'],kappa=kap<=kap0,omega_positive=omega>delta,omega_interval=lo<=omega-delta and omega+delta<=hi,stated_omega=Q('17.4245481')<=omega-delta and omega+delta<=Q('17.4245483'),frame=F2<1,tau=0<tn<=tau and min(tl)>0 and max(tl)<=tau*(1+Q(1,2**19)),tau_projected=bool(len(tl)==len(tlpi) and min(tlpi)>0),level_count=f['par']['ls']==len(tl)-1,constants=Q(f['par']['c'])==Q(3,50) and Q(f['par']['c_mu'])==Q(1,10) and Q(f['par']['t'])==1000 and Q(f['par']['mu'])==1 and Q(f['par']['w0'])==Q(39,50) and tau==400,
zero_lambda_center=all(Q(x)==0 for x in o['lambdabar_0']))
for name in ['breaks_t','breaks_x']:
 b=[float.fromhex(x) for x in f[name]];tests[name]=b[0]==0 and b[-1]==1 and all(math.isfinite(x) for x in b) and all(a<c for a,c in zip(b,b[1:]))
r=dict(tests=tests,k=k,m=m,kappa=float(kap),kappa_bound=float(kap0),omega_center=float(omega),omega_half_width=float(delta),box_interval=[float(omega-delta),float(omega+delta)],count_interval=[float(lo),float(hi)],period_center=2*math.pi/float(omega),frame_frobenius=math.sqrt(float(F2)),tau_nominal=float(tn),tau_max=float(tau),tau_rows_max=float(max(tl)),tau_projected_max=float(max(tlpi)),min_radius=float(min(radius)),max_radius=float(max(radius)),min_s=float(min(s)),manifest_count=len(manifest),manifest_unique=len(set(p for h,p in manifest)),port_count=sum(p.startswith('count/ports/') for h,p in manifest),hold_count=sum(p.startswith('count/holds/') for h,p in manifest))
print(json.dumps(r,indent=2));json.dump(r,open('ab_param_audit.json','w'),indent=2)
