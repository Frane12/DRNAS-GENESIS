from fractions import Fraction as F
import json,math,subprocess as sp,shutil
from method_limits import exp_interval,check
def dyup(x):
 S=1<<60;return F((x.numerator*S+x.denominator-1)//x.denominator,S)
def sqrtup(x):
 S=1<<60;N=(x.numerator*S*S+x.denominator-1)//x.denominator;m=math.isqrt(N);return F(m+(m*m<N),S)
doc=json.load(open('weighted_chain.json'));y=F(doc['results'][0]['residual']['initial_bound'])/512;low=[]
for r in doc['results'][:13]:
 j=r['j'];d=json.load(open('wide36_residual.json' if j==1 else f'w{j}_residual.json'));A=F(r['residual']['A_upper'])/4;h=F(r['h']);R=sqrtup(h*sum(F(int(s['upper_scaled_integer']),1<<d['interval_scale_bits']) for s in d['sectors']));_,e,_=exp_interval(A*h);y=dyup(e*(y+R));low.append(dict(j=j,A0_upper=str(A),R0_upper=str(R),L2_carry=str(y)))
w=F(doc['results'][12]['carry']); lam=32
new=sqrtup(w*w+(lam**6-8**6)*y*y)
# Same exact 14th trial and initial data as previously rejected; only proof norm changes.
shutil.copyfile('w14_residual.json','w14_32_original_residual.json')
sp.run(['python','residual_interval.py','w14_32.bin','1/10000','1/1000',str(6*new),str(new),str(lam)],check=True,stdout=sp.DEVNULL)
d=json.load(open('w14_32_residual.json'));shutil.copyfile('w14_32_residual.json','w14_lambda32_residual.json');shutil.copyfile('w14_32_original_residual.json','w14_32_residual.json')
v=d['weighted'];r=check(dict(T='1/1000',H3=dict(A3_upper=v['A_upper'],R3_upper=v['R_upper'],initial_H3_bound=v['initial_bound'])))
out=dict(old_lambda=8,new_lambda=lam,inherited_L2_bound=str(y),inherited_W8_bound=str(w),converted_W32_bound=str(new),converted_W32_display=float(new),low_norm_history=low,weighted=v,old_rejected_bound=doc['results'][13]['bound'],new_bound=r['riccati_H3_bound_display'],status=r['tolerance_status'],riccati_denominator_lower=r['riccati_denominator_lower'])
if r['riccati_H3_bound_exact']:out['new_carry']=str(dyup(F(r['riccati_H3_bound_exact'])))
json.dump(out,open('norm_switch32.json','w'),indent=2);print({k:v for k,v in out.items() if k!='low_norm_history'})
