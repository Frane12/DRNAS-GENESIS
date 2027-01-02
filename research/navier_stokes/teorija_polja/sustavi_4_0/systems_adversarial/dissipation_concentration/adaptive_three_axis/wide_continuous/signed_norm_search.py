from fractions import Fraction as F
import numpy as np,math,json
from method_limits import check,exp_interval
def dyup(x):
 S=1<<60;return F((x.numerator*S+x.denominator-1)//x.denominator,S)
def sqrtup(x):
 S=1<<60;N=(x.numerator*S*S+x.denominator-1)//x.denominator;m=math.isqrt(N);return F(m+(m*m<N),S)
# Exact triangle bound of time-polynomial spectral coefficient magnitudes, grouped by squared frequency.
def moments(p):
 K,T,B,N=map(int,np.fromfile(p,'<i4',4));u=np.memmap(p,dtype='<i8',mode='r',offset=16,shape=(T,2*K+1,2*K+1,2*K+1,3,2));m={}
 for l in range(T):
  for i,j,k in np.argwhere(np.any(u[l]!=0,axis=(3,4))):
   q=int((i-K)**2+(j-K)**2+(k-K)**2);v=sum(int(a)**2 for a in u[l,i,j,k].flat);r=math.isqrt(v);m[q]=m.get(q,0)+r+(r*r<v)
 return [(sqrtup(F(q)),F(v,1<<B)) for q,v in m.items()]
d=json.load(open('w14_original_residual.json'));doc=json.load(open('weighted_chain.json'));sw=json.load(open('norm_switch.json'))
L2=F(sw['inherited_L2_bound']);W8=F(sw['inherited_W8_bound']);h=F(1,1000);M=moments('w14.bin')
l2res=sum(F(int(s['upper_scaled_integer']),1<<d['interval_scale_bits']) for s in d['sectors']);h3res=F(d['H3']['H3_residual_sq_upper'])
rows=[]
for lam in range(8,49):
 new=sqrtup(W8*W8+(lam**6-8**6)*L2*L2)
 # Signed strain contribution: ||S_hat||F=|p||vhat|/sqrt(2) <=3/4 |p||vhat|.
 # Preserve exact advection energy cancellation and use commutator for velocity-gradient multiplication.
 A=dyup(sum(v*(F(15,4)*p+6*p**2/lam+4*p**3/lam**2+p**4/lam**3) for p,v in M))
 R=sqrtup(h*(h3res+lam**6*l2res))
 c=check(dict(T=str(h),H3=dict(A3_upper=str(A),R3_upper=str(R),initial_H3_bound=str(new))))
 row=dict(lambda_=lam,A_upper=str(A),R_upper=str(R),converted_initial=str(new),bound=c['riccati_H3_bound_display'],status=c['tolerance_status'])
 if c['riccati_H3_bound_exact']:row['carry']=str(dyup(F(c['riccati_H3_bound_exact'])))
 rows.append(row)
# Selection by exact rational carry, NOT display float
valid=[r for r in rows if 'carry' in r];best=min(valid,key=lambda r:F(r['carry']))
json.dump(dict(status=best['status'],best=best,rows=rows,scope='same rejected w14 exact polynomial; no new simulation or error reset'),open('signed_norm_search.json','w'),indent=2);print(best)
