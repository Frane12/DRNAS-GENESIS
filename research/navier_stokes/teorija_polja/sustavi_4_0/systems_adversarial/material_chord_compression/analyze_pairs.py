import json,sys,numpy as np
from pathlib import Path
from scipy.integrate import simpson

def calc(path):
 d=json.load(open(path));r=d['rows'];t=np.array([v['t'] for v in r]);D=np.array([v['d'] for v in r]);B=np.array([v['beta'] for v in r]);bi=np.array([v['beta_axis'] for v in r]);bp=np.array([v['beta_axis_prime'] for v in r]);act=np.array([v['acc_axis'] for v in r]);T=np.array([v['turn_sq_axes'] for v in r]);o={'N':d['spec']['N'],'dt':d['spec']['dt'],'sample':d['spec']['sample'],'last_t':float(t[-1]),'pairs':d['pairs'],'distances':{'d0':D[0].tolist(),'min':D.min(0).tolist(),'tmin':t[D.argmin(0)].tolist(),'last':D[-1].tolist()},'checks':{k:max(float(np.max(abs(np.array(v['line'][0][k])))) for v in r) for k in ('beta_residual','pressure_residual','visc_residual')},'intervals':{}}
 for a,b in [(0,.275),(.275,.5),(0,.5),(.25,.3)]:
  if t[-1]<b-1e-10:continue
  sl=(t>=a-1e-10)&(t<=b+1e-10);tt=t[sl];I=lambda v:simpson(v[sl],x=tt,axis=0);log=np.log(D[sl][0]/D[sl][-1]);biI=I(bi);db=B[sl][-1]-B[sl][0];P=I(act).sum(2);turn=I(T).sum(1);beta2=I(B**2);rhs=P.sum(0)+turn-beta2
  # also maintain component acceleration identity, not a second energy account
  ax_rhs=I(bp);o['intervals'][f'{a:g}:{b:g}']={'log_compression':log.tolist(),'compression_axis':(-biI).tolist(),'log_quad_error':(log+biI.sum(1)).tolist(),'delta_beta':db.tolist(),'pressure_visc_projection':P.tolist(),'acc_axis_integrals':I(act).tolist(),'turn_integral':turn.tolist(),'beta_square_integral':beta2.tolist(),'beta_balance_error':(db-rhs).tolist(),'beta_axis_delta':(bi[sl][-1]-bi[sl][0]).tolist(),'beta_axis_rate_integral':ax_rhs.tolist(),'beta_axis_quadrature_error':(bi[sl][-1]-bi[sl][0]-ax_rhs).tolist()}
 return o
if __name__=='__main__':print(json.dumps({Path(p).stem:calc(p) for p in sys.argv[1:]},indent=2))
