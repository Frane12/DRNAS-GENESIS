"""YM55 local curvature components with D=partial-i*g*A and T=sigma/2."""
from fractions import Fraction as F
import argparse,json
from pathlib import Path
from nhc import digest
from nhc_schema import rational

def vec(v):
 if type(v) is not list or len(v)!=3:raise ValueError('vector')
 return list(map(lambda x:F(rational(x)),v))
def run(t):
 if type(t) is not dict or set(t)!={'A_mu','A_nu','d_mu_A_nu','d_nu_A_mu','g'}:raise ValueError('task')
 a,b,p,q=(vec(t[k]) for k in ('A_mu','A_nu','d_mu_A_nu','d_nu_A_mu'));g=F(rational(t['g']))
 if g==0:raise ValueError('nonzero g required')
 cross=[a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3)]
 f=[str(x-y+g*z) for x,y,z in zip(p,q,cross)]
 return {'task_sha256':digest(t),'status':'SU2_LOCAL_CURVATURE','components':f}
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--seconds');p.add_argument('--budget');a=p.parse_args()
 try:print(json.dumps(run(json.loads(Path(a.task).read_text()))))
 except (ValueError,TypeError,KeyError,ArithmeticError):print('{"status":"UNKNOWN"}')
