"""YM128 algebraic parameters for the normalized positive Poisson heat-kernel mixture."""
from fractions import Fraction as F
from nhc import digest
from nhc_schema import rational
import argparse,json
from pathlib import Path

def run(t):
 if type(t) is not dict or set(t)!={'jumps'} or type(t['jumps']) is not list or len(t['jumps'])>16:raise ValueError('task')
 mean=F(0);variance=F(0);positive=True
 for row in t['jumps']:
  if type(row) is not list or len(row)!=2:raise ValueError('jump')
  b,h=map(lambda x:F(rational(x)),row);mean+=b*h;variance+=b*h*h;positive=positive and b>0 and h>0
 a=1-mean;claim='STATIC_MIXTURE_PARAMETERS_VALID' if a>0 and positive else 'STATIC_MIXTURE_PARAMETERS_INVALID'
 return {'task_sha256':digest(t),'status':claim,'a':str(a),'formal_mean':'1','formal_variance':str(variance)}
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--seconds');p.add_argument('--budget');a=p.parse_args()
 try:print(json.dumps(run(json.loads(Path(a.task).read_text()))))
 except (ValueError,TypeError,KeyError,ArithmeticError):print('{"status":"UNKNOWN"}')
