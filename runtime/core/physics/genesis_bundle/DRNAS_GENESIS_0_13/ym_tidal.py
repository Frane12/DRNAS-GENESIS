"""YM139 bound for the supplied restricted, normalized geometric objective only."""
import argparse,json
from pathlib import Path
from fractions import Fraction as F
from nhc import digest
from nhc_schema import rational

def run(t):
 if type(t) is not dict or set(t)!={'bound'}:raise ValueError('task')
 b=F(rational(t['bound']));m=F(3,32)
 return {'task_sha256':digest(t),'status':'TIDAL_BOUND_VALID' if b>=m else 'TIDAL_BOUND_COUNTEREXAMPLE','maximum_squared':'3/32','witness_squared':['3/8','3/8','1/4'],'gap':str(b-m)}
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--seconds');p.add_argument('--budget');a=p.parse_args()
 try:print(json.dumps(run(json.loads(Path(a.task).read_text()))))
 except (ValueError,TypeError,KeyError,ArithmeticError):print('{"status":"UNKNOWN"}')
