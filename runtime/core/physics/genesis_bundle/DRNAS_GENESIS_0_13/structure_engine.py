"""Source-bound structure detector: exact verification is always separate via NHC."""
import argparse,json,time
from pathlib import Path
from nhc import digest,strict_json
from physics_structure import discover,balances,components
from structure_domain import task

def run(t,seconds=20,budget=2000):
    rows,mode,names=task(t);deadline=time.monotonic()+seconds
    blocks=components(rows);certs=[]
    def wrap(c):
        c=dict(c);kind=c.pop('kind')
        return dict(c,task_sha256=digest(t),status='AFFINE_INCONSISTENT' if kind=='contradiction' else 'AFFINE_EQUALITY_DERIVED')
    if mode!='balance' and time.monotonic()<deadline:
        d=discover(rows)
        if 'certificate' in d:certs.append(wrap(d['certificate']))
    # In an inconsistent theory an equality consequence may be vacuous. Do not publish a balance in that case.
    if not certs and mode!='contradiction' and time.monotonic()<deadline:
        certs.extend(wrap(c) for c in balances(rows)[:min(64,budget)])
    return {'status':'CANDIDATES' if certs else 'UNKNOWN','certificates':certs,'blocks':blocks,'scope':'Supplied rational affine premises; not physical validation.'}

def main():
    p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--seconds',type=float,default=20);p.add_argument('--budget',type=int,default=2000);a=p.parse_args()
    try:
        path=Path(a.task)
        if path.stat().st_size>2_000_000 or not 0<a.seconds<=600 or not 1<=a.budget<=100000:raise ValueError('bounds')
        print(json.dumps(run(strict_json(path.read_bytes()),a.seconds,a.budget),allow_nan=False));return 0
    except (ValueError,TypeError,KeyError,ArithmeticError,ImportError,RuntimeError):
        print('{"status":"UNKNOWN","certificates":[]}');return 0
if __name__=='__main__':raise SystemExit(main())
