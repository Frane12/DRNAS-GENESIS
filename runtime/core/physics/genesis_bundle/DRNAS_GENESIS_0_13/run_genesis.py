"""Command-line access to the learned policy, exact rational inputs only."""
import argparse, hashlib, json
from pathlib import Path
import sympy as s
from genesis import Engine,display
from planner import load
from adaptive import VERSION,discover

def main():
    p=argparse.ArgumentParser();p.add_argument('input');p.add_argument('--policy',default=str(Path(__file__).with_name('policy.json')));p.add_argument('--budget',type=int,default=1600);p.add_argument('--seconds',type=float,default=8);a=p.parse_args()
    try:
        raw=Path(a.input).read_bytes()
        if len(raw)>65536:raise ValueError('input size')
        d=json.loads(raw);rows=[]
        if not 1<=len(d['rows'])<=32:raise ValueError('row count')
        for row in d['rows']:
            if not 1<=len(row)<=32:raise ValueError('term count')
            terms={}
            for f,t,x,v in row:
                k=(f,t,x)
                if k in terms or type(t) is not int or type(x) is not int or type(v) not in (int,str) or len(str(v))>64:raise ValueError('invalid/duplicate term')
                terms[k]=s.Rational(v)
            rows.append(terms)
        order=d.get('max_order',3)
        if type(order) is not int or not 0<=order<=6:raise ValueError('max_order')
        if not isinstance(d['target'],list) or not all(isinstance(x,str) and x!='1' for x in d['target']):raise ValueError('target')
        e=Engine(rows,d['target'],mod=d.get('mod',0),axes=tuple(d.get('axes',[0,1])),max_order=order,budget=a.budget,seconds=a.seconds)
        r,mode,attempts=discover(e,load(a.policy))
        print(json.dumps({'version':VERSION,'status':'PROVED_RELATION' if r else 'UNKNOWN','source_sha256':hashlib.sha256(raw).hexdigest(),'mode':mode,'work':e.work,'plans':attempts,'relation':display(r) if r else None,'row':[[*k,str(v)] for k,v in sorted(r.row.items())] if r else None,'trace':r.trace if r else None},indent=2))
    except (ValueError,KeyError,TypeError,OSError,ZeroDivisionError) as exc:p.error(str(exc))
if __name__=='__main__':main()
