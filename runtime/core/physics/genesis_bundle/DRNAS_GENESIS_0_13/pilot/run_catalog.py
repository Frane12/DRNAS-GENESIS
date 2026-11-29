"""CLI for catalogue search, explicit typed operator tasks and certificate audit."""
import argparse,json
from catalog_engine import Catalog,read_json,derive,audit,VERSION
from operators import run_operator

def main():
    p=argparse.ArgumentParser();p.add_argument('task',nargs='?');p.add_argument('--catalog');p.add_argument('--list',action='store_true');p.add_argument('--audit');p.add_argument('--seconds',type=float,default=5);p.add_argument('--budget',type=int,default=3000);a=p.parse_args()
    try:
        c=Catalog(a.catalog)
        if a.list:
            print(json.dumps({'version':VERSION,'symbols':c.info,'laws':[l[0] for l in c.laws.values()]},ensure_ascii=False,indent=2));return
        task,sha=read_json(a.task)
        if a.audit:
            cert,_=read_json(a.audit);ok=cert.get('task_sha256')==sha and audit(c,task,cert)
            print(json.dumps({'status':'VERIFIED' if ok else 'REJECTED'}));raise SystemExit(0 if ok else 1)
        if 'op' in task:r={'status':'COMPUTED','operator':task['op'],'result':run_operator(c,task),'scope':'typed symbolic calculation, not empirical verification'}
        else:r=derive(c,task,a.budget,a.seconds)
        r.update(task_sha256=sha,catalog_sha256=c.sha,version=VERSION)
        print(json.dumps(r,ensure_ascii=False,indent=2))
    except (ValueError,KeyError,TypeError,OSError,SyntaxError,ZeroDivisionError,NotImplementedError) as e:
        print(json.dumps({'status':'REJECTED','reason':str(e)},ensure_ascii=False));raise SystemExit(1)
if __name__=='__main__':main()
