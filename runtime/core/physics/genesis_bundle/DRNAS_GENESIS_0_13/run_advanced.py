import argparse,json
from pathlib import Path
from advanced import solve,audit,catalog,DomainError,VERSION

def load(p):
    p=Path(p)
    if p.stat().st_size>2_000_000:raise ValueError('JSON exceeds 2 MB')
    return json.loads(p.read_text())

def main():
    p=argparse.ArgumentParser(description='DRNAS GENESIS '+VERSION+' exact advanced operator planning')
    p.add_argument('task',nargs='?');p.add_argument('--seconds',type=float,default=20);p.add_argument('--budget',type=int,default=1000);p.add_argument('--audit');p.add_argument('--list',action='store_true');p.add_argument('--exclude',action='append',default=[]);a=p.parse_args()
    try:
        if a.list:r={'version':VERSION,'rules':catalog()}
        else:
            if not a.task:p.error('task required')
            t=load(a.task)
            r={'audit':'VERIFIED' if audit(t,load(a.audit)) else 'REJECTED'} if a.audit else solve(t,a.seconds,a.budget,a.exclude)
        print(json.dumps(r,indent=2,ensure_ascii=False));return 1 if r.get('audit')=='REJECTED' else 0
    except (ValueError,TypeError,KeyError,ArithmeticError,NotImplementedError,SyntaxError) as e:
        print(json.dumps({'status':'INVALID_OR_UNSUPPORTED','reason':str(e)},ensure_ascii=False));return 2
if __name__=='__main__':raise SystemExit(main())
