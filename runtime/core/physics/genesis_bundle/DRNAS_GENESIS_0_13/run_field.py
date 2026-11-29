import argparse,json
from field_engine import FieldCatalog,derive,audit,read_json

def main():
    p=argparse.ArgumentParser(description='GENESIS 0.5 field derivation')
    p.add_argument('task',nargs='?');p.add_argument('--catalog');p.add_argument('--legacy');p.add_argument('--seconds',type=float,default=10);p.add_argument('--budget',type=int,default=10000);p.add_argument('--audit');p.add_argument('--list',action='store_true');a=p.parse_args()
    try:
        c=FieldCatalog(a.catalog,a.legacy)
        if a.list:result={'laws':list(c.source_meta.values()),'fields':{k:{'dimension':list(map(str,d)),'depends':ds,'positive':pos} for k,(d,ds,pos) in c.fields.items()}}
        else:
            if a.task is None:p.error('task required')
            t,_=read_json(a.task)
            if a.audit:
                cert,_=read_json(a.audit,4000000);result={'audit':'VERIFIED' if audit(c,t,cert) else 'REJECTED'}
            else:result=derive(c,t,a.budget,a.seconds)
        print(json.dumps(result,indent=2,ensure_ascii=False));return 0 if result.get('status')!='AUDIT_FAILED' and result.get('audit')!='REJECTED' else 1
    except (ValueError,KeyError,TypeError,ArithmeticError,NotImplementedError) as e:
        print(json.dumps({'status':'INVALID_OR_UNSUPPORTED','reason':str(e)}));return 2
if __name__=='__main__':raise SystemExit(main())
