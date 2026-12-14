"""Refine only the scalar comparison from the end of cell 43 for the early, projected case."""
from assemble import *
def fine(n):
    rows=inputs45()['early']
    base=json.loads((ROOT45/'early1.path').read_text())
    assert F(base['negative'])>=43
    t=base['trace'][43*16-1]
    result=evaluate(rows[43:],True,n,44,(t['a'],t['b']))
    if n==16:assert norm(result['trace'])==base['trace'][43*16:]
    print(n,result['negative'],float(result['negative']*h),result['through'],float(result['worst']['hi']),flush=True)
    (ROOT45/('fine'+str(n)+'.path')).write_text(json.dumps(result,default=str,sort_keys=True,separators=(',',':'))+'\n')
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    fine(int(sys.argv[1]))
