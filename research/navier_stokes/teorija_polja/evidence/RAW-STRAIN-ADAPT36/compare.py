"""Recompute the post-hoc diagnostics from fresh full-residual JSON traces."""
from diagnose import explain
from adapt import HERE,F,json,sys
def collect(keys):
    results={}
    for key in keys:
        o=json.loads((HERE/(key+'.json')).read_text())
        x=explain(o)
        results[key]=x
        if key in ['H12-240','H12-320']:
            x['first12_i1']=float(sum(F(z['dt'])*F(z['r1']) for z in o['cells'][:12]))
            x['end_b12']=float(F(o['routes']['combined']['trace'][11]['end']))
        if key=='H12-138':
            z=o['cells'][10]
            x['cell11_squared_share']=float(F(z['outside2'])/F(z['r1'])**2)
        print(key,flush=True)
    return results

if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    results=collect(('H05-128','H05-64','H12-138','H12-74','H12-240','H12-320'))
    (HERE/'recalculated.json').write_text(json.dumps(results,indent=2)+'\n')
