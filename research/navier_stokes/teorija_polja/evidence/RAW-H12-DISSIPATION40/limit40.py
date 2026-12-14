"""Necessary fixed-input obstruction and maximum duration for continuation of these comparison rules."""
from dissipate import *
from substeps import obstruction
import zipfile

def check(raw):
    obj=json.loads(raw)
    assert obj['key']=='weight1920'
    p=obj['paths']['both16'];end=p['trace'][-1]
    assert p['failed']==[29,9] and F(p['through'])==F(57,2)
    a0,b0=F(end['a']),F(end['b'])
    z=obj['cells'][28]
    z={k:F(z[k]) for k in ('g','H','m','r0','r1')}|dict(dual=[(L,F(x)) for L,x in z['dual']])
    factor=(3*CS/(4*nu))**2
    kappa=27*CS**4/(256*nu**3)
    assert z['g']>nu and a0>0 and b0>0 and 3*CS*b0>=4*nu
    assert factor*a0*b0>1
    lower=F(obstruction(b0,z['g'],nu,h/16))
    assert lower>1 and guarded(a0,b0,z,16,'both') is None
    wall=1/(4*kappa*b0**4)
    assert wall<h/2
    checks=[]
    for n in (16,32,64,128,256,512,1024):
        a,b=a0,b0
        for i in range(n//2):
            t=guarded(a,b,z,n,'both')
            if t is None:break
            assert a<=t['a'] and b<=t['b'] and t['b']**(-4)<=b**(-4)-4*kappa*h/n
            a,b=t['a'],t['b']
        else:raise ArithmeticError('comparison limit violated')
        assert h*i/n<wall
        checks.append(dict(parts=n,added=i,through=F(57,2)+F(i,n),time=F(p['time'])+h*i/n))
    return dict(incoming_a=a0,incoming_b=b0,condition=factor*a0*b0,obstruction_lower=lower,
                extra_time_limit=wall,cell_limit=F(57,2)+wall/h,time_limit=F(p['time'])+wall,tail_checks=checks)

if __name__=='__main__':
    if not __debug__:raise SystemExit('assertions required')
    if len(sys.argv)>1:
        with zipfile.ZipFile(sys.argv[1]) as f:raw=f.read('weight1920.json')
    else:raw=(ROOT/'weight1920.json').read_bytes()
    item=next(z for z in json.loads((ROOT/'archives.json').read_text()) if z['key']=='weight1920')
    assert hashlib.sha256(raw).hexdigest()==item['json_sha256']
    r=check(raw)
    (ROOT/'limit.json').write_text(json.dumps(r,default=str,indent=2)+'\n')
    print({k:float(v) for k,v in r.items() if k!='tail_checks'})
    print([(x['parts'],x['added'],float(x['through']),float(x['time'])) for x in r['tail_checks']])
