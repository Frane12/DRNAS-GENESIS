"""A second spatial phase bound, applied to the Laplacian of the same cubic."""
from replay import *
import phase
def lap(p):
    ap=[{q:tuple(q2(q)*x for x in v) for q,v in a.items()} for a in p]
    # The integer sampling code reads this multiplier for both packing and unpacking.
    # This serial call uses ten fewer fractional bits for the larger coefficients.
    old=phase.U
    try:
        phase.U=2**26
        return phase.estimate(ap)
    finally:
        phase.U=old

def load_original(key):
    if key=='base':return json.loads((HERE41/'r24-self.json.out').read_text())
    return json.loads((ROOT43/(key+'.json.out')).read_text())

def lift(z):
    w={k:F(z[k]) for k in ('r0','r1','g','H','m','outside2')}
    w.update(outputs=z['outputs'],dual=[(i,F(c)) for i,c in z['dual']],
             phase={k:(F(v) if k!='ix' else tuple(v)) for k,v in z['phase'].items()})
    return w

def extra(p,s):
    # The complete PDE residual is mandatory beyond the last archived row.
    raw=[prev.coeffraw(p,k) for k in range(7)]
    fa=prev.resbox(p,raw,h,nu)
    return record(p,fa,s)

def audit_lap(key,source,detail=False,extra_provider=extra):
    d=load_original(key)
    a=b=F(0);count=neg=0;log=[];caps=[];ended=False
    at,s=modes(key)
    for j,(p,ell) in enumerate(source):
        active=BASIS if j<at else s
        assert all(set(w)<=active for w in p)
        if j<len(d['cells']):
            z=lift(d['cells'][j]);r=d['rates'][j];moms=list(map(F,r['M']));du=F(r['dual']);costs=list(map(F,r['zmax']))
            # All derivative polynomials and moment majorants must match the archived reference.
            check=poly_data(p,{},h)
            assert check['M']==moms and costs==[interval(slice_poly(check['dz'],i,16))[1] for i in range(16)]
            if detail or j in (20,23,35):assert estimate(p)==z['phase']
        else:
            z,u=extra_provider(p,active)
            moms=u['M'];du=u['dual'];costs=[interval(slice_poly(u['dz'],i,16))[1] for i in range(16)]
        q=velocity_gradient(z,'phase');q['m']=min(z['m'],ell['rate'])
        log.append(dict(j=j+1,old=z['m'],new=q['m'],grid=ell,source='archive' if j<len(d['cells']) else 'extra'))
        d1,d2,d3,d4=moms
        for i in range(16):
            t=step42(a,b,q)
            if t is None:
                ended=True
                break
            a,b=t['a'],t['b']
            A,B=t['A'],t['B']
            hi=up(costs[i]+du+q['linear']*(min(rt(d1)*B,2*rt(d2)*A)+B*B)+
                  2*nu*min(rt(d3)*B,rt(d4)*A)+max(0,envelope(B)[0])*B**2)
            if neg==count and hi<0:neg+=1
            count+=1
            caps.append(dict(t,hi=hi))
        if ended:break
    assert ended
    return dict(key=key,count=count,negative=neg,negative_time=h*neg/16,through=h*count/16,cells=log,trace=caps,
                b24=caps[383]['b'],b36=caps[575]['b'] if len(caps)>=576 else None)

def emit44(o):
    b=json.dumps(o,default=str,sort_keys=True,separators=(',',':'))+'\n'
    (ROOT43/(o['key']+'-lap.json.out')).write_text(b)
    print('LAP_RESULT',o['key'],o['count']/16,o['negative']/16,float(o['b24']),o['negative_time'],hashlib.sha256(b.encode()).hexdigest(),flush=True)

if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    import fast
    fast.enable()
    key=sys.argv[1]
    emit44(audit_lap(key,((p,lap(p)) for p in rebuild(key,56)),detail=True))
