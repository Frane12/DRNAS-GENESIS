"""Refine only the scalar comparison at the end of the last available full residual record."""
from lap44 import *
import self42
from types import FunctionType

def scaled(f,global_vars):
    return FunctionType(f.__code__,global_vars,f.__name__,f.__defaults__,f.__closure__)

def subdivide(n):
    assert n>=16 and n%16==0
    scope=dict(vars(self42),h=h*F(16,n))
    scope['trial']=scaled(self42.trial,scope)
    return scaled(self42.step42,scope)

def study(d,o,start,n):
    assert start*16<=o['negative']
    step=subdivide(n)
    t=o['trace'][start*16-1];a,b=F(t['a']),F(t['b'])
    lines=[];worst=None;first=None;last=None
    for j in range(start,len(d['cells'])):
        z=velocity_gradient(lift(d['cells'][j]),'phase')
        c=o['cells'][j]
        assert c['source']=='archive' and F(c['old'])==z['m']
        z['m']=min(z['m'],F(c['grid']['rate']))
        u=d['rates'][j];m1,m2,m3,m4=map(F,u['M'])
        for i in range(n):
            t=step(a,b,z)
            assert t is not None
            a,b,A,B=t['a'],t['b'],t['A'],t['B']
            # Keep the coarser enclosure on each enclosing sixteenth.
            terms=dict(reference=F(u['zmax'][16*i//n]),dual=F(u['dual']),
                       linear=z['linear']*min(rt(m1)*B,2*rt(m2)*A),
                       quadratic=z['linear']*B**2,cross=2*nu*min(rt(m3)*B,rt(m4)*A),
                       self_cost=max(0,envelope(B)[0])*B**2)
            hi=up(sum(terms.values()))
            last=dict(end=F(j)+F(i+1,n),hi=hi,terms=terms,A=A,B=B)
            if n==16:
                ref=o['trace'][16*j+i]
                assert json.loads(json.dumps(dict(t,hi=hi),default=str))==ref
            if worst is None or worst['hi']<hi:worst=last
            if first is None and hi>=0:first=last
            lines.append(dict(t,hi=hi))
    end=last['end'] if first is None else first['end']-F(1,n)
    tt=json.dumps(lines,default=str,sort_keys=True,separators=(',',':')).encode()
    return dict(start=start,parts_per_cell=n,negative_cells=end,negative_time=h*end,
                through=last['end'],accepted=len(lines),worst=worst,first=first,last_b=b,trace_sha256=hashlib.sha256(tt).hexdigest())
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    d=load_original('deep')
    o=json.loads((ROOT43/'deep-lap.json.out').read_text())
    assert len(d['cells'])==43 and o['negative']==687
    out=[]
    for n in (16,32,64,128,256):
        r=study(d,o,40,n);out.append(r)
        print(n,r['negative_cells'],float(r['worst']['hi']),float(r['last_b']),flush=True)
    (ROOT43/'refinement.json').write_text(json.dumps(out,default=str,indent=2)+'\n')
