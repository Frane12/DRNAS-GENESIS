"""H12 FOCUS47: actual full-residual ranking in cells 35–46, continuous
reference on a nested conjugate support. Same frozen input, h, nu and horizon.
No hypothetical residual scaling. A partial comparison is not a full certificate.
"""
from pathlib import Path
import sys,json,hashlib,struct,ctypes
from collections import defaultdict
HERE47=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE47.parent/'RAW-H12-SELF45'))
from prop45 import *
import fast

BASE47=modes('deep')[1]
assert len(BASE47)==3200
RANK=HERE47/'rank47.json'

def native(a,b,same=False):
    # Identical exact kernel and packing as fast.native, only larger output buffer.
    x=fast.pack(a);y=x if same else fast.pack(b)
    cap=524288
    buf=ctypes.create_string_buffer(128*cap)
    n=fast.lib.pairs(x,len(a),y,len(b),int(same),buf,cap)
    if n<0:raise ArithmeticError('Capacity or summation overflow')
    out={};data=buf[:128*n]
    for j in range(0,len(data),128):
        k=struct.unpack_from('<3q',data,j)
        v=tuple(int.from_bytes(data[i:i+16],'little',signed=True) for i in range(j+32,j+128,16))
        if any(v):out[k]=v;out[prev.neg(k)]=prev.conj(v)
    return out

def enable47():
    controls();prev.controls(case)
    fast.enable()
    prev.raw_sym=native

def write47(path,obj):
    data=(json.dumps(obj,default=str,sort_keys=True,separators=(',',':'))+'\n').encode()
    path.write_bytes(data);return hashlib.sha256(data).hexdigest()

def select47():
    v=field;replay=Cubic(BASE47);rank=defaultdict(int);rows=[]
    for j in range(1,47):
        if j<35:
            _,v=replay.cell(v);continue
        p,raw,end=prev.polynomial(v,BASE47,h,nu)
        assert p[0]==v
        fa=prev.resbox(p,raw,h,nu)
        # Exact sum of squared grad-residual envelopes in the target cells.
        # The ranking is only a heuristic; new trajectories are recomputed.
        outside=0
        for k,r in fa.items():
            if k in BASE47 or k<prev.neg(k) or max(map(abs,k))>=64:continue
            val=r*Q;assert val.denominator==1
            q=q2(k)*val.numerator**2
            rank[k]+=q;outside+=2*q
        r1=rt(sum(q2(k)*x*x for k,x in fa.items()))
        rows.append(dict(j=j,r1=r1,outputs=len(fa),outside_eligible=F(outside,Q*Q),
                         start=digest(v),end=digest(end)))
        print('FOCUS47_RANK_CELL',j,float(r1),len(fa),flush=True)
        v=end
    keys=sorted((k for k in rank if rank[k]>0),key=lambda k:(-rank[k],k))
    assert len(keys)>=1472 and [r['j'] for r in rows]==list(range(35,47))
    obj=dict(case=case,h=h,base=sorted(BASE47),pairs=keys[:1472],rows=rows,
             criterion='sum |k|² residual envelope² over 35..46 on original early3200 reference')
    sha=write47(RANK,obj)
    print('FOCUS47_RANK_RESULT',sha,len(keys),flush=True)

def load47(budget):
    d=json.loads(RANK.read_text())
    assert d['case']==case and F(d['h'])==h and set(map(tuple,d['base']))==BASE47
    assert budget in (3840,4096,5120,6144)
    keys=list(map(tuple,d['pairs']))[:(budget-3200)//2]
    assert len(set(keys))==len(keys) and all(k>prev.neg(k) and k not in BASE47 for k in keys)
    S=BASE47|{q for k in keys for q in (k,prev.neg(k))}
    assert len(S)==budget and set(field)<=S
    assert all(prev.neg(q) in S and 0<max(map(abs,q))<64 for q in S)
    return S,d

def compare47(budget,start,n):
    S,rankdata=load47(budget);assert start in (1,35) and n in (16,32,64)
    baseline={x['j']:F(x['r1']) for x in rankdata['rows']}
    a=b=F(0);count=neg=0;rows=[];trace=[];failed=None;first_nonnegative=None
    v=field;dt=h/n
    for j in range(1,129):
        support=BASE47 if j<start else S
        assert set(v)<=support
        p,raw,end=prev.polynomial(v,support,h,nu)
        assert p[0]==v and all(set(w)<=support for w in p)
        fa=prev.resbox(p,raw,h,nu)
        z,u=record(p,fa,support)
        ell=lap(p)
        q=velocity_gradient(z,'phase');q['m']=min(q['m'],ell['rate'])
        m1,m2,m3,m4=u['M']
        costs=[interval(slice_poly(u['dz'],i,16))[1] for i in range(16)]
        rows.append(dict(j=j,start=digest(v),end=digest(end),cell=z,lap=ell,
                         rates=dict(zmax=costs,M=u['M'],dual=u['dual']),
                         stats=[poly_stats(p),end_stats(end)]))
        if j in baseline and j<start:assert z['r1']==baseline[j]
        for i in range(n):
            t=step(a,b,q,dt)
            if t is None:failed=[j,i+1];break
            a,b,A,B=t['a'],t['b'],t['A'],t['B']
            hi=up(costs[16*i//n]+u['dual']+q['linear']*(min(rt(m1)*B,2*rt(m2)*A)+B*B)
                  +2*nu*min(rt(m3)*B,rt(m4)*A)+max(0,k45(B))*B*B)
            if neg==count and hi<0:neg+=1
            elif first_nonnegative is None:first_nonnegative=[j,i+1,str(hi)]
            count+=1;trace.append(dict(cell=j,index=i+1,hi=hi,**t))
        print('FOCUS47_CELL',j,'r1',float(z['r1']),'ratio',float(z['r1']/baseline[j]) if j in baseline else None,
              'error_prefix',str(F(count,n)),'negative_prefix',str(F(neg,n)),'b',float(b),'outputs',len(fa),flush=True)
        if failed:break
        v=end
    # Deliberately do not claim a full donor certificate: this is an H1 and sign study.
    obj=dict(scope='targeted T3 full residual and conditional comparison, no full donor score or R3 claim',
             case=case,h=h,budget=budget,start=start,parts=n,support=sorted(S),
             through=F(count,n),negative=F(neg,n),time=h*F(count,n),negative_time=h*F(neg,n),
             failed=failed,first_nonnegative=first_nonnegative,terminal_a=a,terminal_b=b,
             rows=rows,trace=trace)
    sha=write47(HERE47/f'focus47-{budget}-{start}-{n}.json.out',obj)
    ratios={str(r['j']):str(r['cell']['r1']/baseline[r['j']]) for r in rows if r['j'] in baseline}
    short={k:v for k,v in obj.items() if k not in ('rows','trace','support')}
    print('FOCUS47_RESULT',json.dumps(dict(short,ratios=ratios,sha256=sha),default=str),flush=True)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    enable47()
    if sys.argv[1]=='rank':select47()
    else:compare47(int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]))
