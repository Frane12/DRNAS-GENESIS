"""Exact rational near-shear test. No numerical claim for a whole NS evolution."""
from pathlib import Path
import json
from sympy.polys.domains import QQ_I as Q
from exact_audit import inner,curl,conv,lin,proj,add,scale,clean
I=Q(0,1);z=Q.zero
def run(n):
    eps=Q(1)/Q(10**n)
    u={(0,1,0):(-I/2,z,z),(0,-1,0):(I/2,z,z),
       (1,0,0):(z,-I*eps/2,z),(-1,0,0):(z,I*eps/2,z)}
    w=curl(u)
    e=conv(u,u,lambda x,y:(sum((a*b for a,b in zip(x,y)),Q.zero)/Q(2),),1)
    q=conv(e,u,lambda x,y:scale(Q(2)*x[0],y),3)
    f=clean({k:proj(k,v) for k,v in q.items()});h=clean({k:add(v,scale(-Q.one,proj(k,v))) for k,v in q.items()})
    K=inner(f,f);B=inner(h,h);total=K+B
    u1=inner(u,q);w1=inner(w,q)
    up=lin(u,q,Q.one,-u1/total);wp=lin(w,q,Q.one,-w1/total)
    m11=inner(up,up);m12=inner(up,wp);m22=inner(wp,wp);D=m11*m22-m12*m12
    assert D!=Q.zero and B!=Q.zero
    sig=(m22*u1*u1-2*m12*u1*w1+m11*w1*w1)/D
    chi=K*B/total;removed=(B/total)**2*sig
    return {'epsilon':str(eps),'chi':str(chi),'removed':str(removed),'removed_fraction':float((removed/chi).x)}
if __name__=='__main__':
    results=[run(i) for i in range(1,5)]
    assert all(x['removed_fraction']<.1*prev['removed_fraction'] for prev,x in zip(results,results[1:]))
    out={'field':'(sin y, epsilon sin x, 0), period 2pi','results':results,
         'status':'periodic finite-field countertest of a uniform fraction, not a singularity'}
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(results,indent=2))
