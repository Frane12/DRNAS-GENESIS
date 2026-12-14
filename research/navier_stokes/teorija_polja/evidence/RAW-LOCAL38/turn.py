"""Non-degenerate 3D positive-start control, built from the earlier shell field."""
from pathlib import Path
import sys,json
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'RAW-RELATIONS37'))
from bounds import Q,prev,F,up,rt,q2
from identities import shell,waves,lin,lap,ip,nonlinear,proj,norm

def seed():
    u=lin((1,shell(1)),(1,waves([((0,2,0),(0,0,F(-1,8)))])))
    f={q:tuple(int(Q*x) for x in v) for q,v in u.items()}
    assert all(tuple(F(x,Q) for x in f[k])==v for k,v in u.items())
    prev.field_check(f)
    return f

def support(field,n):
    # Rank omitted modes by the H2 residual on one trial cell.
    base=prev.first_support(field,10000)
    nu=F(1,1000)
    pol,raw,end=prev.polynomial(field,base,F(1,50),nu)
    fa=prev.resbox(pol,raw,F(1,50),nu)
    assert len(base)<=n and n%2==0
    s=prev.enrich(base,{q:x*q2(q) for q,x in fa.items()},(n-len(base))//2)
    if len(s)<n:
        # The first seed box has only 236 modes. Rank the whole second
        # residual against a fixed 128-mode pilot for larger budgets.
        pilot=support(field,128)
        pol,raw,end=prev.polynomial(field,pilot,F(1,50),nu)
        fa=prev.resbox(pol,raw,F(1,50),nu)
        s=prev.enrich(pilot,{q:x*q2(q) for q,x in fa.items()},(n-len(pilot))//2)
    assert len(s)==n
    return s

def initial():
    u={q:tuple(F(x,Q) for x in v) for q,v in seed().items()}
    nu=F(1,1000)
    n=nonlinear(u);av=lap(u);v=lin((1,n),(-nu,av))
    dn=proj(prev.direct_raw([u,v],1))
    P=ip(av,n);J=norm(av)
    pd=ip(lap(v),n)+ip(av,dn)
    jd=2*ip(lap(v),av)
    assert P==F(1,4) and J==F(2427,16) and pd-nu*jd<0
    return dict(P=P,J=J,Zdot=P-nu*J,Pdot=pd,dissdot=nu*jd,Zddot=pd-nu*jd)
