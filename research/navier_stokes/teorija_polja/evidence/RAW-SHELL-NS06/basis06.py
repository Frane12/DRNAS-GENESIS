"""NS06: exact frozen multiplier / shared mask split."""
import numpy as np
def basis(g,v,K,L,nu):
    x=g.x;Q=K/4
    U,W,H=[np.clip((x/d**2-1)/3,0.,1.) for d in (K/2,K,2*K)]
    B,A,C=[g.ip(v,z*v)/2 for z in (U,W,H)]
    c=nu**2/(16*K);M=B+c;w=A/(A+c/2);s=C/(A+c/2);P=A/M*s;d=s*(1-w)
    b=v*(x>=Q*Q);ell=b*(x<L*L)
    nb=g.N(b);nl=g.N(ell)
    D=np.array([g.ip(z*b,nb)-g.ip(z*ell,nl) for z in (H,W,U)])
    a=np.array([w,d,-P])/M
    G=w*H+d*W-P*U
    R=float(a@D);direct=(g.ip(G*b,nb)-g.ip(G*ell,nl))/M
    err=abs(R-direct);assert err<=1e-10*max(1.,abs(R),abs(direct))
    return dict(a=a,D=D,R=R,defect=err,M=M,P=P)
def decompose(f,c,n):
    a,b,d=f['a'],c['a'],n['a'];F,C,N=f['D'],c['D'],n['D']
    terms=[float(a@(F-C)),float((a-b)@C),float(b@(C-N)),float((b-d)@N)]
    delta=f['R']-n['R'];err=abs(delta-sum(terms))
    assert err<=1e-10*max(1.,abs(delta),sum(map(abs,terms)))
    return dict(fine=f['R'],common=c['R'],coarse=n['R'],total=delta,
      missing_frozen=terms[0],adapt_common=terms[1],shared_frozen=terms[2],adapt_coarse=terms[3],defect=err)
