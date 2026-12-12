"""MIN15: exact cancellation, cross-scale commutator and deformation exchange.
Reuse MIN14 trajectory integrator, threshold detection and padded audit.
"""
import argparse,json,math,sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'PACKET-MIN14'))
import split as driver
from split import cross

def commutator_split(g,v,N,ks,masks):
    u=g.inv(v); n=g.inv(N)
    def B(a,b):
        r=np.zeros_like(u)
        for j in range(3):
            r+=a[j]*g.inv(1j*g.k[j]*b)
        return g.proj(g.F(r))
    # B_u is skew-adjoint on the retained solenoidal space.
    BN=B(n,v)
    ref=g.proj(g.F(cross(n,g.inv(g.curl(v)))+cross(u,g.inv(g.curl(N)))))
    Bu=B(u,v)
    assert math.sqrt(max(0,g.ip(Bu+N,Bu+N)))<1e-8*max(1.,math.sqrt(g.ip(N,N)))
    del Bu
    rows=[]
    def calc(K,m):
        uk=v*m; nk=N*m; out=v-uk
        W=B(u,uk)
        H=W+nk
        direct=g.ip(nk,nk)
        T=g.ip(N,W)
        D=-g.ip(uk,BN)
        M=g.ip(uk,ref)
        C=g.ip(N,H)
        c_in=g.ip(nk,H)
        c_out=g.ip(N-nk,H)
        self_loss=-g.ip(W,W)
        cross_loss=g.ip(N+W,W)
        # Deformation self work must vanish. Complement transfer is opposite.
        Dself=-g.ip(uk,B(n,uk))
        Dopposite=-g.ip(out,BN-B(n,out))
        # The second form follows from skew adjointness and is independently evaluated.
        dscale=max(1.,abs(T),abs(D),abs(M),direct,abs(C),abs(self_loss),abs(cross_loss))
        err=max(abs(T+D-M),abs(direct+T-C),abs(C-c_in-c_out),abs(T-self_loss-cross_loss),
                abs(Dself),abs(D+Dopposite))
        assert err<2e-8*dscale,(K,err,dscale)
        wnorm=math.sqrt(max(0,-self_loss)); nnorm=math.sqrt(max(0,g.ip(N,N)))
        return dict(K=K,M=M,transport=T,deformation=D,direct=direct,
            commutator=C,commutator_in=c_in,commutator_out=c_out,net_nonlinear=C+D,
            transport_self=self_loss,transport_cross=cross_loss,
            transport_alignment=T/(wnorm*nnorm) if wnorm*nnorm>1e-25 else None,
            commutator_norm=math.sqrt(max(0,g.ip(H,H))),
            deformation_self=Dself,deformation_opposite=Dopposite,
            identity_defect=err,identity_relative=err/dscale)
    for K,m in zip(ks,masks):rows.append(calc(K,m))
    # A disjoint complete partition, unlike the overlapping diagnostic shells.
    rad=np.sqrt(g.k2)
    partition=[]
    k=1
    while k<=float(rad[g.mask].max()):
        m=(rad>=k)&(rad<2*k)&g.mask
        if m.any():
            if k in ks: r=rows[ks.index(k)]
            else: r=calc(k,m)
            partition.append(r)
        k*=2
    totalN=g.ip(N,N)
    errors=dict(direct=sum(r['direct'] for r in partition)-totalN,
        transport=sum(r['transport'] for r in partition)+totalN,
        deformation=sum(r['deformation'] for r in partition),
        commutator=sum(r['commutator'] for r in partition),
        nonlinear=sum(r['net_nonlinear'] for r in partition))
    scale=max(1.,totalN,sum(abs(r['M'])+abs(r['direct']) for r in partition))
    assert max(map(abs,errors.values()))<2e-8*scale,errors
    global_audit=dict(partition=[r['K'] for r in partition],N2=totalN,errors=errors,
                      relative=max(map(abs,errors.values()))/scale)
    for r in rows:r['global_audit']=global_audit
    return rows

if __name__=='__main__':
    driver.split_renewal=commutator_split
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,required=True);p.add_argument('--kind',choices=['heat','random','optimized'],required=True)
    p.add_argument('--nu',type=float,required=True);p.add_argument('--T',type=float,required=True)
    p.add_argument('--dt',type=float,default=.00125);p.add_argument('--sample',type=float,default=.02)
    p.add_argument('--cfl',type=float,default=.25);p.add_argument('--pad',action='store_true')
    p.add_argument('--seed',type=int,default=173);p.add_argument('--out',type=Path,required=True)
    driver.run(p.parse_args())
