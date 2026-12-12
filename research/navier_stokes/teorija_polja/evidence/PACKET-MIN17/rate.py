"""MIN17: exact rate of transport compensation beta, amplitude and angular dynamics."""
import argparse,json,math,sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'PACKET-MIN14'))
import split as driver
from split import cross
NU=0.0

def split_rate(g,v,N,ks,masks):
    u=g.inv(v)
    L=-NU*g.k2*v
    def B(a,b):
        result=np.zeros_like(u)
        for j in range(3):result+=a[j]*g.inv(1j*g.k[j]*b)
        return g.proj(g.F(result))
    n=g.inv(N); l=g.inv(L)
    BN=B(n,v); BL=B(l,v)
    BuN=B(u,N); BuL=B(u,L)
    ndotN=-BN-BuN; ndotL=-BL-BuL
    totalN=g.ip(N,N)
    rows=[]
    for K,m in zip(ks,masks):
        uk=v*m;nk=N*m
        W=B(u,uk);Z=-N-W
        S=g.ip(W,W);Z2=g.ip(Z,Z);A=-g.ip(Z,W)
        T=g.ip(N,W);D=-g.ip(uk,BN);M=T+D
        WN=B(n,uk)+B(u,N*m)
        WL=B(l,uk)+B(u,L*m)
        ZN=-ndotN-WN;ZL=-ndotL-WL
        def rates(wd,zd):
            sd=2*g.ip(W,wd);zd2=2*g.ip(Z,zd)
            ad=-g.ip(zd,W)-g.ip(Z,wd)
            if S<=1e-22*max(1.,totalN):return None
            b=A/S;bd=(ad-b*sd)/S
            wgrowth=sd/(2*S)
            zgrowth=zd2/(2*Z2) if Z2>1e-22*max(1.,totalN) else None
            if zgrowth is None:
                return dict(beta_dot=bd,W_log_rate=wgrowth,Z_log_rate=None,
                            amplitude=None,orientation=None,identity_relative=None)
            amp=b*(zgrowth-wgrowth)
            # Direct derivative of normalized inner product; no acos near endpoints.
            rho=math.sqrt(Z2/S);c=A/math.sqrt(S*Z2)
            cd=ad/math.sqrt(S*Z2)-c*(zgrowth+wgrowth)
            orient=rho*cd
            err=abs(amp+orient-bd)/max(1.,abs(amp),abs(orient),abs(bd))
            assert err<2e-8,(K,err)
            return dict(beta_dot=bd,W_log_rate=wgrowth,Z_log_rate=zgrowth,
                        amplitude=amp,orientation=orient,cosine_dot=cd,identity_relative=err)
        rrN=rates(WN,ZN);rrL=rates(WL,ZL);rr=rates(WN+WL,ZN+ZL)
        beta=A/S if rr is not None else None
        rho=math.sqrt(Z2/S) if rr is not None else None
        cosine=A/math.sqrt(S*Z2) if rr is not None and Z2>1e-22*max(1.,totalN) else None
        if rr is not None:
            err=abs(rr['beta_dot']-rrN['beta_dot']-rrL['beta_dot'])
            assert err<2e-8*max(1.,abs(rr['beta_dot']),abs(rrN['beta_dot']),abs(rrL['beta_dot']))
        # Independent rotational formula for renewal pairing.
        ref=g.ip(uk,g.proj(g.F(cross(n,g.inv(g.curl(v)))+cross(u,g.inv(g.curl(N))))))
        assert abs(M-ref)<2e-8*max(1.,abs(T),abs(D),abs(ref))
        row=dict(K=K,M=M,transport=T,deformation=D,S=S,Z2=Z2,cross=A,
                 beta=beta,rho=rho,cosine=cosine,rates=rr,nonlinear_rates=rrN,viscous_rates=rrL,
                 beta_log_rate=rr['beta_dot']/beta if rr is not None and beta>1e-8 else None,
                 beta_log_rate_per_K2=rr['beta_dot']/(beta*K*K) if rr is not None and beta>1e-8 else None)
        # One nondegenerate shell per diagnostic call: independent directional FD of beta.
        if not any(x.get('fd_error') is not None for x in rows) and rr is not None and cosine is not None:
            H=N+L; wd=WN+WL
            eps=min(1e-5,1e-5*math.sqrt(g.ip(v,v))/max(math.sqrt(g.ip(H,H)),1e-30),
                    1e-5*math.sqrt(S)/max(math.sqrt(g.ip(wd,wd)),1e-30))
            def evaluate(q):
                w=B(g.inv(q),q*m);z=-g.N(q)-w
                return -g.ip(z,w)/g.ip(w,w)
            fd=(evaluate(v+eps*H)-evaluate(v-eps*H))/(2*eps)
            err=abs(fd-rr['beta_dot'])/max(1.,abs(fd),abs(rr['beta_dot']))
            row.update(fd_error=err,fd_beta_dot=fd,fd_step=eps)
            assert err<2e-4,(K,err,eps)
        rows.append(row)
    return rows

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,required=True);p.add_argument('--kind',choices=['heat','random','optimized'],required=True)
    p.add_argument('--nu',type=float,required=True);p.add_argument('--T',type=float,required=True)
    p.add_argument('--dt',type=float,default=.00125);p.add_argument('--sample',type=float,default=.02)
    p.add_argument('--cfl',type=float,default=.25);p.add_argument('--pad',action='store_true')
    p.add_argument('--seed',type=int,default=173);p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();NU=a.nu
    driver.split_renewal=split_rate
    driver.run(a)
