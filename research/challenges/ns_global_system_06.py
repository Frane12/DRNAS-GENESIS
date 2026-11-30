#!/usr/bin/env python3
"""Signed 12x12 coupled linear feedback bound over the entire torus.
Floating eigenvalues and Cholesky factors are proposals only. All accepted
matrix upper bounds are verified by exact integer PSD arithmetic.
"""
import argparse,json,math
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import numpy as np
import ns_global_system_03 as base
import ns_global_system_04 as prior
import ns_global_system_05 as signed

Q,R,T=base.Q,signed.R,signed.T
LQ=1<<15
I12=np.eye(12,dtype=np.int64)
TRACE=np.zeros((12,12),dtype=np.int64)
NULL=np.zeros_like(TRACE)
for i in range(3):
    for j in range(3):
        TRACE[4*i,4*j]=1
        NULL[3*i+j,3*j+i]=1

def sums(c,ks):
    s,h,js,jh=0,0,0,0
    for k,a in zip(ks,c):
        kk=sum(x*x for x in k); aa=sum(int(x)**2 for x in a)
        p=base.ceil_sqrt(kk*aa); b=kk*base.ceil_sqrt(aa)
        s+=p;h+=b;js+=kk*p;jh+=kk*b
    return F(s,2*Q),F(h,Q),F(js,2*Q),F(jh,Q)

def idft(re,im,cos,sin):
    M=cos.shape[0]
    for axis in (1,2,3):
        a=np.moveaxis(re,axis,-1); b=np.moveaxis(im,axis,-1)
        mx=int(np.max(np.abs(a)))+int(np.max(np.abs(b)))
        assert M*R*mx<2**62,"fixed-point DFT envelope"
        ar=(a@cos-b@sin)//R; ai=(a@sin+b@cos)//R
        re=np.moveaxis(ar,-1,axis);im=np.moveaxis(ai,-1,axis)
    return re

def errors(l1,M):
    # Complex root error <=2/R, triple product <=7/R; rounding errors
    # propagated through the separable transform, including final grid rounding.
    return (7*l1+2*M**3+4*M*M+4*M+2)/R+F(1,T)

def derivative_grid(c,ks,K,N,table):
    M=2*K+1; w=np.array(ks,dtype=np.int64)
    assert c.shape==(M**3,3) and c.dtype==np.int64
    assert sum(abs(int(x)) for x in c.flat)<=2**50
    assert np.array_equal(c,-c[::-1]) and np.all(np.sum(w*c,axis=1)==0)
    si=[-(w[:,j]*c[:,i]+w[:,i]*c[:,j])//(2*Q//R) for i,j in signed.PAIRS]
    # H_ijk=partial_j partial_k U_i; coefficient is purely imaginary.
    hi=[-(w[:,j]*w[:,k]*c[:,i])//(Q//R) for i in range(3) for j in range(3) for k in range(3)]
    re=np.stack(si+[np.zeros_like(x) for x in hi]).reshape(33,M,M,M)
    im=np.stack([np.zeros_like(x) for x in si]+hi).reshape(33,M,M,M)
    raw=idft(re,im,*table)//(R//T)
    a=raw[:6].reshape(6,-1)
    H=raw[6:].reshape(3,3,3,-1).transpose(3,0,1,2)
    S=np.zeros((N**3,3,3),dtype=np.int64)
    for z,(i,j) in enumerate(signed.PAIRS):S[:,i,j]=S[:,j,i]=a[z]
    return S,H,a

def assemble(S,H,root):
    # Matrix entries are in units D=2*root*T, where root=sqrt(lambda).
    # z=(grad v_ij, root*v_i). Cross term is -H_ijk*g_ij*v_k.
    n=len(S);A=np.zeros((n,12,12),dtype=np.int64)
    r=2*root
    for i,j,k in product(range(3),repeat=3):
        A[:,3*i+j,3*i+k]-=r*S[:,j,k]
        A[:,3*i+j,3*k+j]-=r*S[:,i,k]
        A[:,3*i+j,9+k]=-H[:,i,j,k]
        A[:,9+k,3*i+j]=-H[:,i,j,k]
    A[:,9:,9:]=-r*S
    assert np.array_equal(A,A.swapaxes(-1,-2))
    return A

def gersh(A):
    d=np.diagonal(A,axis1=-2,axis2=-1)
    return max(0,int(np.max(d+np.sum(np.abs(A),axis=-1)-np.abs(d))))

def verify_factor(A,D,q,L):
    # q/D*I-A/D = L L^T/LQ^2 + exact symmetric residual.
    # Positive semidefinite by nonnegative diagonal dominance of that residual.
    aa=int(np.max(np.abs(A)));ll=int(np.max(np.abs(L)))
    n=A.shape[-1]
    assert L.dtype==np.int64 and A.dtype==np.int64
    assert n*((abs(q)+aa)*LQ**2+D*n*ll**2)<2**62,"PSD integer envelope"
    resid=(q*I12-A)*LQ**2-D*(L@L.swapaxes(-1,-2))
    d=np.diagonal(resid,axis1=-2,axis2=-1)
    return bool(np.all(d>=0) and np.all(2*d>=np.sum(np.abs(resid),axis=-1)))

def matrix_upper(A,D):
    # Independent bounds for chunks, then take max. Failed proposal falls back
    # to exact Gershgorin; no approximate eigenvalue is ever accepted alone.
    assert A.dtype==np.int64 and int(np.max(np.abs(A)))<2**28
    top=0;verified=0;fallback=0
    for start in range(0,len(A),2048):
        a=A[start:start+2048]
        U=gersh(a)
        if U==0:
            verified+=len(a);continue
        eig=float(np.max(np.linalg.eigvalsh(a.astype(float)/D)[:,-1]))
        margin=max(4,D//32)
        q=max(0,math.ceil(eig*D)+margin)
        ok=False
        if q<U:
            for attempt in range(3):
                if q>=U:break
                try:
                    B=((q-margin//2)*I12-a).astype(float)/D
                    L0=np.linalg.cholesky(B)
                    if not np.isfinite(L0).all() or np.max(np.abs(L0))*LQ>=2**25:break
                    L=np.rint(L0*LQ).astype(np.int64)
                    if verify_factor(a,D,q,L):
                        ok=True;break
                except (np.linalg.LinAlgError,AssertionError):
                    pass
                q+=margin
        if ok:
            verified+=len(a);top=max(top,q)
        else:
            fallback+=len(a);top=max(top,U)
    return F(top,D),verified,fallback

def choose_null(A,D):
    # These terms vanish on/in the integral of a periodic solenoidal error.
    # Trace penalty and null coefficient are candidate choices only.
    # Any chosen coefficient is mathematically admissible; full grid is verified later.
    tau=16
    sample=A[::max(1,len(A)//1024)]
    scores=[]
    for eta in (-16,-8,-4,0,4,8,16):
        mat=sample-D*(tau*TRACE+eta*NULL)
        ev=float(np.max(np.linalg.eigvalsh(mat.astype(float)/D)[:,-1]))
        scores.append((ev,abs(eta),eta))
    return tau,min(scores)[2]

def coupled(c,ks,K,N,table,lam):
    root=math.isqrt(lam);assert root>0 and root*root==lam
    M=2*K+1;D=2*root*T
    Ssum,Hsum,Js,Jh=sums(c,ks)
    if Ssum==0 and Hsum==0:
        return F(0),F(0),dict(zero=True)
    S,H,a=derivative_grid(c,ks,K,N,table)
    A=assemble(S,H,root)
    tau,eta=choose_null(A,D)
    A-=D*(tau*TRACE+eta*NULL)
    grid,verified,fallback=matrix_upper(A,D)
    es,eh=errors(Ssum,M),errors(Hsum,M)
    # Block operator error: <=6 epsS + sqrt(27)*epsH/(2root)
    # <=6 epsS+3 epsH/root. Constant null matrices have zero derivatives.
    entry=6*es+3*eh/root
    space=F(1,8)*F(44,7*N)**2*(2*Js+Jh/(2*root))
    new_bound=grid+entry+space
    # Independently keep the GLOBAL-05 signed scalar majorant as a safe fallback.
    sample=signed.negative_eigen_bound(a)
    sb=Ssum if sample is None else min(Ssum,sample+3*es+F(1,8)*F(44,7*N)**2*Js)
    old=signed.joint(sb,Hsum,lam)
    return min(new_bound,old),old,dict(matrix_bound=str(new_bound),grid_bound=str(grid),
             grid_entry_error=str(entry),grid_interpolation_error=str(space),
             exact_factor_points=verified,gershgorin_points=fallback,trace_penalty=tau,
             integral_null_eta=eta,scalar_bound=str(old),signed_strain=str(sb))

def check(K,N,ks,table,lam):
    root=math.isqrt(lam);D=2*root*T
    # Independent direct integer contraction test at an arbitrary signed S,H.
    S=np.array([[[3,-2,1],[-2,-1,4],[1,4,-2]]],dtype=np.int64)
    H=np.arange(-13,14,dtype=np.int64).reshape(1,3,3,3)
    H=H+H.swapaxes(2,3)
    A=assemble(S,H,root)[0]
    g=np.array([[2,-1,3],[4,-3,2],[-1,5,1]],dtype=np.int64)
    z=np.array([3,-2,4],dtype=np.int64)
    v=np.concatenate([g.ravel(),z])
    direct=0
    for i,j,k in product(range(3),repeat=3):
        direct-=2*root*(int(g[i,j])*int(S[0,j,k])*int(g[i,k])
                        +int(g[i,j])*int(S[0,i,k])*int(g[k,j]))
        direct-=2*int(H[0,i,j,k])*int(g[i,j])*int(z[k])
    direct-=2*root*int(z@S[0]@z)
    assert int(v@A@v)==direct and int(v@TRACE@v)==int(np.trace(g))**2
    assert int(v@NULL@v)==int(np.trace(g@g))
    # Positive, negative and tampered factor controls.
    diag=np.diag(np.arange(-5,7,dtype=np.int64)*D)[None,:,:]
    b,_,_=matrix_upper(diag,D); assert b>=6
    bad=np.zeros_like(diag)
    assert not verify_factor(diag,D,5*D,bad)
    assert verify_factor(diag,D,6*D,bad)
    # Exact shear and zero field check. The full unconstrained matrix may
    # overestimate trace-free error; its final scalar fallback is valid.
    u=base.initial(K,"shear")
    s,h,j,k=sums(u,ks)
    a,b,rec=coupled(u,ks,K,N,table,lam)
    assert 0<=a<=b<=signed.joint(s,h,lam)
    x,y,_=coupled(np.zeros_like(u),ks,K,N,table,lam)
    assert x==y==0
    # At x=0 exact S is rational, H=0; verify the sampled integer reconstruction.
    Sg,Hg,_=derivative_grid(u,ks,K,N,table)
    assert abs(int(Sg[0,0,1])-8*T)<=1 and int(np.max(np.abs(Hg[0])))<=1

def run(K,H,scale,steps,lam,N,stride,helper,out,replay):
    assert 1<=K<=12 and lam in (4,16,64) and 1<=H<=16384
    assert N in (24,32,48) and 1<=stride<=16
    out.mkdir(parents=True,exist_ok=True)
    ks=base.modes(K);table=signed.roots(N,K)
    check(K,N,ks,table,lam);prior.verify_helper(helper,lam)
    const=prior.constants(lam);B=base.initial(K,scale)
    x=F(0);reached=0;rows=[];failure=None
    tail=base.rms_bound(B,ks)<F(1,5)
    growth=old_growth=matrix_growth=mass=F(0)
    anchors=improved=points=fallbacks=0
    itr=(np.load(out/f"step_{i:04d}.npy",allow_pickle=False) for i in range(steps)) if replay else base.propose(K,H,scale,steps)
    for i,c in enumerate(itr):
        assert np.array_equal(c[0],B)
        if not replay:np.save(out/f"step_{i:04d}.npy",c,allow_pickle=False)
        m,ss=prior.mass_residual(c,K,H,lam,helper)
        if i%stride==0:
            anchor=c[0].copy()
            mat_anchor,old_anchor,rec=coupled(anchor,ks,K,N,table,lam)
            rec["anchor_index"]=i
            anchors+=1;improved+=int(mat_anchor<old_anchor)
            points+=rec.get("exact_factor_points",0);fallbacks+=rec.get("gershgorin_points",0)
        S,H0,_,_=sums(c[0],ks)
        ds,dh,_,_=sums(c[0]-anchor,ks)
        diff=signed.joint(ds,dh,lam)
        # The null terms are constant in x; adding the ordinary perturbation
        # bound is valid both on pointwise trace-free and integrated fields.
        tri=signed.joint(S,H0,lam)
        g0=min(tri,mat_anchor+diff)
        # Old scalar comparison uses the same signed-strain anchor construction
        # as GLOBAL-05, not the looser combined anchor+difference majorant.
        sa=F(rec.get("signed_strain","0"))
        old0=signed.joint(min(S,sa+ds),H0,lam)
        g=g0/H;old_g=old0/H
        for j in range(1,4):
            sj,hj,_,_=sums(c[j],ks)
            z=signed.joint(sj,hj,lam)/(H*(j+1))
            g+=z;old_g+=z
        old_g=min(prior.ceilq(old_g),prior.growth_mass(c,ks,H,lam))
        g=min(prior.ceilq(g),old_g)
        chosen=prior.choose(x,m,g,F(1,H),const)
        if chosen is None:
            failure=dict(interval=i,reason="NO_ADAPTIVE_CAP_CLOSED",x=str(x),g=str(g),old_g=str(old_g),m=str(m))
            break
        end,peak,M,cap,d,extra,exponent=chosen
        B1=np.sum(c,axis=0,dtype=np.int64);U1=base.rms_bound(B1,ks)
        row=dict(i=i,t1=str(F(i+1,H)),x=str(x),m=str(m),g=str(g),old_g=str(old_g),
            end=str(end),peak=str(peak),split=M,cap=str(cap),d=str(d),extra_rate=str(extra),
            reference_H1=str(U1),anchor=rec,residual_weighted_norm_squared_integer=[str(s) for s in ss])
        rows.append(row);reached=i+1;B=B1;x=end;growth+=g;old_growth+=old_g;mass+=m
        print("NS_GLOBAL_SYSTEM_06_STEP "+json.dumps(dict(i=i,t=float(F(i+1,H)),end=float(end),
             peak=float(peak),g=float(g),old_g=float(old_g),d=float(d),m=float(m),
             split=M,cap=float(cap),reference_H1=float(U1))),flush=True)
        if U1+x<F(1,5):tail=True
        if tail and scale=="1":break
    report=dict(schema="NS_GLOBAL_SYSTEM_06",K=K,H=H,scale=scale,lambda_weight=lam,N=N,stride=stride,
        requested_steps=steps,closed_steps=reached,reached=str(F(reached,H)),error_bound_float=float(x),
        integrated_matrix_growth=float(growth),integrated_global05_growth=float(old_growth),
        growth_reduction=float(1-growth/old_growth) if old_growth else 0.,
        integrated_residual_mass=float(mass),anchors=anchors,improved_anchors=improved,
        exact_factor_points=points,gershgorin_points=fallbacks,failure=failure,small_H1_tail_proved=tail,
        datum_regularity="ANALYTIC_SUFFICIENT_BOUND_REPLAYED" if tail else "UNKNOWN",
        universal_regularity="UNKNOWN",registered_nhc_certificate=False,
        scope="Exact sampled matrix upper bounds with whole-space enclosure, null quadratic constraints, full residual and dissipative error tube; independent review required.",rows=rows)
    (out/"proof.json").write_text(json.dumps(report,indent=2))
    print("NS_GLOBAL_SYSTEM_06_SUMMARY "+json.dumps({k:v for k,v in report.items() if k!="rows"}),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for n in ("K","H","steps","lam","N","stride"):p.add_argument("--"+n,type=int,required=True)
    p.add_argument("--scale",required=True);p.add_argument("--helper",required=True)
    p.add_argument("--out",type=Path,required=True);p.add_argument("--replay",action="store_true")
    a=p.parse_args();run(a.K,a.H,a.scale,a.steps,a.lam,a.N,a.stride,a.helper,a.out,a.replay)
