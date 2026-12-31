"""One fixed terminal. Actual pressure, weighted block Gram, and direct p3 budget.
Run with BLAS threads set to 1. K steps Simpson_subintervals physical_grid."""
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from scipy.fft import fft2,ifft2
import json,sys
def projection(a,b):
    # row-normalized probes, direct SVD, no squaring of condition number
    norm=np.linalg.norm(a,axis=1)
    live=norm>np.max(norm)*1e-13
    u,s,v=np.linalg.svd(a[live]/norm[live,None],full_matrices=False)
    m=s>s[0]*1.e-10
    q=v@b
    return dict(rank=int(m.sum()),fraction=float(q[m]@q[m]/(b@b)),
                fraction_tol_1e7=float(q[s>s[0]*1e-7]@q[s>s[0]*1e-7]/(b@b)),
                cond=float(s[0]/s[m][-1]))
def run(K,N,I,M,adapt=False,observer=None):
    assert N%I==0 and I%2==0 and M>8*K
    n=2*K+1; size=n*n; nu=.02;dt=1./N
    g=np.arange(-K,K+1)
    x,y=[z.ravel() for z in np.meshgrid(g,g,indexing='ij')]
    ksq=x*x+y*y
    i,j,d=[],[],[]
    for h,(a,b) in enumerate(zip(x,y)):
        for dx,dy,z in [(0,-1,a),(0,1,-a),(-1,0,b),(1,0,-b)]:
            if abs(a+dx)<=K and abs(b+dy)<=K:
                i.append(h);j.append(h+n*dx+dy);d.append(z/2)
    A=csr_matrix((d,(i,j)),shape=(size,size))
    assert (A+A.T).nnz==0
    def rk(w,t,back=False):
        sign=1 if back else -1
        def rhs(z,delta):
            return sign*np.exp(-nu*(t-sign*delta))*(A@z)-nu*ksq[:,None]*z
        a=rhs(w,0);b=rhs(w+.5*dt*a,.5*dt)
        c=rhs(w+.5*dt*b,.5*dt);d=rhs(w+dt*c,dt)
        return w+(dt/6)*(a+2*b+2*c+d)
    def ft(f):
        return fft2(f,norm='forward')[...,x%M,y%M]
    def real(f):
        a=np.zeros((*f.shape[:-1],M,M),complex);a[...,x%M,y%M]=f
        return ifft2(a,norm='forward').real
    gx,gy=np.meshgrid(*([2*np.pi*np.arange(M)/M]*2),indexing='ij')
    u0=ft(np.stack([np.sin(gy),np.sin(gx)])).imag
    b0=ft(np.stack([-np.sin(gx)*np.cos(gy),-np.cos(gx)*np.sin(gy)])).imag
    v=ft(np.cos(gx)+np.cos(gy)-np.cos(gx+gy)).real[:,None]
    ww={0:v[:,0]}
    for h in range(N):
        v=rk(v,h*dt)
        if (h+1)%(N//I)==0:ww[h+1]=v[:,0]
    exps=[(a,p-a-c,c) for p in (4,6,8) for c in range(0,p,2) for a in range(p-c+1)]
    def grad_vec(f):
        return (x*f[...,0,:]+y*f[...,1,:])/np.sqrt(np.maximum(ksq,1))
    def obs(h,B):
        t=h*dt
        vel=np.vstack([1j*u0*np.exp(-nu*t),ww[h]])
        b=b0*np.exp(-2*nu*t)
        u=real(vel);a=real(vel@B)
        force=grad_vec(b)
        g=real(1j*b@B)
        speed=np.linalg.norm(u,axis=0)
        sa=np.linalg.norm(a,axis=0)
        def pair(f,v):return np.mean(np.sum(f*v,axis=0))
        def dJ(z,az):return ft(z[:2]*az).imag
        def dual(f):return f@B.T
        tests=[]
        for p in [4]:
            cent=dual(dJ(a,sa**(p-2)))
            tests.extend([cent,dJ(u,speed**(p-2))-cent])
        def mono(e):
            out=np.zeros_like(a[:2])
            for s in (0,1):
                if not e[s]:continue
                out[s]=e[s]
                for j in range(3):out[s]*=a[j]**(e[j]-int(j==s))
            return out
        moments=ft(np.array([mono(e) for e in exps])).imag
        tests.extend(dual(moments))
        assert len(tests)==49
        cent=dual(dJ(a,sa))
        tests.extend([cent,dJ(u,speed)-cent])
        block=grad_vec(np.array(tests)); work=-block@force
        j3=-pair(speed*u[:2],real(1j*b)); cp=-pair(sa*a[:2],g)
        Du=np.stack([real(1j*k*vel) for k in (x,y)])
        G=np.mean(speed*np.sum(Du**2,axis=(0,1)))
        rder=np.divide(np.sum(Du*u,axis=1),speed,out=np.zeros_like(Du[:,0]),where=speed>0)
        D=np.mean(speed*np.sum(rder**2,axis=0))
        afull=np.concatenate([Du,np.zeros_like(Du[:1])]).transpose(1,0,2,3)
        tr2=np.einsum('ijab,jiab->ab',afull,afull)
        c=np.einsum('ijab,jab->iab',afull,u)
        ident=np.mean(speed*tr2+np.sum(c[:2]*rder,axis=0))
        par=np.sum(u[:2]*rder,axis=0)
        Jpar=np.mean(np.divide(par*par,speed,out=np.zeros_like(par),where=speed>0))
        X=np.mean(np.sum(Du**2,axis=(0,1)))
        F=.25*np.mean(speed**4-sa**4)+2*(149/25-269/300)*nu**2*X
        assert F>0.
        vals=dict(F=F,X=X,t=t,J3=j3,C3prime=cp,L3=np.mean(speed**3)/3,C3=np.mean(sa**3)/3,
                  Dg=G,Dm=D,Dpar=Jpar,div_weight=ident,
                  angular_margin=G+D-(47*D+93*Jpar)/36,
                  work_def=max(abs(j3-work[-2]-work[-1]),abs(cp-work[-2])),
                  b2=force@force,passive_def=np.linalg.norm(ww[h]@B-ww[N]),
                  snap49=projection(block[:49],force),snap51=projection(block,force))
        return vals,block,force
    B=np.eye(size);rows=[]
    for h in range(N,-1,-1):
        if h%(N//I)==0:rows.append(obs(h,B))
        if h:B=rk(B,h*dt,True)
    rows=rows[::-1]
    if observer is not None:
        return observer(rows, nu, (K, N, I, M))
    wt=np.ones(I+1);wt[1:-1:2]=4.;wt[2:-1:2]=2.;wt/=3*I
    # Compress each time by an orthogonal QR on tests and pressure together.
    # This preserves all inner products needed for either time weighting.
    pieces=[np.linalg.qr(np.vstack([r[1],r[2]]).T,mode='r').T for r in rows]
    full=np.concatenate([np.sqrt(f)*r for f,r in zip(wt,pieces)],axis=1)
    all_mat=full[:-1];all_b=full[-1]
    # Original Gram weight. Transform BOTH sides reciprocally, so that
    # minus the inner product of projected source and probe stays the same.
    weight=np.array([r[0]['F']/nu for r in rows])
    weighted=np.concatenate([np.sqrt(f)*np.vstack([np.sqrt(w)*r[:-1],r[-1]/np.sqrt(w)])
                             for w,f,r in zip(weight,wt,pieces)],axis=1)
    w_mat=weighted[:-1]; w_b=weighted[-1]
    pair_res=np.max(np.abs(w_mat@w_b-all_mat@all_b))
    weighted_info=dict(action=w_b@w_b,block51=projection(w_mat,w_b),
           weight_pair_def=pair_res,poly={},
           local=sum(f*r[0]['snap49']['fraction']*r[0]['b2']/w
                     for w,f,r in zip(weight,wt,rows))/(w_b@w_b))
    poly={}
    for k in (0,1,2,3,4):
        pol=np.polynomial.legendre.legvander(np.linspace(-1.,1.,I+1),k)
        weighted_info['poly'][k]=projection(np.concatenate(
            [np.sqrt(f*w)*np.vstack([v*r[:49] for v in pp])
             for w,f,r,pp in zip(weight,wt,pieces,pol)],axis=1),w_b)
        poly[k]=projection(np.concatenate([np.sqrt(f)*np.vstack([v*r[:49] for v in pp])
                  for f,r,pp in zip(wt,pieces,pol)],axis=1),all_b)
    if adapt:
        # Keep the SAME Gram and pressure. Divide each temporal basis by F/nu.
        adjusted={}
        for k in range(5):
            pol=np.polynomial.legendre.legvander(np.linspace(-1.,1.,I+1),k)
            adjusted[k]=projection(np.concatenate(
                [np.sqrt(f/w)*np.vstack([v*r[:49] for v in pp])
                 for w,f,r,pp in zip(weight,wt,pieces,pol)],axis=1),w_b)
        result=dict(K=K,N=N,I=I,M=M,action=w_b@w_b,original=weighted_info['poly'],
                    adjusted=adjusted)
        Path('adjusted_%d_%d_%d_%d.json'%(K,N,I,M)).write_text(json.dumps(result,indent=2)+'\n')
        print(result,flush=True)
        return
    sub={}
    for k in (1,2,4,8,16):
        if I%(2*k):continue
        L=I//k
        a=np.ones(L+1);a[1:-1:2]=4;a[2:-1:2]=2;a/=3*I
        paid=0
        for j in range(k):
            win=np.concatenate([np.sqrt(f)*r for f,r in zip(a,pieces[j*L:j*L+L+1])],axis=1)
            paid+=projection(win[:49],win[-1])['fraction']*np.sum(win[-1]**2)
        sub[k]=paid/(all_b@all_b)
    local=sum(w*r[0]['snap49']['fraction']*r[0]['b2'] for w,r in zip(wt,rows))/(all_b@all_b)
    data=[r[0] for r in rows]
    def calc(k):return np.array([v[k] for v in data])
    def change(k):return data[-1][k]-data[0][k]
    detail=dict(weighted=weighted_info,K=K,N=N,I=I,M=M,nu=nu,T=1.,poly=poly,windows=sub,local=local,block49=projection(all_mat[:49],all_b),
         block51=projection(all_mat,all_b),snapshot0=data[0]['snap49'],
         action=all_b@all_b,action_exact=(1-np.exp(-4*nu))/(8*nu),
         J3=wt@calc('J3'),absJ3=wt@abs(calc('J3')),deltaL3=change('L3'),
         price=nu*(wt@(calc('Dg')+calc('Dm'))),deltaC3=change('C3'),workC3=wt@calc('C3prime'),
         max_div_error=max(abs(calc('div_weight'))),max_work_error=max(calc('work_def')),
         min_directional_margin=min(calc('angular_margin')),max_passive_error=max(calc('passive_def')))
    detail['def_L3']=abs(detail['deltaL3']+detail['price']-detail['J3'])
    detail['def_C3']=abs(detail['deltaC3']-detail['workC3'])
    out=dict(summary=detail,rows=data)
    Path('block_%d_%d_%d_%d.json'%(K,N,I,M)).write_text(json.dumps(out,indent=2)+'\n')
    print(detail,flush=True)
if __name__=='__main__':run(*[int(a) for a in sys.argv[1:5]],adapt='--adapt' in sys.argv[5:])

