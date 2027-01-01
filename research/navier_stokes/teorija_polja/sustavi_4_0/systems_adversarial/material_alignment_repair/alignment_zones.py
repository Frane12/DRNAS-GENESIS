"""Alignment repair vs moving selector on the same full unforced oblique 3DNS.
Exact chain rules for smoothed strain eigenvalue; numerical material logit replay
with explicit projection residual. Two or more completed post-initial records.
"""
import argparse,json,os,time
os.environ.setdefault("OMP_NUM_THREADS","1")
import numpy as np
from scipy import fft
from scipy.special import expit
def run(N,dt,nu,eps,tau,J,T,out):
    N=np.array(N);Q=3*N//2;lens=np.sqrt([3.,2.,6.]);V=(2*np.pi)**3/np.prod(lens)
    K=(N-1)//3;ns=[np.rint(fft.fftfreq(n)*n).astype(int) for n in N]
    kn=np.array(np.meshgrid(*ns,indexing="ij"));k=kn*lens[:,None,None,None];k2=np.sum(k*k,0)
    inv=np.divide(1.,k2,out=np.zeros_like(k2),where=k2>0);mask=np.all(abs(kn)<=K[:,None,None,None],axis=0)
    def I(x):return fft.ifftn(x,axes=(-3,-2,-1),workers=1).real*np.prod(N)
    def F(x):return fft.fftn(x,axes=(-3,-2,-1),workers=1)/np.prod(N)
    def proj(x):return (x-k*np.sum(k*x,0)*inv)*mask
    def rhs(u):return proj(F(np.cross(I(u),I(1j*np.cross(k,u,axis=0)),axis=0)))-nu*k2*u
    X,Y,Z=np.meshgrid(*[2*np.pi*np.arange(n)/n for n in N],indexing="ij")
    u=proj(F(np.array([np.sin(Y)+eps*np.cos(Z),eps*(np.sin(X)+np.sin(Z)),np.sin(X)])))
    def en(u):return V*np.sum(abs(1j*np.cross(k,u,axis=0))**2)/2
    def energy(u):return V*np.sum(abs(u)**2)/2
    R0=en(u)
    nn=[np.rint(fft.fftfreq(n)*n).astype(int) for n in Q]
    pkn=np.array(np.meshgrid(*nn,indexing="ij"));pk=pkn*lens[:,None,None,None];pk2=np.sum(pk*pk,0);pinv=np.divide(1.,pk2,out=np.zeros_like(pk2),where=pk2>0)
    KL=(Q-1)//3;maskL=np.all(abs(pkn)<=KL[:,None,None,None],axis=0)
    assert np.all(K+2*KL<Q)
    ox=[np.where(abs(n)<=K[i])[0] for i,n in enumerate(ns)];px=[ns[i][ox[i]]%Q[i] for i in range(3)]
    def up(x):
        b=np.zeros(x.shape[:-3]+tuple(Q),complex)
        b[...,px[0][:,None,None],px[1][None,:,None],px[2][None,None,:]]=x[...,ox[0][:,None,None],ox[1][None,:,None],ox[2][None,None,:]]
        return b
    def qi(x):return fft.ifftn(x,axes=(-3,-2,-1),workers=1).real*np.prod(Q)
    def qf(x):return fft.fftn(x,axes=(-3,-2,-1),workers=1)/np.prod(Q)
    def grad(U):return np.moveaxis(qi(1j*pk[None,:]*U[:,None]),(0,1),(-2,-1))
    def gradL(L):return np.moveaxis(qi(1j*pk[None,:]*L[:,None]),1,-1)
    def l_rhs(u,L):
        if L is None:return None
        v=qi(up(u));l=qi(L)
        return -1j*np.sum(pk[None,:]*qf(l[:,None]*v[None,:]),axis=1)*maskL
    def f_rhs(u,L):return rhs(u),l_rhs(u,L)
    def stage(u,L,du,dL,h):return u+h*du,None if L is None else L+h*dL
    fd=lambda x,y:np.einsum("...ij,...ij->...",x,y)
    dot=lambda x,y:np.einsum("...i,...i->...",x,y)
    mv=lambda x,y:np.einsum("...ij,...j->...i",x,y)
    sym=lambda x:(x+x.swapaxes(-1,-2))*.5
    curl=lambda x:np.stack([x[...,2,1]-x[...,1,2],x[...,0,2]-x[...,2,0],x[...,1,0]-x[...,0,1]],axis=-1)
    mean=lambda x:V*np.mean(x,axis=(-3,-2,-1))
    scal=lambda x:float(V*np.mean(x))
    phase=np.array(np.meshgrid(*[2*np.pi*np.arange(n)/n for n in Q],indexing="ij"))
    eye=np.eye(3);errmax={}
    def track(name,x,scale):
        vals=float(np.max(abs(x))/max(float(scale),1e-300));errmax[name]=max(errmax.get(name,0.),vals)
    columns=["geometry","pressure_dev_material_receiver","pressure_dev_donor_1","pressure_dev_donor_2","pressure_dev_donor_3","pressure_iso","viscous_omega_grad","viscous_strain_hessian","viscous_mixed","viscous_boundary","velocity_projection_residual","selector_or_material_mask_residual"]
    def basics(U,Ut):
        A=grad(U);At=grad(Ut);S=sym(A);w=curl(A);Sw=mv(S,w);m=dot(w,w);P=dot(w,Sw)
        Pt=2*dot(curl(At),Sw)+dot(w,mv(sym(At),w))
        return A,At,S,w,Sw,m,P,Pt
    def selector(P,Pt):
        rms=np.sqrt(np.mean(P*P)+1e-24);rms_t=np.mean(P*Pt)/rms
        h=2.5*(P/rms-.75);ht=2.5*(Pt/rms-P*rms_t/rms**2)
        return qf(h)*maskL,qf(ht)*maskL
    def initialize(u,du):
        *_,P,Pt=basics(up(u),up(du));h,_=selector(P,Pt)
        return np.stack([h,qf(np.cos(phase[0]))*maskL,qf(np.cos(phase[2]))*maskL])
    def diag(u,du,L,Lt):
        U=up(u);Ut=up(du);v=np.moveaxis(qi(U),0,-1)
        A,At,S,w,Sw,m,P,Pt=basics(U,Ut)
        O=A-S;q=np.trace(A@A,axis1=-2,axis2=-1);ph=qf(q)*pinv
        H=np.moveaxis(qi(-pk[:,None]*pk[None,:]*ph),(0,1),(-2,-1))
        traceH=np.trace(H,axis1=-2,axis2=-1)
        track("poisson",traceH+q,np.max(abs(q)))
        eig,E=np.linalg.eigh(S);a=eig[...,-1]
        ev=np.exp((eig-a[...,None])/tau);den=ev.sum(-1);r=ev/den[...,None];f=a+tau*np.log(den);rho=(E*r[...,None,:])@E.swapaxes(-1,-2)
        B=m*f;Fgap=B-P;B0=m*a
        track("soft_gap_negative",np.minimum(Fgap,0),np.max(B))
        track("soft_bias",np.maximum(B-B0-m*tau*np.log(3),0),np.max(B))
        track("rho_trace",np.trace(rho,axis1=-2,axis2=-1)-1,1)
        def PBder(G):
            wG=curl(G);sG=sym(G)
            return np.stack([2*dot(wG,Sw)+dot(w,mv(sG,w)),2*dot(wG,w)*f+m*fd(rho,sG)])
        DP=PBder(At);Pt2,Bt=DP
        track("direct_Pt",Pt-Pt2,np.max(abs(Pt)))
        # Signed local physical source channels, pressure split below.
        geo=np.stack([dot(Sw,Sw),2*f*P-m*fd(rho,S@S+O@O)])
        iso=-traceH*m/3
        isoPB=np.stack([iso,iso])
        targetF=w[...,None]*w[...,None,:]-m[...,None,None]*rho
        track("tracefree_pressure_receiver",np.trace(targetF,axis1=-2,axis2=-1),np.max(m))
        Hdev=H-traceH[...,None,None]*eye/3
        pres=np.stack([-dot(w,mv(Hdev,w)),-m*fd(rho,Hdev)])
        track("pressure_gap",pres[1]-pres[0]-fd(H,targetF),np.max(abs(pres)))
        og=np.zeros_like(geo);hg=np.zeros_like(geo);mg=np.zeros_like(geo)
        gradPB=[];advA=np.zeros_like(A)
        # Stable divided differences using (r_i+r_j)/(2tau) * tanh(z)/z.
        pairs=[(0,1),(0,2),(1,2)];dd=[]
        for i,j in pairs:
            z=(eig[...,i]-eig[...,j])/(2*tau)
            rat=np.divide(np.tanh(z),z,out=np.ones_like(z),where=z!=0)
            dd.append((r[...,i]+r[...,j])*rat/(2*tau))
        for i in range(3):
            G=grad(1j*pk[i]*U);dS=sym(G);dw=curl(G);rhoB=fd(rho,dS)
            BtE=E.swapaxes(-1,-2)@dS@E;diagE=np.diagonal(BtE,axis1=-2,axis2=-1)
            D2=(np.sum(r*diagE**2,axis=-1)-np.sum(r*diagE,axis=-1)**2)/tau
            for (p,s),d0 in zip(pairs,dd):D2+=2*d0*BtE[...,p,s]**2
            track("negative_soft_hessian",np.minimum(D2,0),max(np.max(abs(D2)),1e-300))
            og[0]-=2*nu*dot(dw,mv(S,dw));og[1]-=2*nu*f*dot(dw,dw)
            hg[1]-=nu*m*D2
            mg[0]-=4*nu*dot(dw,mv(dS,w));mg[1]-=4*nu*dot(dw,w)*rhoB
            gradPB.append(PBder(G));advA+=G*v[...,i,None,None]
        gradPB=np.stack(gradPB,axis=-1)
        # Actual Galerkin residual, retains all unresolved force modes supported on the padded grid.
        er=Ut+qf(np.moveaxis(mv(A,v),-1,0))+1j*pk*ph+nu*pk2*U
        EA=grad(er);ere=PBder(EA)
        LA=At+advA-nu*grad(-pk2*U)
        track("gradient_PDE",LA+A@A+H-EA,np.max(abs(LA))+np.max(abs(A@A)))
        # Independent local chain-rule check: Lap P,B from Hessian quadratic chain
        # The nonlinear chain part for L(P,B) equals og+hg+mg.
        directL=PBder(LA)+og+hg+mg
        track("PB_chain",directL-geo-pres-isoPB-og-hg-mg-ere,np.max(abs(directL)))
        # Material labels: logit h and two independent donor logits, each transported by full u.
        l=qi(L);lt=qi(Lt);gl=gradL(L);dl=lt+dot(gl,v)
        Wm=expit(l[0]);Wmt=Wm*(1-Wm)*lt[0];gWm=Wm[...,None]*(1-Wm[...,None])*gl[0];Dm=Wm*(1-Wm)*dl[0]
        donors=np.stack([l[1],l[2],np.zeros_like(l[0])]);donors-=donors.max(0);donors=np.exp(donors);donors/=donors.sum(0)
        masks=np.concatenate([Wm[None],(1-Wm)[None]*donors],axis=0)
        track("partition",masks.sum(0)-1,1)
        # Moving production selector; same filtered h at initialization, no transport assumed.
        hs,hst=selector(P,Pt);h=qi(hs);ht=qi(hst);gh=np.moveaxis(qi(1j*pk*hs),0,-1)
        Ws=expit(h);Wst=Ws*(1-Ws)*ht;gWs=Ws[...,None]*(1-Ws[...,None])*gh;Ds=Wst+dot(gWs,v)
        # Same full Hessian split into four material donor sources; no deletion from NS.
        QH=qf(masks*q);Hs=np.moveaxis(qi(-pk[None,:,None]*pk[None,None,:]*(QH*pinv)[:,None,None]),(1,2),(-2,-1))
        track("pressure_source_partition",Hs.sum(0)-H,np.max(abs(H)))
        Hsdev=Hs-np.trace(Hs,axis1=-2,axis2=-1)[...,None,None]*eye/3
        prs=np.stack([-dot(w,mv(Hsdev,w)),-m*fd(rho,Hsdev)],axis=1)
        track("pressure_dev_sum",prs.sum(0)-pres,np.max(abs(pres)))
        PB=np.stack([P,B]);out=[]
        for W,Wt,gW,DW,label in [(Wm,Wmt,gWm,Dm,"material"),(Ws,Wst,gWs,Ds,"selector")]:
            val=mean(W*PB);eta=val[0]/val[1]
            deriv=mean(W*DP+Wt*PB)
            flux=-nu*mean(dot(gradPB,gW))
            membership=mean(DW*PB)
            parts=np.stack([mean(W*geo),*list(mean(W*prs)),mean(W*isoPB),mean(W*og),mean(W*hg),mean(W*mg),flux,mean(W*ere),membership],axis=0)
            rr=(parts[:,0]-eta*parts[:,1])/val[1]
            track("weighted_PB_balance",deriv-parts.sum(0),max(np.max(abs(deriv)),np.max(abs(parts))))
            out.append(dict(label=label,PB=val.tolist(),eta=float(eta),eta_exact=float(val[0]/scal(W*B0)),soft_bias=float((val[1]-scal(W*B0))/val[1]),dPB=deriv.tolist(),parts=parts.tolist(),ratio_parts=rr.tolist(),eta_dot=float((deriv[0]-eta*deriv[1])/val[1]),ratio_residual=float((deriv[0]-eta*deriv[1])/val[1]-rr.sum()),volume=scal(W)))
        diff=np.maximum(Ws-Wm,0);lost=np.maximum(Wm-Ws,0);bs=scal(Ws*B);bm=scal(Wm*B)
        overlap=dict(new_weight_capacity_fraction=scal(diff*B)/bs,lost_weight_capacity_fraction=scal(lost*B)/bm,selector_soft_material_overlap=scal(Ws*Wm*B)/bs,selector_capacity=bs,material_capacity=bm,mask_error_L2=float(np.sqrt(np.mean(Dm*Dm))),mask_error_max=float(np.max(abs(Dm))),logit_rate_residual=float(np.sqrt(np.mean(dl*dl))),logit_tail=float(np.sqrt(np.sum(abs(L[...,np.max(np.abs(pkn)/KL[:,None,None,None],axis=0)>=.8])**2))/max(np.sqrt(np.sum(abs(L)**2)),1e-300)))
        return out,overlap
    rows=[];L=None;du=rhs(u);Lt=None;zz=en(u);j=0;prev=None;start=time.time();rec0=[];over0=None
    vals=np.zeros((2,len(columns)));pbtot=np.zeros((2,len(columns),2));raterr=np.zeros(2);max_res=np.zeros(2);max_mask=0.;last_t=0.
    for i in range(1,round(T/dt)+1):
        a,b=du,Lt
        u2,L2=stage(u,L,a,b,dt/2);c,d=f_rhs(u2,L2)
        u3,L3=stage(u,L,c,d,dt/2);e,f0=f_rhs(u3,L3)
        u4,L4=stage(u,L,e,f0,dt);g,h=f_rhs(u4,L4)
        u=proj(u+dt*(a+2*c+2*e+g)/6)
        if L is not None:L=(L+dt*(b+2*d+2*f0+h)/6)*maskL
        du,Lt=f_rhs(u,L);zz=en(u);t=i*dt
        if L is None:
            if zz<R0*2:continue
            L=initialize(u,du);Lt=l_rhs(u,L);j=1
            prev,over0=diag(u,du,L,Lt);rec0=prev;last_t=t
            print("initialized",t,zz/R0,prev[0]["eta"],prev[1]["eta"],flush=True)
            assert abs(prev[0]["eta"]-prev[1]["eta"])<1e-12
            continue
        cur,over=diag(u,du,L,Lt)
        vals+=dt/2*(np.array([x["ratio_parts"] for x in prev])+np.array([x["ratio_parts"] for x in cur]))
        pbtot+=dt/2*(np.array([x["parts"] for x in prev])+np.array([x["parts"] for x in cur]))
        raterr+=dt/2*(np.array([x["ratio_residual"] for x in prev])+np.array([x["ratio_residual"] for x in cur]))
        max_mask=max(max_mask,over["mask_error_max"])
        prev=cur
        if zz>=R0*2**(j+1) or i==round(T/dt):
            complete=bool(zz>=R0*2**(j+1));row=dict(record=j+1,complete=complete,t0=last_t,t=t,Z_ratio=zz/R0,energy=energy(u),overlap0=over0,overlap1=over,max_mask_error=max_mask,receivers=[])
            for k0 in range(2):
                change=cur[k0]["eta"]-rec0[k0]["eta"];pbchange=np.array(cur[k0]["PB"])-np.array(rec0[k0]["PB"])
                row["receivers"].append(dict(label=cur[k0]["label"],start=rec0[k0],end=cur[k0],eta_change=change,integrated_ratio_channels=vals[k0].tolist(),integrated_PB_channels=pbtot[k0].tolist(),ratio_integral_residual=float(change-vals[k0].sum()),ratio_residual_from_weighted_PDE=float(raterr[k0]),PB_integral_residual=(pbchange-pbtot[k0].sum(0)).tolist()))
            rows.append(row);print("record",j+1,"t",t,"ratio",zz/R0,"material",row["receivers"][0]["eta_change"],"selector",row["receivers"][1]["eta_change"],"new",over["new_weight_capacity_fraction"],"closure",[x["ratio_integral_residual"] for x in row["receivers"]],"elapsed",time.time()-start,flush=True)
            data=dict(N=N.tolist(),Q=Q.tolist(),dt=dt,nu=nu,eps=eps,tau=tau,R0=R0,columns=columns,max_relative_identity_errors=errmax,rows=rows)
            open(out,"w").write(json.dumps(data,indent=2))
            if not complete or j+1>=J:break
            j+=1;rec0=cur;over0=over;last_t=t;vals*=0;pbtot*=0;raterr*=0;max_mask=0.
    return data
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--N",nargs=3,type=int,default=[12,96,12]);p.add_argument("--dt",type=float,default=.02);p.add_argument("--nu",type=float,default=1e-5);p.add_argument("--eps",type=float,default=.002);p.add_argument("--tau",type=float,default=.15);p.add_argument("--J",type=int,default=3);p.add_argument("--T",type=float,default=4.);p.add_argument("--out",required=True);a=p.parse_args();run(a.N,a.dt,a.nu,a.eps,a.tau,a.J,a.T,a.out)
