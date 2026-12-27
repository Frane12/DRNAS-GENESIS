#!/usr/bin/env python3
"""Full actual periodic snapshot centered Fisher covariance J and signed J' audit.
No new spectral cutoff, epsilon fixed, nonpolynomial quadrature must be refined.
Alla derivatives evaluated from retained native u; pressure source padded >4K.
"""
import argparse,json,math,shutil,gc,os
from pathlib import Path
import numpy as np
from scipy import fft
import compact_evolve as C
NU=1e-8
EPS=1./16 # fixed across times and resolutions, normalized mean density rho
PAIRS=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]
def close(a,b,scale=0.):
    assert abs(a-b)<2e-7*max(1.,abs(a),abs(b),abs(scale)),(a,b,scale)
def grid(g,u,row,N,root):
    root.mkdir();shape=(N,)*3;rshape=(N,N,N//2+1);rb=8*N**3;sb=16*math.prod(rshape)
    assert N>4*g.cut and N%2==0
    assert shutil.disk_usage(root).free>25*rb+2*sb+2*C.GB
    kz=N//2+1;k=g.k;flat=np.empty(g.size,np.int64)
    for sl in g.chunks():
        ks=k[:,sl].astype(np.int64);flat[sl]=((ks[0]%N)*N+(ks[1]%N))*kz+ks[2]
    def real(name):return np.memmap(root/(name+".bin"),dtype=np.float64,mode="w+",shape=shape)
    def drop(a,flush=True):C.drop(a,flush=flush)
    def guard():
        v=C.mem_available();limit=C.mem_limit();anon=C.cgroup_anon()
        if limit is not None and anon is not None:v=min(v,limit-anon)
        assert v>3*max(rb,sb)+int(.65*C.GB),(v,rb,sb)
    def inv(fn,dest):
        guard();f=np.zeros(rshape,np.complex128)
        for sl in g.chunks():f.reshape(-1)[flat[sl]]=fn(sl)
        a=fft.irfftn(f,s=shape,axes=(-3,-2,-1),norm="forward",workers=1,overwrite_x=True)
        dest[:]=a;del f,a;drop(dest)
    cyc=((1,2),(2,0),(0,1))
    def om(i,sl):
        j,l=cyc[i];return 1j*(k[j,sl]*u[l,sl]-k[l,sl]*u[j,sl])
    def sm(i,j,sl):return .5j*(k[j,sl]*u[i,sl]+k[i,sl]*u[j,sl])
    smap={(i,j):real(f"S{i}{j}") for i,j in PAIRS}
    def S(i,j):return smap[min(i,j),max(i,j)]
    size=max(1,(16*1024**2)//(N*N*8))
    def slabs():
        for j in range(0,N,size):yield slice(j,min(j+size,N))
    w=[real("w"+str(i)) for i in range(3)]
    for i in range(3):inv(lambda sl,i=i:om(i,sl),w[i])
    for i,j in PAIRS:inv(lambda sl,i=i,j=j:sm(i,j,sl),S(i,j))
    Z=row["Z"];Y=row["H"];kmean=Y/Z;vol=N**3
    rho=real("rho");st=real("stretch");dis=real("diss");T=real("T");Hn=real("HessianVnorm")
    gv=[real("gradV"+str(i)) for i in range(3)]
    gtrans=real("gradOmegaTransverse")
    orientation={name:{key:0. for key in ("grad_total","grad_long","grad_trans","grad_low_unresolved","hess_total","hess_long","hess_trans","hess_low_unresolved","centered_hess_long","centered_hess_trans","centered_hess_low_unresolved")} for name in ("all","rho<eps","eps<=rho<1","1<=rho<4","4<=rho<16","rho>=16","transverse_gradient_majority","nonmajority_resolved_gradient")}
    def orientation_masks(sl,after=False):
        rr=rho[sl];active=rr>=EPS;major=active&(2*gtrans[sl]>=dis[sl])&(dis[sl]>0.) if after else np.zeros(rr.shape,dtype=bool)
        return (True,~active,active&(rr<1.),(rr>=1.)&(rr<4.),(rr>=4.)&(rr<16.),rr>=16.,major,active&~major)
    Jd=[real("tmp"+str(i)) for i in range(3)];temp=real("temp")
    Wcenter=0.;rho_average=0.;Pcheck=0.;cov={k:0. for k in ("q_squared","gradq_S","gradq_mixed","F_mixed","gradomega_A","hessian_omega","F_pressure")}
    # Store only rho, stretching, T and dissipation; all vector derivatives are reused.
    for sl in slabs():
        rr=rho[sl];rr[:]=sum(a[sl]**2 for a in w)/Z
        Wcenter+=float(np.sum(rr*np.log(rr+EPS)));rho_average+=float(np.sum(rr))
        ss=st[sl];ss[:]=0.;tt=T[sl];tt[:]=0.
        for i in range(3):
            q=sum(S(i,j)[sl]*w[j][sl] for j in range(3))
            ss+=w[i][sl]*q;tt+=q*q/Z
        Pcheck+=float(np.sum(ss));dis[sl]=0.;Hn[sl]=0.;gtrans[sl]=0.
    Wcenter/=vol;rho_average/=vol;Pcheck/=vol;close(rho_average,1.);close(Pcheck,row["P"])
    def center(sl):return np.log(rho[sl]+EPS)-Wcenter
    for sl in slabs():cov["q_squared"]+=float(np.sum(center(sl)*T[sl]))
    # First derivatives: dS symmetric; dOmega acts by cross product with dω,
    # hence ω·dA dω=ω·dS dω exactly; this equals dω·dS ω.
    for d in range(3):
        for i in range(3):inv(lambda sl,i=i,d=d:1j*k[d,sl]*om(i,sl),Jd[i])
        for sl in slabs():
            rr=rho[sl];ww=[a[sl] for a in w];dw=[a[sl] for a in Jd]
            total=sum(a*a for a in dw);dis[sl]+=total
            active=rr>=EPS;norm2=Z*rr;dot=sum(a*b for a,b in zip(ww,dw));cross2=sum((ww[(i+1)%3]*dw[(i+2)%3]-ww[(i+2)%3]*dw[(i+1)%3])**2 for i in range(3))
            lo=np.divide(dot*dot,norm2,out=np.zeros_like(total),where=active);tr=np.divide(cross2,norm2,out=np.zeros_like(total),where=active);low=np.where(active,0.,total)
            gtrans[sl]+=tr
            close(float(np.sum(total)),float(np.sum(lo+tr+low)))
            for dest,mask in zip(orientation.values(),orientation_masks(sl)[:6]):
                for key,val in zip(("grad_total","grad_long","grad_trans","grad_low_unresolved"),(total,lo,tr,low)):dest[key]+=float(np.sum(val,where=mask))
            gv[d][sl]=2*sum(a*b for a,b in zip(ww,dw))/Z/(rr+EPS)
            z=sum(dw[i]*S(i,j)[sl]*dw[j] for i in range(3) for j in range(3))
            x=-4*NU*z/Z;T[sl]+=x;cov["gradq_S"]+=float(np.sum(center(sl)*x))
        for i,j in PAIRS:
            inv(lambda sl,i=i,j=j,d=d:1j*k[d,sl]*sm(i,j,sl),temp)
            for sl in slabs():
                x=Jd[i][sl]*w[j][sl]
                if i!=j:x=x+Jd[j][sl]*w[i][sl]
                z=temp[sl]*x/Z
                t1=-4*NU*z;t2=-2*NU*z
                T[sl]+=t1+t2;cb=center(sl)
                cov["gradq_mixed"]+=float(np.sum(cb*t1));cov["F_mixed"]+=float(np.sum(cb*t2))
        for a in [dis,T,gv[d],gtrans]:drop(a)
        print("FISHER_FIRST_DIRECTION",d,flush=True)
    # Hessian ω, gradω:(gradω A); reuse pairwise gradient products.
    # Completed gradient fraction fixes the same instantaneous orientation partition for all Hessian terms.
    for sl in slabs():
        active=rho[sl]>=EPS;total=dis[sl];tr=gtrans[sl];lo=np.where(active,total-tr,0.);low=np.where(active,0.,total)
        for dest,mask in zip(list(orientation.values())[-2:],orientation_masks(sl,True)[-2:]):
            for key,val in zip(("grad_total","grad_long","grad_trans","grad_low_unresolved"),(total,lo,tr,low)):dest[key]+=float(np.sum(val,where=mask))
    hr=real("HessianRhoComponent");hextra=real("HessOmegaComponentNorm")
    for d,j in PAIRS:
        count=1 if d==j else 2
        for sl in slabs():hr[sl]=0.;temp[sl]=0.;hextra[sl]=0.
        for i in range(3):
            inv(lambda sl,i=i,d=d:1j*k[d,sl]*om(i,sl),Jd[0])
            if d!=j:inv(lambda sl,i=i,j=j:1j*k[j,sl]*om(i,sl),Jd[1])
            inv(lambda sl,i=i,d=d,j=j:-(k[d,sl].astype(np.float64)*k[j,sl])*om(i,sl),Jd[2])
            for sl in slabs():
                gj=Jd[0][sl] if d==j else Jd[1][sl]
                prod=Jd[0][sl]*gj;dd=Jd[2][sl]
                hr[sl]+=2*(prod+w[i][sl]*dd)/Z;temp[sl]+=w[i][sl]*dd;hextra[sl]+=dd*dd
                t1=2*NU*count*S(d,j)[sl]*prod/Z;t2=2*NU**2*count*dd*dd/Z
                T[sl]+=t1+t2;cb=center(sl)
                cov["gradomega_A"]+=float(np.sum(cb*t1));cov["hessian_omega"]+=float(np.sum(cb*t2))
        for sl in slabs():
            hv=hr[sl]/(rho[sl]+EPS)-gv[d][sl]*gv[j][sl]
            Hn[sl]+=count*hv*hv
            rr=rho[sl];active=rr>=EPS;norm2=Z*rr;total=count*hextra[sl]
            lo=np.divide(count*temp[sl]**2,norm2,out=np.zeros_like(total),where=active)
            # Difference form preserves exact common norm ownership; retain/report any numerical residual.
            tr=np.where(active,total-lo,0.);low=np.where(active,0.,total)
            close(float(np.sum(total)),float(np.sum(lo+tr+low)))
            assert float(np.min(tr))>=-1e-8*max(1.,float(np.max(total)))
            cfac=2*NU**2/Z*center(sl)
            for dest,mask in zip(orientation.values(),orientation_masks(sl,True)):
                for key,val in zip(("hess_total","hess_long","hess_trans","hess_low_unresolved","centered_hess_long","centered_hess_trans","centered_hess_low_unresolved"),(total,lo,tr,low,cfac*lo,cfac*tr,cfac*low)):dest[key]+=float(np.sum(val,where=mask))
        drop(Hn);drop(T)
        print("FISHER_HESSIAN_PAIR",d,j,flush=True)
    del hr,hextra;gc.collect();os.remove(root/"HessianRhoComponent.bin");os.remove(root/"HessOmegaComponentNorm.bin")
    for v in orientation.values():
        for key in v:v[key]/=vol
        v["transverse_gradient_fraction"]=v["grad_trans"]/v["grad_total"] if v["grad_total"]>0 else None
        v["transverse_hessian_fraction"]=v["hess_trans"]/v["hess_total"] if v["hess_total"]>0 else None
    # Pressure source exact quadratic support 2K; N>4K avoids aliases.
    for sl in slabs():
        ss=temp[sl];ss[:]=-.5*Z*rho[sl]
        for i,j in PAIRS:ss+=(1 if i==j else 2)*S(i,j)[sl]**2
    drop(temp);guard();ph=fft.rfftn(temp,axes=(-3,-2,-1),norm="forward",workers=1,overwrite_x=False)
    mean_pressure=complex(ph[0,0,0]);close(abs(mean_pressure),0.,Z)
    kf=fft.fftfreq(N,1/N);kr=fft.rfftfreq(N,1/N)
    for sl in slabs():
        den=kf[sl,None,None]**2+kf[None,:,None]**2+kr[None,None,:]**2
        ph[sl]=np.divide(ph[sl],den,out=np.zeros_like(ph[sl]),where=den>0)
    # Store ph file-backed so only one fresh Hessian FFT and output allocate.
    pp=np.memmap(root/"pressure.bin",dtype=np.complex128,mode="w+",shape=rshape);pp[:]=ph;del ph;drop(pp)
    for i,j in PAIRS:
        guard();full=np.empty(rshape,np.complex128)
        for sl in slabs():
            ks=[kf[sl,None,None],kf[None,:,None],kr[None,None,:]]
            full[sl]=-ks[i]*ks[j]*pp[sl]
        drop(pp,False);a=fft.irfftn(full,s=shape,axes=(-3,-2,-1),norm="forward",workers=1,overwrite_x=True);temp[:]=a;del a,full;drop(temp)
        for sl in slabs():
            t=-(1 if i==j else 2)*w[i][sl]*w[j][sl]*temp[sl]/Z;T[sl]+=t
            cov["F_pressure"]+=float(np.sum(center(sl)*t))
        drop(T)
        print("FISHER_PRESSURE_PAIR",i,j,flush=True)
    cov={k:v/vol for k,v in cov.items()}
    keys=("C","I","N","D_Hess","mean_g","gradomega2","centered_T","raw_T","minus4kC","g_squared","strain","hessian_reaction","source","net","positive_net","negative_net","measure")
    sums={name:{key:0. for key in keys} for name in ("all","rho<1","1<=rho<4","4<=rho<16","rho>=16","positive_stretch","positive_stretch_and_g","positive_stretch_g_and_net","positive_stretch_g_covT_and_net","transverse_majority_positive_stretch_g_net","resolved_nonmajority_positive_stretch_g_net")}
    for sl in slabs():
        rr=rho[sl];epsrho=rr+EPS;cb=center(sl)
        gg=(st[sl]-NU*dis[sl])/Z-kmean*rr;Cpoint=cb*gg
        gg2=sum(a[sl]**2 for a in gv);hf=Hn[sl]
        ss=sum(gv[i][sl]*S(i,j)[sl]*gv[j][sl] for i in range(3) for j in range(3))
        ct=cb*T[sl];kc=-4*kmean*Cpoint;g2=2*gg*gg/epsrho
        strain=-NU*epsrho*ss;dr=-NU**2*epsrho*hf;src=ct+kc+g2+strain;net=src+dr
        vals=(Cpoint,epsrho*gg2,epsrho*gg2**2,epsrho*hf,gg,dis[sl],ct,T[sl],kc,g2,strain,dr,src,net,np.maximum(net,0.),np.minimum(net,0.),np.ones(rr.shape))
        pos=st[sl]>0;gp=gg>0;np_=net>0
        major=(rr>=EPS)&(2*gtrans[sl]>=dis[sl])&(dis[sl]>0.)
        masks=(True,rr<1.,(rr>=1.)&(rr<4.),(rr>=4.)&(rr<16.),rr>=16.,pos,pos&gp,pos&gp&np_,pos&gp&np_&(ct>0),major&pos&gp&np_,(rr>=EPS)&~major&pos&gp&np_)
        for d,mask in zip(sums.values(),masks):
            for key,x in zip(keys,vals):d[key]+=float(np.sum(x,where=mask))
    for d in sums.values():
        for key in d:d[key]/=vol
        d["J"]=d["C"]+NU*d["I"]/2
        d["N_over_D_Hess"]=d["N"]/d["D_Hess"] if d["D_Hess"]>0 else None
        d["Jprime"]=d["net"]
    a=sums["all"];close(a["mean_g"],0.,abs(kmean));close(a["gradomega2"],row["A"])
    close(a["centered_T"],math.fsum(cov.values()),sum(map(abs,cov.values())))
    close(a["Jprime"],math.fsum([a["centered_T"],a["minus4kC"],a["g_squared"],a["strain"],a["hessian_reaction"]]))
    for key in keys:close(a[key],sum(sums[b][key] for b in ("rho<1","1<=rho<4","4<=rho<16","rho>=16")),abs(a[key]))
    ot=orientation["all"];close(ot["grad_total"],a["gradomega2"]);close(ot["hess_total"],row["B"]);close(ot["hess_total"],ot["hess_long"]+ot["hess_trans"]+ot["hess_low_unresolved"]);close(cov["hessian_omega"],ot["centered_hess_long"]+ot["centered_hess_trans"]+ot["centered_hess_low_unresolved"])
    out=dict(N=N,epsilon=EPS,orientation_threshold_rho=EPS,orientation=orientation,Z=Z,Y=Y,k=kmean,B=Wcenter,mean_pressure_source=[mean_pressure.real,mean_pressure.imag],
             cov_T_components=cov,partition=sums,global_checks=dict(mean_rho=rho_average,P=Pcheck,A=a["gradomega2"],mean_g=a["mean_g"]),
             scope="N>4K for full quadratic pressure; nonpolynomial log/Fisher numerical quadrature. Partition diagnostics from a common spatial field, not independent budgets or particle paths.")
    del w,smap,gv,Jd,rho,st,dis,T,Hn,temp,pp,gtrans,rr,epsrho,cb,gg,Cpoint,gg2,hf,ss,ct,kc,g2,strain,dr,src,net,vals,pos,gp,np_,masks,mask,x
    gc.collect();shutil.rmtree(root);return out
def run(args):
    src=Path(args.state);meta=json.loads(src.with_suffix(".json").read_text());row=meta["row"]
    assert C.sha(src)==meta["checkpoint_sha256"]==args.sha and abs(row["t"]-args.time)<1e-13
    n=meta["n"];root=Path(args.work);root.mkdir();g=C.Compact(n,root/"native",1);u=g.vector("u");g.load(src,u)
    gs=[]
    for N in args.grids:
        v=grid(g,u,row,N,root/f"grid{N}");gs.append(v);print("FISHER_GRID",json.dumps(v),flush=True)
    out=dict(sha=args.sha,t=row["t"],n=n,cut=g.cut,grids=gs,scope="Full native periodic spatial snapshot. Native Galerkin history is not proof of continuum time evolution, and sampling does not track material particles or close global regularity.")
    Path(args.out).write_text(json.dumps(out,indent=2));print("FULL_FISHER_SNAPSHOT",json.dumps(out),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--state",required=True);p.add_argument("--sha",required=True);p.add_argument("--time",type=float,required=True);p.add_argument("--grids",type=int,nargs="+",required=True);p.add_argument("--work",required=True);p.add_argument("--out",required=True);run(p.parse_args())
