#!/usr/bin/env python3
"""Signed physical enstrophy-excess ledger, untruncated native periodic snapshots.
The nonspectral threshold functions are C2; spatial quadrature is numerical and
must be refined. No material trajectories or continuum-time certification.
"""
import argparse,json,math,os,shutil,gc
from pathlib import Path
import numpy as np
from scipy import fft
import compact_evolve as C
NU=1e-8
LAMBDAS=(2500.,10000.,40000.,160000.,640000.)
RHO_STAR=1. # fixed density scale in native periodic mean-normalized g=|omega|²/M convention
# Fixed absolute thresholds for all lanes and times; epsilon=lambda/8.
# Phi'=3z^2-2z^3 on 0<z<1, Phi''=6z(1-z)/epsilon.
# Phi(e)=epsilon(z^3-z^4/2)+max(e-lambda-epsilon,0).
def weights(e,lam):
    eps=lam/8.;z=np.clip((e-lam)/eps,0.,1.)
    return eps*(z**3-.5*z**4)+np.maximum(e-lam-eps,0.),z*z*(3-2*z),6*z*(1-z)/eps
def close(a,b,scale=0.):
    assert abs(a-b)<=1e-7*max(1.,abs(a),abs(b),abs(scale)),(a,b,scale)
def grid(g,u,N,root,M,Mprime):
    root.mkdir();shape=(N,)*3;rshape=(N,N,N//2+1);realbytes=8*N**3;specbytes=16*math.prod(rshape)
    assert N>2*g.cut and N%2==0
    assert shutil.disk_usage(root).free>14*realbytes+2*C.GB
    zdim=N//2+1;flat=np.empty(g.size,np.int64);k=g.k
    for sl in g.chunks():
        ks=k[:,sl].astype(np.int64)
        flat[sl]=((ks[0]%N)*N+(ks[1]%N))*zdim+ks[2]
    def real(name):
        return np.memmap(root/(name+".bin"),dtype=np.float64,mode="w+",shape=shape)
    def guard():
        free=C.mem_available();limit=C.mem_limit();anon=C.cgroup_anon()
        if limit is not None and anon is not None:free=min(free,limit-anon)
        assert free>3*max(realbytes,specbytes)+int(.65*C.GB),(free,realbytes,specbytes)
    def inv(fn,dest):
        guard();f=np.zeros(rshape,np.complex128)
        for sl in g.chunks():f.reshape(-1)[flat[sl]]=fn(sl)
        a=fft.irfftn(f,s=shape,axes=(-3,-2,-1),norm="forward",workers=1,overwrite_x=True)
        dest[:]=a;del a,f;C.drop(dest,flush=True)
    cyc=((1,2),(2,0),(0,1))
    def om(i,sl):
        j,l=cyc[i];return 1j*(k[j,sl]*u[l,sl]-k[l,sl]*u[j,sl])
    slab=max(1,(16*1024**2)//(N*N*8))
    def slabs():
        for j in range(0,N,slab):yield slice(j,min(j+slab,N))
    w=[real("omega"+str(i)) for i in range(3)]
    for i in range(3):inv(lambda sl,i=i:om(i,sl),w[i])
    e=real("energy");st=real("stretch");diss=real("gradomega2");ge=real("grade2");wl=real("omegaLap");adv=real("advection")
    for sl in slabs():
        e[sl]=.5*sum(a[sl]**2 for a in w);st[sl]=0.;diss[sl]=0.;ge[sl]=0.;wl[sl]=0.;adv[sl]=0.
    temp=real("temp");direction=real("direction")
    for i in range(3):
        for j in range(i,3):
            inv(lambda sl,i=i,j=j:.5j*(k[j,sl]*u[i,sl]+k[i,sl]*u[j,sl]),temp)
            for sl in slabs():st[sl]+=(1 if i==j else 2)*w[i][sl]*w[j][sl]*temp[sl]
            C.drop(st,flush=True)
    for d in range(3):
        for sl in slabs():direction[sl]=0.
        for i in range(3):
            inv(lambda sl,i=i,d=d:1j*k[d,sl]*om(i,sl),temp)
            for sl in slabs():
                v=temp[sl];diss[sl]+=v*v;direction[sl]+=w[i][sl]*v
            C.drop(diss,flush=True);C.drop(direction,flush=True)
        inv(lambda sl,d=d:u[d,sl],temp)
        for sl in slabs():
            v=direction[sl];ge[sl]+=v*v;adv[sl]-=temp[sl]*v
        C.drop(ge,flush=True);C.drop(adv,flush=True)
    for i in range(3):
        inv(lambda sl,i=i:-g.q[sl]*om(i,sl),temp)
        for sl in slabs():wl[sl]+=w[i][sl]*temp[sl]
        C.drop(wl,flush=True)
    keys=("phi","stretch","physical_diss","boundary_diss","diffusion_direct","positive_diffusion","negative_diffusion","advective_signed","advective_positive","advective_negative","hard_superlevel_volume","hard_superlevel_diffusion","hard_superlevel_stretch","hard_superlevel_diss","hard_superlevel_advective")
    stats={str(lam):{key:0. for key in keys} for lam in LAMBDAS}
    glob=dict(Eomega=0.,P=0.,A=0.,diff=0.,adv=0.,e_max=0.)
    entropy={key:0. for key in ("H","mass_g","integral_g_hprime","B_stretch","B_physical_diss","D","direct_diffusion","positive_diffusion","negative_diffusion","advective_signed","advective_positive","advective_negative")}
    for sl in slabs():
        ee=e[sl];s=st[sl];a=diss[sl];g2=ge[sl];di=NU*(a+wl[sl]);ad=adv[sl]
        glob["Eomega"]+=float(np.sum(ee));glob["P"]+=float(np.sum(s));glob["A"]+=float(np.sum(a))
        glob["diff"]+=float(np.sum(di));glob["adv"]+=float(np.sum(ad));glob["e_max"]=max(glob["e_max"],float(np.max(ee)))
        dp=np.maximum(di,0.);dn=np.minimum(di,0.);ap=np.maximum(ad,0.);an=np.minimum(ad,0.)
        density=2*ee/M;hprime=np.log1p(density/RHO_STAR)+density/(RHO_STAR+density);hpp=(density+2*RHO_STAR)/(density+RHO_STAR)**2
        ev=(density*np.log1p(density/RHO_STAR),density,density*hprime,2*hprime*s/M**2,-2*NU*hprime*a/M**2,4*NU*hpp*g2/M**3,2*hprime*di/M**2,2*hprime*dp/M**2,2*hprime*dn/M**2,2*hprime*ad/M**2,2*hprime*ap/M**2,2*hprime*an/M**2)
        for key,v in zip(entropy,ev):entropy[key]+=float(np.sum(v))
        for lam in LAMBDAS:
            f,fp,fpp=weights(ee,lam);mask=ee>lam
            vals=(f,fp*s,-NU*fp*a,-NU*fpp*g2,fp*di,fp*dp,fp*dn,fp*ad,fp*ap,fp*an,
                 mask,mask*di,mask*s,-NU*mask*a,mask*ad)
            for key,v in zip(keys,vals):stats[str(lam)][key]+=float(np.sum(v))
    vol=N**3
    for key in glob:
        if key!="e_max":glob[key]/=vol
    for v in stats.values():
        for key in v:v[key]/=vol
        v["storage_rhs"]=math.fsum([v["stretch"],v["physical_diss"],v["boundary_diss"]])
        v["material_storage_rhs"]=math.fsum([v["stretch"],v["physical_diss"],v["diffusion_direct"]])
        v["integration_by_parts_residual"]=v["diffusion_direct"]-v["boundary_diss"]
        v["eulerian_storage_rhs_check"]=v["material_storage_rhs"]+v["advective_signed"]
        v["lambda_prime"]=0.
        v["moving_threshold_source"]=0.
    for key in entropy:entropy[key]/=vol
    H=entropy["H"];ghp=entropy["integral_g_hprime"];B=math.fsum([entropy["B_stretch"],entropy["B_physical_diss"]]);D=entropy["D"]
    Rnorm=None if Mprime is None else Mprime/M**2*(H+ghp)
    entropy.update(M=M,Mprime_sampled=Mprime,rho_star=RHO_STAR,S=H/M,MH=M*H,B=B,MB=M*B,M2B=M*M*B,MD=M*D,M2D=M*M*D,
                   Rnorm=Rnorm,S_rhs=None if Rnorm is None else B-D-Rnorm,
                   H_rhs=None if Mprime is None else M*(B-D)-Mprime/M*ghp,
                   MH_rhs=None if Mprime is None else M*M*(B-D)+Mprime*(H-ghp),
                   normalization_H=None if Mprime is None else -Mprime/M*ghp,
                   normalization_MH=None if Mprime is None else Mprime*(H-ghp),
                   diffusion_identity_residual=entropy["direct_diffusion"]+D)
    # All maps closed/released before deleting grid work. Native u untouched.
    del w,e,st,diss,ge,wl,adv,temp,direction,v,ee,s,a,g2,di,ad,dp,dn,ap,an,f,fp,fpp,mask,vals,density,hprime,hpp,ev
    gc.collect();shutil.rmtree(root)
    return dict(N=N,global_checks=glob,thresholds=stats,entropy=entropy)
def run(args):
    src=Path(args.state);meta=json.loads(src.with_suffix(".json").read_text());row=meta["row"]
    assert C.sha(src)==meta["checkpoint_sha256"]==args.sha and abs(row["t"]-args.time)<1e-13
    n=meta["n"];root=Path(args.work);root.mkdir();g=C.Compact(n,root/"native",1);u=g.vector("u");g.load(src,u)
    M=row["M_history_sampled_lower"];Z=row["Z"];Zp=row["Z_prime"]
    assert M>=Z*(1-1e-12) and M>0.
    # Exact equality at a sampled maximum and positive instantaneous Zprime.
    # This is NOT a certified continuum growing record. If strictly below sampled record, Mprime=0 on the sampled inactive sector.
    active=(M==Z and Zp>0.)
    Mprime=Zp if active else (0. if Z<M*(1-1e-12) else None)
    gs=[]
    for N in args.grids:
        v=grid(g,u,N,root/f"grid{N}",M,Mprime);a=v["global_checks"]
        close(v["entropy"]["mass_g"],Z/M)
        # At minimum 3K<N for global cubic stretch exact resolved quadrature.
        assert N>3*g.cut
        close(a["Eomega"],row["Z"]/2);close(a["P"],row["P"]);close(a["A"],row["A"])
        close(a["diff"],0.,NU*a["A"]);close(a["adv"],0.,row["P"])
        gs.append(v);print("EXCESS_GRID",N,json.dumps(v),flush=True)
    out=dict(scope="Native periodic full Fourier polynomial; no new cutoff. Numerical spatial quadrature especially threshold masks. No material track correspondence from these Eulerian snapshots. Dissipative and signed diffusive superlevel channels not additive to each other; integration-by-parts identity only. All thresholds fixed across time and lanes.",
             sha=args.sha,t=row["t"],n=n,cut=g.cut,grids=gs,M_sampled=M,Zprime=Zp,strict_growing_sampled_record=active,Mprime_sampled=Mprime,record_scope="Sampled history maximum only. Actual between-step continuum records and Mprime not certified.")
    Path(args.out).write_text(json.dumps(out,indent=2));print("FULL_ENSTROPHY_EXCESS_SNAPSHOT",json.dumps(out),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--state",required=True);p.add_argument("--sha",required=True);p.add_argument("--time",type=float,required=True);p.add_argument("--grids",type=int,nargs="+",required=True);p.add_argument("--work",required=True);p.add_argument("--out",required=True);run(p.parse_args())
