#!/usr/bin/env python3
"""Actual augmented F1/F2 material production and weighted ledger (prepared).
Full native periodic modes, no new cutoff. Quadratic q spectrum requires N>4K.
Expensive: stream one derivative vector at a time; resource guard before FFT.
"""
import argparse,json,math,shutil,gc,os
from pathlib import Path
import numpy as np
from scipy import fft
import compact_evolve as C
NU=1e-8;EPS=1./16
# Frozen once from accepted N384 primary .08835 Z (source SHA426784cd...a2df).
ASTAR=4851.657477013172/16
M0=1348.250064;PWEIGHT=3;DONOR_Q=16.
def close(a,b,scale=0.):
    assert abs(a-b)<=1e-7*max(1.,abs(a),abs(b),abs(scale)),(a,b,scale)
def grid(g,u,row,N,root,full_material=True,low_coeff=False):
    root.mkdir();shape=(N,)*3;rshape=(N,N,N//2+1);rb=8*N**3;sb=16*math.prod(rshape)
    assert N>4*g.cut and N%2==0
    assert shutil.disk_usage(root).free>48*rb+3*sb+2*C.GB,("disk guard",shutil.disk_usage(root).free,39*rb+3*sb+2*C.GB)
    K=g.cut;k=g.k;nz=N//2+1;flat=np.empty(g.size,np.int64)
    for sl in g.chunks():
        ks=k[:,sl].astype(np.int64);flat[sl]=((ks[0]%N)*N+(ks[1]%N))*nz+ks[2]
    def real(name):return np.memmap(root/(name+".bin"),dtype=np.float64,mode="w+",shape=shape)
    def spec(name):return np.memmap(root/(name+".bin"),dtype=np.complex128,mode="w+",shape=rshape)
    def guard():
        v=C.mem_available();limit=C.mem_limit();anon=C.cgroup_anon()
        if limit is not None and anon is not None:v=min(v,limit-anon)
        assert v>3*max(rb,sb)+int(.65*C.GB),(v,rb,sb)
    def inv(fn,dest):
        guard();f=np.zeros(rshape,np.complex128)
        for sl in g.chunks():f.reshape(-1)[flat[sl]]=fn(sl)
        a=fft.irfftn(f,s=shape,axes=(-3,-2,-1),norm="forward",workers=1,overwrite_x=True)
        dest[:]=a;del a,f;C.drop(dest,flush=True)
    bs=max(1,(12*1024**2)//(N*N*8))
    def slabs():
        for j in range(0,N,bs):yield slice(j,min(j+bs,N))
    cyc=((1,2),(2,0),(0,1))
    def om(i,sl):
        j,l=cyc[i];return 1j*(k[j,sl]*u[l,sl]-k[l,sl]*u[j,sl])
    def factor(ds,sl):
        x=np.ones(len(k[0,sl]),np.complex128)
        for d in ds:x*=1j*k[d,sl]
        return x
    def oinv(i,ds,dest):inv(lambda sl:factor(ds,sl)*om(i,sl),dest)
    def uinv(i,ds,dest):inv(lambda sl:factor(ds,sl)*u[i,sl],dest)
    def lowuinv(i,ds,dest):inv(lambda sl:factor(ds,sl)*u[i,sl]*(g.q[sl]<=DONOR_Q),dest)
    def lowsinv(i,j,ds,dest):inv(lambda sl:factor(ds,sl)*.5j*(k[j,sl]*u[i,sl]+k[i,sl]*u[j,sl])*(g.q[sl]<=DONOR_Q),dest)
    w=[real("omega"+str(i)) for i in range(3)]
    A=[[real(f"A{i}{j}") for j in range(3)] for i in range(3)]
    AD=[[real(f"AD{i}{j}") for j in range(3)] for i in range(3)]
    dw=[[real(f"dw{l}{i}") for i in range(3)] for l in range(3)]
    for i in range(3):oinv(i,(),w[i])
    for i in range(3):
        for j in range(3):uinv(i,(j,),A[i][j]);lowuinv(i,(j,),AD[i][j]);oinv(i,(j,),dw[j][i])
    # Full q=Sω in physical grid; exact quadratic support captured because N>4K.
    q=[real("q"+str(i)) for i in range(3)];qh=[];q_forbidden_relative=[]
    kf=fft.fftfreq(N,1/N);kr=fft.rfftfreq(N,1/N)
    for i in range(3):
        for sl in slabs():q[i][sl]=sum(.5*(A[i][j][sl]+A[j][i][sl])*w[j][sl] for j in range(3))
        C.drop(q[i],flush=True)
        if not full_material:continue
        guard();z=fft.rfftn(q[i],axes=(-3,-2,-1),norm="forward",workers=1,overwrite_x=False)
        # Only analytically absent modes |k|>2K are set to zero after measuring numerical leakage.
        norm=tail=0.
        for sl in slabs():
            den=kf[sl,None,None]**2+kf[None,:,None]**2+kr[None,None,:]**2;bad=den>(2*K)**2+1e-8
            sq=np.abs(z[sl])**2;norm+=float(np.sum(sq));tail+=float(np.sum(sq,where=bad));z[sl][bad]=0.
        rel=math.sqrt(tail/max(norm,1e-300));assert rel<1e-9;q_forbidden_relative.append(rel)
        b=spec("qhat"+str(i));b[:]=z;del z;C.drop(b,flush=True);qh.append(b)
    def qinv(i,ds,dest):
        guard();full=np.empty(rshape,np.complex128)
        for sl in slabs():
            ks=(kf[sl,None,None],kf[None,:,None],kr[None,None,:])
            z=qh[i][sl]
            for d in ds:z=z*(1j*ks[d])
            full[sl]=z
        C.drop(qh[i],flush=False);a=fft.irfftn(full,s=shape,axes=(-3,-2,-1),norm="forward",workers=1,overwrite_x=True)
        dest[:]=a;del full,a;C.drop(dest,flush=True)
    Z=row["Z"];Y=row["H"];kmean=Y/Z;V=N**3
    M=row["M_history_sampled_lower"];L=math.log(M/M0);c=M**-2*(1+L)**-PWEIGHT
    Mp=row["Z_prime"] if M==Z and row["Z_prime"]>0 else (0. if Z<M*(1-1e-12) else None)
    cr=None if Mp is None else -(2+PWEIGHT/(1+L))*Mp/M
    rho=real("rho");W=real("center_W");Wflow=real("D_tW_plus_nuDeltaW");wl=real("omega_lap_contraction");temp=real("temp")
    for sl in slabs():wl[sl]=0.
    for i in range(3):
        inv(lambda sl,i=i:-g.q[sl]*om(i,sl),temp)
        for sl in slabs():wl[sl]+=w[i][sl]*temp[sl]
    B=Bp=meanG=Pcheck=Dcheck=normRho=0.
    def density(sl):
        ww=[a[sl] for a in w];der=[[a[sl] for a in v] for v in dw]
        rr=sum(a*a for a in ww)/Z
        s=sum(ww[i]*q[i][sl] for i in range(3));d=sum(v*v for row in der for v in row)
        gr=[2*sum(a*b for a,b in zip(ww,v))/Z for v in der];gr2=sum(x*x for x in gr)
        dr=2*(d+wl[sl])/Z;gg=(s-NU*d)/Z-kmean*rr
        return rr,s,d,gr2,dr,gg
    for sl in slabs():
        rr,s,d,gr2,dr,gg=density(sl);rho[sl]=rr
        b=np.log1p(rr/EPS);bp=1/(rr+EPS);bpp=-bp*bp
        B+=float(np.sum(rr*b));Bp+=float(np.sum(2*(b+rr*bp)*gg-NU*(2*bp+rr*bpp)*gr2))
        meanG+=float(np.sum(gg));Pcheck+=float(np.sum(s));Dcheck+=float(np.sum(d));normRho+=float(np.sum(rr))
    B/=V;Bp/=V;meanG/=V;Pcheck/=V;Dcheck/=V;normRho/=V
    close(meanG,0.,abs(kmean));close(Pcheck,row["P"]);close(Dcheck,row["A"]);close(normRho,1.)
    for sl in slabs():
        rr,s,d,gr2,dr,gg=density(sl);den=rr+EPS
        W[sl]=np.log1p(rr/EPS)-B
        # D_t W + νΔW = 2νΔv + ν|∇v|² + 2g/(rho+eps) − B′.
        Wflow[sl]=2*NU*(dr/den-gr2/den**2)+NU*gr2/den**2+2*gg/den-Bp
    del wl;gc.collect();os.remove(root/"omega_lap_contraction.bin")
    h=[real("h"+str(i)) for i in range(3)];dh=[real("dh"+str(i)) for i in range(3)] if full_material else None
    u2=[real("u2"+str(i)) for i in range(3)] if full_material else None;R=real("R") if full_material else None
    phi=0.;phi_stretch=0.;phi_diss=0.;low_geometry={};coefficients={}
    if low_coeff:
        for sl in slabs():
            ww=[a[sl] for a in w];aa=sum(v*v for v in ww)+ASTAR;sa=np.sqrt(aa);qq=[a[sl] for a in q]
            # Stable subtraction from fixed baseline sqrt(a*) at empty vorticity.
            phi+=float(np.sum((aa-ASTAR)/(sa+math.sqrt(ASTAR))))
            phi_stretch+=float(np.sum(sum(x*y for x,y in zip(ww,qq))/sa))
            for i in range(3):
                di=[v[sl] for v in dw[i]];b=sum(x*y for x,y in zip(ww,di));F=sum(v*v for v in di)-b*b/aa
                phi_diss-=NU*float(np.sum(F/sa))
        phi/=V;phi_stretch/=V;phi_diss/=V
        ld=[real("low_derivative"+str(i)) for i in range(3)]
        for order,ders in ((1,[(i,) for i in range(3)]),(2,[(i,j) for i in range(3) for j in range(i,3)])):
            vals=dict(raw_T_norm=0.,raw_F_low=0.,raw_L_low=0.,centered_F_low=0.,Wflow_F_low=0.)
            for ds in ders:
                count=2 if order==2 and ds[0]!=ds[1] else 1
                for i in range(3):inv(lambda sl,i=i,ds=ds:factor(ds,sl)*om(i,sl)*(g.q[sl]<=DONOR_Q),ld[i])
                for sl in slabs():
                    ww=[a[sl] for a in w];hh=[a[sl] for a in ld];aa=sum(v*v for v in ww)+ASTAR;b=sum(x*y for x,y in zip(ww,hh));norm=sum(v*v for v in hh);ell=b*b/aa;F=norm-ell
                    vals["raw_T_norm"]+=count*float(np.sum(norm));vals["raw_F_low"]+=count*float(np.sum(F));vals["raw_L_low"]+=count*float(np.sum(ell));vals["centered_F_low"]+=count*float(np.sum(W[sl]*F));vals["Wflow_F_low"]+=count*float(np.sum(Wflow[sl]*F))
            for key in vals:vals[key]/=V
            close(vals["raw_T_norm"],vals["raw_F_low"]+vals["raw_L_low"]);low_geometry[str(order)]=vals
        del ld;gc.collect()
        for i in range(3):os.remove(root/("low_derivative"+str(i)+".bin"))
        # All ten independent augmented projector components; low Fourier observable only.
        mx=g.q<=DONOR_Q;ki=k[:,mx].T.astype(int);fi=flat[mx];wt=g.weight[mx]
        for i in range(4):
            for j in range(i,4):
                for sl in slabs():
                    ww=[a[sl] for a in w];aa=sum(v*v for v in ww)+ASTAR;xi=ww[i] if i<3 else math.sqrt(ASTAR);xj=ww[j] if j<3 else math.sqrt(ASTAR)
                    temp[sl]=float(i==j)-xi*xj/aa
                C.drop(temp,flush=True);guard();z=fft.rfftn(temp,axes=(-3,-2,-1),norm="forward",workers=1,overwrite_x=False)
                zz=z.reshape(-1)[fi];coefficients[f"{i}{j}"]=dict(modes=ki.tolist(),rfft_weights=wt.tolist(),values=np.stack((zz.real,zz.imag),axis=1).tolist(),matrix_weight=1 if i==j else 2)
                del z,zz
    channels=("D_same_stretch","D_same_advection","D_lower_strain","D_lower_advection","D_cancel_injection","D_cancel_projection","F","L","Hnorm","R_transverse","R_full","projection_exchange","mixed_gradient","transverse_diffusion","full_diffusion","Wflow_F","Wflow_L")
    def empty():return {s:{key:0. for key in channels} for s in ("raw","centered")}
    def add(acc,key,val,sl,count=1):
        acc["raw"][key]+=count*float(np.sum(val))
        acc["centered"][key]+=count*float(np.sum(W[sl]*val))
    accum={1:empty(),2:empty()}
    for ds in [(i,) for i in range(3)]+[(i,j) for i in range(3) for j in range(i,3)]:
        order=len(ds);i=ds[0];j=ds[-1];cnt=(2 if order==2 and i!=j else 1);acc=accum[order]
        # Fixed derivative H: first derivatives already retained; Hessian streamed.
        H=dw[i] if order==1 else h
        if order==2:
            for a in range(3):
                oinv(a,ds,h[a])
                if full_material:uinv(a,ds,u2[a])
        def base(sl):
            ww=[a[sl] for a in w];hh=[a[sl] for a in H];aa=sum(v*v for v in ww)+ASTAR;sa=np.sqrt(aa);b=sum(x*y for x,y in zip(ww,hh));alpha=b/sa
            return ww,hh,aa,sa,b,alpha
        for sl in slabs():
            ww,hh,aa,sa,b,alpha=base(sl);tot=sum(v*v for v in hh);ell=alpha*alpha;F=tot-ell
            add(acc,"F",F,sl,cnt);add(acc,"L",ell,sl,cnt);add(acc,"Hnorm",tot,sl,cnt)
            # Wflow entries are directly material W weight, not centered twice.
            acc["raw"]["Wflow_F"]+=cnt*float(np.sum(Wflow[sl]*F));acc["raw"]["Wflow_L"]+=cnt*float(np.sum(Wflow[sl]*ell))
            # Z·L N = Z·Q(q,0)/sqrt a + 2nu grad(log sqrt a)·(Z·N_l).
            qv=[a[sl] for a in q];zLN=(sum(x*y for x,y in zip(hh,qv))-(b/aa)*sum(x*y for x,y in zip(ww,qv)))/sa
            for l in range(3):
                gvec=[a[sl] for a in dw[l]];wg=sum(x*y for x,y in zip(ww,gvec));hg=sum(x*y for x,y in zip(hh,gvec));zNl=(hg-b*wg/aa)/sa
                zLN+=2*NU*wg/aa*zNl
            add(acc,"projection_exchange",-2*alpha*zLN,sl,cnt)
        # EXACT source split after same-order longitudinal→transverse low-strain cancellation.
        for sl in slabs():
            ww,hh,aa,sa,b,alpha=base(sl);zh=[hh[a]-b/aa*ww[a] for a in range(3)]
            SD=lambda a,z:.5*(AD[a][z][sl]+AD[z][a][sl])
            same=2*sum(zh[a]*SD(a,z)*zh[z] for a in range(3) for z in range(3))
            qD=[sum(SD(a,z)*ww[z] for z in range(3)) for a in range(3)]
            injection=2*b/aa*sum(zh[a]*qD[a] for a in range(3))
            # Independently evaluate augmented low direction N_D=Q(q_D,0)/sqrt(a), including fourth component.
            wq=sum(ww[a]*qD[a] for a in range(3));ND=[qD[a]/sa-wq*ww[a]/(aa*sa) for a in range(3)];ND4=-math.sqrt(ASTAR)*wq/(aa*sa)
            z4=-math.sqrt(ASTAR)*b/aa;proj=-2*alpha*(sum(zh[a]*ND[a] for a in range(3))+z4*ND4)
            add(acc,"D_same_stretch",same,sl,cnt);add(acc,"D_cancel_injection",injection,sl,cnt);add(acc,"D_cancel_projection",proj,sl,cnt)
        # Low lower derivative stretching terms. Symmetry of S_D counted once with both off-diagonal contractions.
        spec_terms=[((i,),w)] if order==1 else [((i,),dw[j]),((j,),dw[i]),((i,j),w)]
        for deriv,Vin in spec_terms:
            for a in range(3):
                for z in range(a,3):
                    lowsinv(a,z,deriv,temp)
                    for sl in slabs():
                        ww,hh,aa,sa,b,alpha=base(sl);p=(hh[a]-b/aa*ww[a])*Vin[z][sl]
                        if a!=z:p=p+(hh[z]-b/aa*ww[z])*Vin[a][sl]
                        add(acc,"D_lower_strain",2*temp[sl]*p,sl,cnt)
        if order==2:
            for l in range(3):
                lowuinv(l,ds,temp)
                for sl in slabs():
                    ww,hh,aa,sa,b,alpha=base(sl);zh=[hh[a]-b/aa*ww[a] for a in range(3)]
                    add(acc,"D_lower_advection",-2*temp[sl]*sum(zh[a]*dw[l][a][sl] for a in range(3)),sl,cnt)
        # Exact material H production R=partial^order q minus all commutators.
        for a in range(3):
            if full_material:qinv(a,ds,R)
            if order==1:
                for sl in slabs():
                    if full_material:R[sl]-=sum(A[l][i][sl]*dw[l][a][sl] for l in range(3))
                    ww,hh,aa,sa,b,alpha=base(sl);zh=hh[a]-b/aa*ww[a]
                    add(acc,"D_same_advection",-2*zh*sum(AD[l][i][sl]*dw[l][a][sl] for l in range(3)),sl,cnt)
            else:
                for l in range(3):
                    oinv(a,(l,j),temp)
                    for sl in slabs():
                        fac=2 if i==j else 1
                        if full_material:R[sl]-=fac*A[l][i][sl]*temp[sl]
                        ww,hh,aa,sa,b,alpha=base(sl);add(acc,"D_same_advection",-2*fac*(hh[a]-b/aa*ww[a])*AD[l][i][sl]*temp[sl],sl,cnt)
                    if i!=j:
                        oinv(a,(i,l),temp)
                        for sl in slabs():
                            if full_material:R[sl]-=A[l][j][sl]*temp[sl]
                            ww,hh,aa,sa,b,alpha=base(sl);add(acc,"D_same_advection",-2*(hh[a]-b/aa*ww[a])*AD[l][j][sl]*temp[sl],sl,cnt)
                    if full_material:
                        for sl in slabs():R[sl]-=u2[l][sl]*dw[l][a][sl]
            if not full_material:continue
            for sl in slabs():
                ww,hh,aa,sa,b,alpha=base(sl)
                add(acc,"R_full",2*hh[a]*R[sl],sl,cnt)
                add(acc,"R_transverse",2*(hh[a]-b/aa*ww[a])*R[sl],sl,cnt)
            C.drop(R,flush=True)
        # Projection gradient derivative: ∂l Z=QH_l−α N_l−N(N_l·Z).
        for l in (range(3) if full_material else []):
            for a in range(3):oinv(a,ds+(l,),dh[a])
            for sl in slabs():
                ww,hh,aa,sa,b,alpha=base(sl);gvec=[a[sl] for a in dw[l]];gh=[a[sl] for a in dh]
                wg=sum(x*y for x,y in zip(ww,gvec));hg=sum(x*y for x,y in zip(hh,gvec));whl=sum(x*y for x,y in zip(ww,gh))
                zNl=(hg-b*wg/aa)/sa;al=(hg+whl)/sa-b*wg/(aa*sa)
                # Four-vector tangent QH_l−α N_l, stable nonnegative square.
                tq=[gh[a]-whl/aa*ww[a]-alpha/sa*(gvec[a]-wg/aa*ww[a]) for a in range(3)]
                tq4=-math.sqrt(ASTAR)*whl/aa+alpha*math.sqrt(ASTAR)*wg/(aa*sa)
                dz2=sum(x*x for x in tq)+tq4*tq4+zNl*zNl
                add(acc,"mixed_gradient",4*NU*zNl*al,sl,cnt)
                add(acc,"transverse_diffusion",-2*NU*dz2,sl,cnt)
                add(acc,"full_diffusion",-2*NU*sum(x*x for x in gh),sl,cnt)
        print("AUGMENTED_CURVATURE_DERIVATIVE",ds,flush=True)
    out={}
    for order,acc in accum.items():
        for m in acc.values():
            for key in m:m[key]/=V
            m["D_low_production"]=math.fsum(m[x] for x in ("D_same_stretch","D_same_advection","D_lower_strain","D_lower_advection"))
            close(m["D_cancel_injection"]+m["D_cancel_projection"],0.,abs(m["D_cancel_injection"]))
            if full_material:
                m["LF"]=math.fsum([m[x] for x in ("R_transverse","projection_exchange","mixed_gradient","transverse_diffusion")])
                m["other_production"]=m["R_transverse"]+m["projection_exchange"]-m["D_low_production"]
                m["L_full"]=m["R_full"]+m["full_diffusion"];m["LL"]=m["L_full"]-m["LF"]
            else:
                for key in ("R_full","R_transverse","mixed_gradient","transverse_diffusion","full_diffusion","LF","other_production","L_full","LL"):m[key]=None
            close(m["F"]+m["L"],m["Hnorm"])
        raw=acc["raw"];cen=acc["centered"]
        C_F=cen["F"]/Z;C_L=cen["L"]/Z
        cfprime=(cen["LF"]+raw["Wflow_F"])/Z-2*kmean*C_F if full_material else None
        clprime=(cen["LL"]+raw["Wflow_L"])/Z-2*kmean*C_L if full_material else None
        out[str(order)]=dict(acc,raw_F_prime=raw["LF"],raw_L_prime=raw["LL"],C_F=C_F,C_L=C_L,
            C_F_prime=cfprime,C_L_prime=clprime,weighted_C_F=c*C_F,weighted_C_L=c*C_L,
            weighted_C_F_prime=None if cr is None or cfprime is None else c*(cfprime+cr*C_F),
            weighted_C_L_prime=None if cr is None or clprime is None else c*(clprime+cr*C_L),
            denominator_F=-2*kmean*C_F,denominator_L=-2*kmean*C_L,
            moving_record_F=None if cr is None else c*cr*C_F,moving_record_L=None if cr is None else c*cr*C_L)
    close(out["1"]["raw"]["Hnorm"],row["A"]);close(out["2"]["raw"]["Hnorm"],row["B"])
    # Equivalent targeted first-gradient curvature loss and exact remainder.
    out["1"]["R_perp"]=out["1"]["raw"]["LF"]+2*NU*out["2"]["raw"]["F"] if full_material else None
    out["1"]["centered_R_perp"]=out["1"]["centered"]["LF"]+2*NU*out["2"]["centered"]["F"] if full_material else None
    return dict(N=N,full_material_production_computed=full_material,astar=ASTAR,eps=EPS,Z=Z,M_sampled=M,Mprime_sampled=Mp,weight_c=c,weight_log_deriv_sampled=cr,B=B,Bprime=Bp,mean_g=meanG,q_forbidden_roundoff_relative=q_forbidden_relative,orders=out,
      low_coefficient_diagnostics=None if not low_coeff else dict(Phi=phi,Phi_stretch=phi_stretch,Phi_diss=phi_diss,Phi_rhs=phi_stretch+phi_diss,low_derivative_storage=low_geometry,low_projector_coefficients=coefficients,scope="Full omega fixed regularizer; Eulerian low Fourier observable, nonlinear grid numerical. Not material variation or continuous TV."),
      scope="Augmented exact orthogonal projection F1/F2, actual fixed |k|<=4 low strain/transport source with exact local cancellation separated from remaining production, fixed physical a*, full instantaneous NS source on original periodic native polynomial. Regularized transverse includes longitudinal leak. Signed W and moving denominator included; numerical grid, not exact continuum time. Full/longitudinal complement reconstructed algebraically, no double debit.")
def run(args):
    p=Path(args.state);meta=json.loads(p.with_suffix(".json").read_text());row=meta["row"]
    assert C.sha(p)==meta["checkpoint_sha256"]==args.sha
    root=Path(args.work);root.mkdir();g=C.Compact(meta["n"],root/"native",1);u=g.vector("u");g.load(p,u)
    gs=[]
    for N in args.grids:
        work=root/f"grid{N}";a=grid(g,u,row,N,work,not args.storage_low_only,args.low_coefficient_diagnostics);gs.append(a);print("AUGMENTED_F1_F2_GRID",json.dumps(a),flush=True);gc.collect();shutil.rmtree(work)
    out=dict(sha=args.sha,t=row["t"],n=g.n,grids=gs);Path(args.out).write_text(json.dumps(out,indent=2));print("FULL_AUGMENTED_F1_F2",json.dumps(out),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--state",required=True);p.add_argument("--sha",required=True);p.add_argument("--work",required=True);p.add_argument("--out",required=True);p.add_argument("--grids",type=int,nargs="+",required=True);p.add_argument("--storage-low-only",action="store_true");p.add_argument("--low-coefficient-diagnostics",action="store_true");run(p.parse_args())
