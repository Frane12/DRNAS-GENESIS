#!/usr/bin/env python3
"""Actual untruncated T_alpha/I_b instantaneous audit on full native snapshot.
Minimal quartic pressure/stretch and cubic viscous terms. N>4K exact support.
"""
import argparse,json,math,shutil,gc,os
from pathlib import Path
import numpy as np
from scipy import fft
import compact_evolve as C
pairs=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)];cyc=[(1,2),(2,0),(0,1)];NU=1e-8
def close(a,b,scale=0.):
    assert abs(a-b)<=3e-8*max(1.,abs(a),abs(b),abs(scale)),(a,b,scale)
def run(args):
    root=Path(args.work);root.mkdir();src=Path(args.state);meta=json.loads(src.with_suffix(".json").read_text());row=meta["row"]
    assert C.sha(src)==meta["checkpoint_sha256"]==args.sha and abs(row["t"]-args.time)<1e-13
    n=meta["n"];g=C.Compact(n,root/"native",1);u=g.vector("u");g.load(src,u);N=args.pad;K=g.cut
    assert N>4*K and N%2==0 and int(np.max(abs(g.k)))<=K and np.max(g.q)<=K*K
    shape=(N,)*3;rshape=(N,N,N//2+1);rb=8*N**3;sb=16*math.prod(rshape)
    assert shutil.disk_usage(root).free>16*rb+2*sb+2*C.GB
    k=g.k;flat=np.empty(g.size,np.int64);nz=N//2+1
    for sl in g.chunks():
        ks=k[:,sl].astype(np.int64);flat[sl]=((ks[0]%N)*N+(ks[1]%N))*nz+ks[2]
    def real(name):return np.memmap(root/(name+".bin"),dtype=np.float64,mode="w+",shape=shape)
    def guard():
        v=C.mem_available();limit=C.mem_limit();anon=C.cgroup_anon()
        if limit is not None and anon is not None:v=min(v,limit-anon)
        assert v>3*max(rb,sb)+int(.65*C.GB),(v,rb,sb)
    def inv(fn,dest):
        guard();f=np.zeros(rshape,np.complex128)
        for sl in g.chunks():f.reshape(-1)[flat[sl]]=fn(sl)
        a=fft.irfftn(f,s=shape,axes=(-3,-2,-1),norm="forward",workers=1,overwrite_x=True)
        dest[:]=a;del f,a;C.drop(dest,flush=True)
    def om(i,sl):
        j,l=cyc[i];return 1j*(k[j,sl]*u[l,sl]-k[l,sl]*u[j,sl])
    def sm(i,j,sl):return .5j*(k[j,sl]*u[i,sl]+k[i,sl]*u[j,sl])
    bs=max(1,(24*1024**2)//(N*N*8))
    def slabs():
        for j in range(0,N,bs):yield slice(j,min(j+bs,N))
    w=[real("omega"+str(i)) for i in range(3)];Smap={(i,j):real(f"S{i}{j}") for i,j in pairs}
    def S(i,j):return Smap[min(i,j),max(i,j)]
    for i in range(3):inv(lambda sl,i=i:om(i,sl),w[i])
    for i,j in pairs:inv(lambda sl,i=i,j=j:sm(i,j,sl),S(i,j))
    U=2*row["E"];Z0=row["Z"];Y=row["H"];A=row["A"];B=row["B"];P0=row["P"];GA=row["GA"] if "GA" in row else row["P2"];vol=N**3
    Z=P=Q2=0.;temp=real("temp")
    for sl in slabs():
        for i in range(3):
            q=sum(S(i,j)[sl]*w[j][sl] for j in range(3));Z+=float(np.sum(w[i][sl]**2));P+=float(np.sum(w[i][sl]*q));Q2+=float(np.sum(q*q))
        ss=temp[sl];ss[:]=-.5*sum(a[sl]**2 for a in w)
        for i,j in pairs:ss+=(1 if i==j else 2)*S(i,j)[sl]**2
    Z/=vol;P/=vol;Q2/=vol;close(Z,Z0);close(P,P0)
    # Full pressure, quadratic support <=2K. No physical cutoff.
    C.drop(temp,flush=True);guard();ph=fft.rfftn(temp,axes=(-3,-2,-1),norm="forward",workers=1,overwrite_x=False)
    mean_pressure=complex(ph[0,0,0]);close(abs(mean_pressure),0.,Z)
    kf=fft.fftfreq(N,1/N);kr=fft.rfftfreq(N,1/N);tail=norm=0.
    for sl in slabs():
        den=kf[sl,None,None]**2+kf[None,:,None]**2+kr[None,None,:]**2;bad=den>(2*K)**2+1e-8
        q2=np.abs(ph[sl])**2;norm+=float(np.sum(q2));tail+=float(np.sum(q2,where=bad));ph[sl][bad]=0.
        ph[sl]=np.divide(ph[sl],den,out=np.zeros_like(ph[sl]),where=den>0)
    forbidden=math.sqrt(tail/max(norm,1e-300));assert forbidden<1e-9
    pp=np.memmap(root/"pressure.bin",dtype=np.complex128,mode="w+",shape=rshape);pp[:]=ph;del ph;C.drop(pp,flush=True)
    pww=p_iso=0.
    # tr Hp = Delta p = -(|S|²−|omega|²/2); accumulate trace part separately on full grid.
    for sl in slabs():p_iso-=float(np.sum(temp[sl]*sum(a[sl]**2 for a in w)))/3
    p_iso/=vol
    for i,j in pairs:
        guard();f=np.empty(rshape,np.complex128)
        for sl in slabs():
            ks=(kf[sl,None,None],kf[None,:,None],kr[None,None,:]);f[sl]=-ks[i]*ks[j]*pp[sl]
        C.drop(pp,flush=False);val=fft.irfftn(f,s=shape,axes=(-3,-2,-1),norm="forward",workers=1,overwrite_x=True);temp[:]=val;del val,f;C.drop(temp,flush=True)
        for sl in slabs():pww+=float(np.sum((1 if i==j else 2)*temp[sl]*w[i][sl]*w[j][sl]))
    pww/=vol;del pp;gc.collect();os.remove(root/"pressure.bin")
    # Actual mixed viscosity and common gradient contraction, independently.
    dw=[real("dw"+str(i)) for i in range(3)];sg=mg=dw2=0.
    for d in range(3):
        for i in range(3):inv(lambda sl,i=i,d=d:1j*k[d,sl]*om(i,sl),dw[i])
        for sl in slabs():
            dw2+=float(np.sum(sum(a[sl]**2 for a in dw)))
            sg+=float(np.sum(sum(dw[i][sl]*S(i,j)[sl]*dw[j][sl] for i in range(3) for j in range(3))))
        for i,j in pairs:
            inv(lambda sl,i=i,j=j,d=d:1j*k[d,sl]*sm(i,j,sl),temp)
            for sl in slabs():
                x=dw[i][sl]*w[j][sl]
                if i!=j:x=x+dw[j][sl]*w[i][sl]
                mg+=float(np.sum(x*temp[sl]))
        print("IB_GRADIENT_DIRECTION",d,flush=True)
    sg/=vol;mg/=vol;dw2/=vol;close(dw2,A)
    Ap=2*GA-2*NU*B;close(Ap,row["A_prime"])
    terms=dict(stretch_q_squared=Q2,pressure_isotropic=-p_iso,pressure_anisotropic=-(pww-p_iso),
        viscosity_joint_strain=-2*NU*sg,viscosity_mixed=-4*NU*mg,
        minus_nu_Aprime_nonlinear=-2*NU*GA,minus_nu_Aprime_viscous=2*NU*NU*B,
        normalization_minus4Y2_over_Z=-4*Y*Y/Z)
    Yprime=math.fsum(v for k,v in terms.items() if k!="normalization_minus4Y2_over_Z")
    Talpha=math.fsum(terms.values());close(Talpha,Yprime-4*Y*Y/Z)
    alpha=Z*Yprime/(2*Y*Y) if Y!=0 else None;chi=U*Y/(NU*Z*Z)
    d0=U*U/(2*NU*NU*Z**3);b=1.;xi=max(0.,1-b/chi) if chi>0 else 0.
    Ib_terms={k:xi*d0*v for k,v in terms.items()};Ibs=math.fsum(Ib_terms.values());close(Ibs,xi*d0*Talpha)
    out=dict(sha=args.sha,t=row["t"],n=n,pad=N,cut=K,U=U,Z=Z,Y=Y,A=A,B=B,P=P,GA=GA,
             chi=chi,alpha=alpha,Talpha=Talpha,Yprime=Yprime,b=b,xi=xi,d0=d0,I_b_s=Ibs,
             energy_clock_dsdt=2*NU*Z/U,I_b_t=Ibs*2*NU*Z/U,Talpha_terms=terms,I_b_s_terms=Ib_terms,
             full_gradomega2=dw2,mean_pressure_source=[mean_pressure.real,mean_pressure.imag],pressure_forbidden_roundoff_relative=forbidden,
             scope="Actual full native periodic polynomial; untruncated quartic/cubic spatial contractions, N>4K, floating FFT. Fixed b=1 diagnostic only. Tα includes full pressure geometry, viscous and normalizing terms with all signs. One snapshot not a time integral. No 27 unweighted energy trilinears identified as direct I_b channels; physical contributions unknown, not zero. P4 spectral channels separate.")
    Path(args.out).write_text(json.dumps(out,indent=2));print("FULL_ACTIVE_IB_SNAPSHOT",json.dumps(out),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--state",required=True);p.add_argument("--sha",required=True);p.add_argument("--time",type=float,required=True);p.add_argument("--pad",type=int,required=True);p.add_argument("--work",required=True);p.add_argument("--out",required=True);run(p.parse_args())
