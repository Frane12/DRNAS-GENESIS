#!/usr/bin/env python3
"""Actual three-band all-mediated energy exchange, full retained complex modes.
D fixed |k|<=4; H smooth multiplier of q/lambda; M=1-D-H.
Alias-free cubic quadrature N>3K, no additional spectral cutoff.
"""
import argparse,json,math,shutil,gc
from pathlib import Path
import numpy as np
from scipy import fft
import compact_evolve as C
from adaptive_receiver_boundary_ledger import mult, DONOR_Q
NU=1e-8;NAMES=("D","M","H")
def close(a,b,scale=0.):
    assert abs(a-b)<=1e-8*max(1.,abs(a),abs(b),abs(scale)),(a,b,scale)
def run(args):
    src=Path(args.state);meta=json.loads(src.with_suffix(".json").read_text());row=meta["row"]
    assert C.sha(src)==meta["checkpoint_sha256"]==args.sha
    side=json.loads(Path(args.sidecar).read_text());assert side["reason"]=="target"
    rr=next(x for x in side["rows"] if x["step"]==meta["step"] and abs(x["t"]-row["t"])<1e-13)
    close(rr["E"],row["E"]);close(rr["Z"],row["Z"])
    root=Path(args.work);root.mkdir();g=C.Compact(meta["n"],root/"native",1);u=g.vector("u");g.load(src,u)
    K=g.cut;N=args.pad or g.n;assert N>3*K and N>=g.n and N%2==0
    shape=(N,)*3;rshape=(N,N,N//2+1);rb=8*N**3;sb=16*math.prod(rshape)
    assert shutil.disk_usage(root).free>12*rb+2*C.GB
    U=2*row["E"];Z=row["Z"];M=row["M_history_sampled_lower"];lam=M/U;assert lam/2>=DONOR_Q and 2*lam<=1024
    active=M==Z and row["Z_prime"]>0
    Mp=row["Z_prime"] if active else (0. if Z<M*(1-1e-12) else None)
    lamrate=None if Mp is None else Mp/M+2*NU*Z/U
    k=g.k;q=g.q;assert int(np.max(abs(k)))<=K and float(np.max(q))<=K*K and N>3*int(np.max(abs(k)))
    high,dh=mult(q,lam);donor=(q<=DONOR_Q).astype(float);middle=1-donor-high
    assert np.min(middle)>=0 and np.max(np.abs(donor+middle+high-1))<1e-15
    chi=[donor,middle,high]
    chi_log_deriv=[np.zeros_like(q),-dh,dh]
    flat=np.empty(g.size,np.int64);nz=N//2+1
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
        dest[:]=a;del a,f;C.drop(dest,flush=True)
    bs=max(1,(24*1024**2)//(N*N*8))
    def slabs():
        for j in range(0,N,bs):yield slice(j,min(j+bs,N))
    # 9 physical component maps. Derivative components streamed one at a time.
    ub=[[real(f"u{b}{a}") for a in range(3)] for b in range(3)]
    storage=np.zeros(3);vis=np.zeros(3);movingcoef=np.zeros(3);normsq=np.zeros(3)
    for sl in g.chunks():
        e=g.weight[sl]*np.sum(abs(u[:,sl])**2,axis=0);qs=q[sl]
        for b in range(3):
            h=chi[b][sl];storage[b]+=float(np.sum(h*e));vis[b]+=-2*NU*float(np.sum(h*qs*e))
            movingcoef[b]+=float(np.sum(chi_log_deriv[b][sl]*e));normsq[b]+=float(np.sum(h*h*e))
    close(storage.sum(),U);close(vis.sum(),-2*NU*Z);close(movingcoef.sum(),0.,abs(movingcoef).sum())
    for b in range(3):
        for a in range(3):inv(lambda sl,b=b,a=a:chi[b][sl]*u[a,sl],ub[b][a])
    # T[i,j,m] = -mean u_i dot ((u_m dot grad) u_j), E=U/2.
    # This computes every ordered entry independently, checks antisymmetry.
    # Nonorthogonal smooth bands still have skew transport since div u_m=0.
    T=np.zeros((3,3,3));temp=real("derivative")
    for j in range(3):
        for a in range(3):
            for d in range(3):
                inv(lambda sl,j=j,a=a,d=d:1j*k[d,sl]*chi[j][sl]*u[a,sl],temp)
                for sl in slabs():
                    z=temp[sl]
                    for m in range(3):
                        conv=ub[m][d][sl]*z
                        for i in range(3):T[i,j,m]-=float(np.sum(ub[i][a][sl]*conv))
        print("TRANSFER_NETWORK_DONOR",NAMES[j],flush=True)
    T/=N**3;scale=float(abs(T).sum());skew=T+np.swapaxes(T,0,1)
    for x in skew.ravel():close(float(x),0.,scale)
    net=2*T.sum(axis=(1,2))
    # Compare exact signed all-mode receiver source from native sidecar.
    bins=np.asarray(rr["bins"]);assert bins.shape==(5,1026)
    bq=np.arange(1026,dtype=float);bh,bhder=mult(bq,lam);bh[-1]=1;bhder[-1]=0.;bd=(bq<=DONOR_Q).astype(float);bm=1-bd-bh
    weights=np.stack((bd,bm,bh));native=2*weights@bins[2];positive=2*weights@bins[3];negative=2*weights@bins[4]
    for i in range(3):
        close(net[i],native[i],scale);close(native[i],positive[i]-negative[i],positive[i]);close(storage[i],float(weights[i]@bins[0]));close(vis[i],-2*NU*float(weights[i]@bins[1]))
    close(net.sum(),0.,scale)
    move=None if lamrate is None else lamrate*movingcoef
    rhs=None if move is None else net+vis+move
    edges={}
    for i,j in ((0,1),(0,2),(1,2)):
        by={NAMES[m]:float(T[i,j,m]) for m in range(3)}
        edges[NAMES[i]+"_from_"+NAMES[j]]=dict(E_power_by_mediator=by,E_power_sum=math.fsum(by.values()),positive_mediator_sum=math.fsum(x for x in by.values() if x>0),negative_mediator_sum=math.fsum(x for x in by.values() if x<0))
    out=dict(sha=args.sha,t=row["t"],n=g.n,padded=N,cut=K,lambda_q=lam,M_sampled=M,Mprime_sampled=Mp,
             T_E_all_ordered=T.tolist(),independent_antisymmetric_edges=edges,max_skew_residual=float(abs(skew).max()),
             native_signed_receiver_U=native.tolist(),network_receiver_U=net.tolist(),positive_receiver_modes_U=positive.tolist(),negative_receiver_modes_U_magnitude=negative.tolist(),
             physical_weighted_U=storage.tolist(),band_L2_squared=normsq.tolist(),viscosity_weighted_U=vis.tolist(),
             moving_boundary_U=None if move is None else move.tolist(),weighted_U_rhs=None if rhs is None else rhs.tolist(),
             scope="Full native periodic Fourier phase-resolved advective transfer between three partition fields, all 3 mediators. T is E power (U/2). Physical U storage is linear chi-weighted, NOT norm squared of overlapping filtered u_i fields. Viscosity and moving edges use linear chi. Skew transports cancel internal pairwise transfers; pressure drops against div-free u_i but no independent pressure budget. All modes in original sphere retained. Current snapshot only, no continuum certification, no gross individual triad irreversibility assertion.")
    Path(args.out).write_text(json.dumps(out,indent=2));print("FULL_THREE_BAND_NETWORK",json.dumps(out),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--state",required=True);p.add_argument("--sidecar",required=True);p.add_argument("--sha",required=True);p.add_argument("--pad",type=int,default=0);p.add_argument("--work",required=True);p.add_argument("--out",required=True);run(p.parse_args())
