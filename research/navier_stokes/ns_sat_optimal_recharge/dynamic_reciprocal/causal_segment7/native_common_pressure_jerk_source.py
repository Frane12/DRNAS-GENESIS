"""Full native Eulerian/material pressure jerk source decomposition.
Pinned original axial snapshots, no evolution. Entire cubic output of exact stored polynomial.
"""
import argparse,json,math,hashlib,tempfile,os
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from scipy import fft
import nemesis_material_event_order3 as R
def pin_scalar(p,oldK,m):
    old=p.shape[0];f,z=R.fs(old);ix=np.flatnonzero(abs(f)<=oldK);dst=f[ix]%m;iz=np.arange(oldK+1)
    out=np.zeros((m,m,m//2+1),complex);out[np.ix_(dst,dst,iz)]=p[np.ix_(ix,ix,iz)]
    return out
def inv_filter(field,component,m,der=None,lap=False):
    a=R.pad(field,component,m);KK=R.grid(m)
    for sl,kk,k2 in R.slices(m,KK):
        if der is not None:a[sl]*=1j*kk[der]
        if lap:a[sl]*=-k2
    return fft.irfftn(a,s=(m,m,m),axes=(0,1,2),norm="forward",workers=2,overwrite_x=True)
def pin_filter(p,K,m,mode,i,j=None):
    a=pin_scalar(p,2*K,m);KK=R.grid(m)
    for sl,kk,k2 in R.slices(m,KK):
        if mode=="gradQ":a[sl]*=1j*kk[i]*k2
        if mode=="hess":a[sl]*=-kk[i]*kk[j]
        if mode=="lap":a[sl]*=-k2
    return fft.irfftn(a,s=(m,m,m),axes=(0,1,2),norm="forward",workers=2,overwrite_x=True)
def pressure_from_source(src,m,K,x):
    mean=float(np.mean(src));a=fft.rfftn(src,axes=(0,1,2),norm="forward",workers=2,overwrite_x=False)
    KK=R.grid(m);outside=0.
    for sl,kk,k2 in R.slices(m,KK):
        bad=k2>(3*K)**2
        if bad.any():outside=max(outside,float(np.max(abs(a[sl][bad]))))
        np.divide(a[sl],k2,out=a[sl],where=k2>0)
        a[sl]*=~bad
    a[0,0,0]=0
    vals=[-R.moment(a,X,grad=True) for X in x]
    return dict(mean_source=mean,outside_structural_roundoff=outside,jerk_endpoints=[x.tolist() for x in vals],common=((vals[0]+vals[1])/2).tolist(),relative=(vals[0]-vals[1]).tolist())
def main(a):
    z=np.load(a.input);raw=z["u"];x=z["x"];t=float(z["t"]);nu=float(z["nu"]);n=int(z["n"]);cut=int(z["cut"]) if "cut" in z else (n-1)//3
    assert hashlib.sha256(raw.tobytes()).hexdigest()==a.field and hashlib.sha256(x.tobytes()).hexdigest()==a.pair
    u=raw[:,:,:,:n//2+1];f=np.rint(np.fft.fftfreq(n)*n).astype(int);g=SimpleNamespace(n=n,f=f,workers=2);assert abs(t-a.t)<1e-12
    maxk2=0
    for i,kx in enumerate(f):
        k2=kx*kx+f[:,None]**2+np.arange(n//2+1)[None,:]**2;active=np.any(u[:,i]!=0,axis=0)
        if active.any():maxk2=max(maxk2,int(k2[active].max()))
    K=math.isqrt(maxk2)+(math.isqrt(maxk2)**2<maxk2);assert K<=cut
    with tempfile.TemporaryDirectory(dir=os.environ.get("RUNNER_TEMP")) as td:
        fs,ps=R.recurse(g,u,nu,td,K,order=0);U=fs[0];p=ps[0];m=R.evenfast(6*K+2);shape=(m,m,m)
        endU=[R.veval(U,X) for X in x];ap=[-R.moment(p,X,grad=True) for X in x]
        material_advection=[-R.moment(p,X,(u0,),grad=True) for X,u0 in zip(x,endU)]
        G=np.memmap(Path(td)/"grad.bin",dtype=np.float64,mode="w+",shape=(3,3)+shape)
        for i in range(3):
            for j in range(3):G[i,j]=inv_filter(U,i,m,der=j)
        G.flush()
        src=np.memmap(Path(td)/"src.bin",dtype=np.float64,mode="w+",shape=shape)
        pieces={}
        # −u·∇ tr G²: Q = −Δp from complete quadratic pressure.
        src[:]=0
        for i in range(3):
            ur=inv_filter(U,i,m);gr=pin_filter(p,K,m,"gradQ",i);src-=ur*gr;del ur,gr
        pieces["Eulerian_transport"]=pressure_from_source(src,m,K,x);print("JERK_PIECE transport",json.dumps(pieces["Eulerian_transport"]),flush=True)
        for name in ["deformation_cubic","rotation_cubic","rotation_trace_roundoff"]:
            for i in range(0,m,4):
                sl=slice(i,min(m,i+4));A=np.array(G[:,:,sl]);S=(A+A.transpose(1,0,2,3,4))/2;O=(A-A.transpose(1,0,2,3,4))/2
                if name=="deformation_cubic":v=-2*np.einsum("ij...,jk...,ki...->...",S,S,S,optimize=True)
                else:
                    om=np.stack([A[2,1]-A[1,2],A[0,2]-A[2,0],A[1,0]-A[0,1]])
                    if name=="rotation_cubic":v=-1.5*np.einsum("i...,ij...,j...->...",om,S,om,optimize=True)
                    else:v=1.5*(S[0,0]+S[1,1]+S[2,2])*np.sum(om*om,axis=0)
                    del om
                src[sl]=v
                del A,S,O,v
            pieces[name]=pressure_from_source(src,m,K,x);print("JERK_PIECE "+name,json.dumps(pieces[name]),flush=True)
        src[:]=0
        for i in range(3):
            for j in range(i,3):
                H=pin_filter(p,K,m,"hess",i,j)
                if i==j:src-=2*H*G[i,j]
                else:src-=2*H*(G[i,j]+G[j,i])
                del H
        lap=pin_filter(p,K,m,"lap",0)
        for i in range(0,m,4):
            sl=slice(i,min(m,i+4));src[sl]+=(2/3)*(G[0,0,sl]+G[1,1,sl]+G[2,2,sl])*lap[sl]
        pieces["pressure_Hessian_tracefree"]=pressure_from_source(src,m,K,x);print("JERK_PIECE pressure_Hessian_tracefree",json.dumps(pieces["pressure_Hessian_tracefree"]),flush=True)
        for i in range(0,m,4):
            sl=slice(i,min(m,i+4));src[sl]=-(2/3)*(G[0,0,sl]+G[1,1,sl]+G[2,2,sl])*lap[sl]
        del lap
        pieces["pressure_trace_roundoff"]=pressure_from_source(src,m,K,x);print("JERK_PIECE pressure_trace_roundoff",json.dumps(pieces["pressure_trace_roundoff"]),flush=True)
        src[:]=0
        for i in range(3):
            for j in range(3):
                A=inv_filter(U,j,m,der=i,lap=True)
                src+=2*nu*G[i,j]*A;del A
        pieces["viscous_Poisson_source"]=pressure_from_source(src,m,K,x);print("JERK_PIECE viscous_Poisson_source",json.dumps(pieces["viscous_Poisson_source"]),flush=True)
        eulerian=sum(np.array(v["jerk_endpoints"]) for v in pieces.values());adv=np.array(material_advection);material=eulerian+adv
        transport_combined=np.array(pieces["Eulerian_transport"]["jerk_endpoints"])+adv
        ue,ve=endU[0][0],endU[1][0];q=ue-ve;hprime=lambda s:2*s-1+1/(s+1)**2
        Wm=13/4*(hprime(ue)-hprime(ve))/q
        weighted={key:q*q*Wm*v["common"][0] for key,v in pieces.items()}
        weighted["material_Hessian_transport"]=q*q*Wm*(adv[0,0]+adv[1,0])/2
        weighted["transport_commutator"]=q*q*Wm*(transport_combined[0,0]+transport_combined[1,0])/2
        out=dict(q2Wm=q*q*Wm,Wm=Wm,common_weighted_jerk_parts=weighted,material_transport_combined=transport_combined.tolist(),t=t,n=n,K=K,pad=m,field_sha=a.field,pair_sha=a.pair,U=[v.tolist() for v in endU],pieces=pieces,source_mean_sum=sum(v["mean_source"] for v in pieces.values()),Eulerian_jerk=eulerian.tolist(),material_Hessian_transport=adv.tolist(),material_jerk=material.tolist(),common_material_jerk=((material[0]+material[1])/2).tolist(),relative_material_jerk=(material[0]-material[1]).tolist(),scope="complete cubic Poisson source decomposition of actual stored polynomial; numeric instantaneous, no continuum trajectory certificate")
        Path(a.output).write_text(json.dumps(out,indent=2));print("COMMON_PRESSURE_JERK_RESULT",json.dumps(out),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--input",required=True);p.add_argument("--field",required=True);p.add_argument("--pair",required=True);p.add_argument("--t",type=float,required=True);p.add_argument("--output",default="common_pressure_jerk.json");a=p.parse_args();main(a)
