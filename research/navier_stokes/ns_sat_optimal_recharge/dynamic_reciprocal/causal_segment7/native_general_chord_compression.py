"""Full native general chord compression identity, no material assumption along interior.
Exact modal averages of linear fields, independent high-order nonlinear chord quadrature.
"""
import argparse,json,math,hashlib,tempfile,os
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from numpy.polynomial.legendre import leggauss
import nemesis_material_event_order3 as R
def line_factor(kk,mid,y):
    angle=sum(kk[j]*mid[j] for j in range(3));arg=sum(kk[j]*y[j] for j in range(3))
    return np.exp(1j*angle)*np.sinc(arg/(2*np.pi))
def linear_avgs(U,p,mid,y,n,nu):
    out=dict(s=0.,Gn=np.zeros(3),V=0.,Knn=0.,K0nn=0.,traceK=0.)
    KK=R.grid(U.n);w=np.where(U.z==0,1.,2.)[None,None,:]
    for sl,kk,k2 in R.slices(U.n,KK):
        kn=sum(kk[j]*n[j] for j in range(3));phase=line_factor(kk,mid,y)*w
        ud=sum(U.a[j,sl]*n[j] for j in range(3))
        sk=1j*kn*ud
        out["s"]+=float(np.sum((sk*phase).real))
        out["V"]+=float(np.sum((-nu*k2*sk*phase).real))
        for j in range(3):out["Gn"][j]+=float(np.sum((1j*kn*U.a[j,sl]*phase).real))
    m=p.shape[0];KK=R.grid(m);z=np.arange(m//2+1);w=np.where(z==0,1.,2.)[None,None,:]
    for sl,kk,k2 in R.slices(m,KK):
        kn=sum(kk[j]*n[j] for j in range(3));v=p[sl]*line_factor(kk,mid,y)*w
        out["Knn"]+=float(np.sum((-kn**2*v).real))
        out["K0nn"]+=float(np.sum(((-kn**2+k2/3)*v).real))
        out["traceK"]+=float(np.sum((-k2*v).real))
    return out
def chord_gradients(U,mid,y,theta):
    # Direct complete native half-Fourier sum. Chunk over active coefficients only.
    G=np.zeros((len(theta),3,3));f=U.f;z=U.z
    for i,kx in enumerate(f):
        if abs(kx)>U.K:continue
        uu=np.array([U.a[j,i] for j in range(3)])
        iy,iz=np.nonzero(np.any(uu!=0,axis=0))
        for start in range(0,len(iy),4096):
            sl=slice(start,start+4096);jj=iy[sl];ll=iz[sl]
            if not len(jj):continue
            k=np.stack((np.full(len(jj),kx),f[jj],z[ll]),axis=1)
            phase=np.exp(1j*(k@mid));weight=np.where(ll==0,1.,2.)
            coeff=(uu[:,jj,ll].T[:,:,None]*(1j*k[:,None,:])*(phase*weight)[:,None,None]).reshape(len(jj),9)
            osc=np.exp(1j*theta[:,None]*(k@y)[None,:])
            G+=(osc@coeff).real.reshape(len(theta),3,3)
    return G
def nonlinear(U,mid,y,n,order):
    theta,w=leggauss(order);theta=theta/2;w=w/2
    G=chord_gradients(U,mid,y,theta);J=np.eye(3)-np.outer(n,n)
    s=np.einsum("i,tij,j->t",n,G,n)
    c=np.einsum("ij,tjk,k->ti",J,G,n)
    r=np.einsum("ij,tkj,k->ti",J,G,n)
    B=np.einsum("ij,tjk,kl->til",J,G,J)
    S0=.5*(B+B.transpose(0,2,1))+.5*s[:,None,None]*J
    Sn=.5*(r+c)
    om=np.stack([G[:,2,1]-G[:,1,2],G[:,0,2]-G[:,2,0],G[:,1,0]-G[:,0,1]],axis=1)
    dev=np.sum(S0*S0,axis=(1,2));shear=np.sum(Sn*Sn,axis=1);om2=np.sum(om*om,axis=1)
    trG2=np.einsum("tij,tji->t",G,G);trace=np.trace(G,axis1=1,axis2=2)
    mean=lambda q:float(w@q)
    sm=mean(s);var=mean((s-sm)**2)
    return dict(order=order,s_mean=sm,s2=mean(s*s),Var_s=var,transverse_dev=mean(dev),offaxis_shear=mean(shear),omega2=mean(om2),Qgen=.5*var+(mean(dev)+2*mean(shear))/3,Omega=mean(om2)/6,traceG2=mean(trG2),pointwise_trace_identity_error=float(np.max(abs(trG2-(1.5*s*s+dev+2*shear-.5*om2)))),divergence_max=float(np.max(abs(trace))),c_mean=(w@c).tolist())
def main(a):
    pth=Path(a.input);z=np.load(pth);raw=z["u"];x=z["x"];t=float(z["t"]);nu=float(z["nu"]);n_grid=int(z["n"]);cut=int(z["cut"]) if "cut" in z else (n_grid-1)//3
    assert hashlib.sha256(raw.tobytes()).hexdigest()==a.field
    assert hashlib.sha256(x.tobytes()).hexdigest()==a.pair
    assert x.shape==(2,3) and np.isfinite(x).all()
    if a.filesha:
        h=hashlib.sha256()
        with pth.open("rb") as f:
            while c:=f.read(1024*1024):h.update(c)
        assert h.hexdigest()==a.filesha
    assert abs(t-a.t)<1e-12
    u=raw[:,:,:,:n_grid//2+1];f=np.rint(np.fft.fftfreq(n_grid)*n_grid).astype(int);g=SimpleNamespace(n=n_grid,f=f,workers=2)
    maxk2=0
    for i,kx in enumerate(f):
        k2=kx*kx+f[:,None]**2+np.arange(n_grid//2+1)[None,:]**2;active=np.any(u[:,i]!=0,axis=0)
        if active.any():maxk2=max(maxk2,int(k2[active].max()))
    K=math.isqrt(maxk2)+(math.isqrt(maxk2)**2<maxk2);assert K<=cut
    y=x[0]-x[1];rho=np.linalg.norm(y);nn=y/rho;mid=(x[0]+x[1])/2;proj=np.eye(3)-np.outer(nn,nn)
    with tempfile.TemporaryDirectory(dir=os.environ.get("RUNNER_TEMP")) as td:
        fs,ps=R.recurse(g,u,nu,td,K,order=0);U=fs[0];p=ps[0]
        endu=[R.veval(U,X) for X in x];endp=[R.moment(p,X,grad=True) for X in x];endlap=[R.veval(U,X,lap=True) for X in x]
        d=endu[0]-endu[1];q=nn@d;b=-q/rho;Dn=proj@d/rho;Dn2=float(Dn@Dn)
        da=-(endp[0]-endp[1])+nu*(endlap[0]-endlap[1])
        direct=b*b-Dn2-nn@da/rho
        av=linear_avgs(U,p,mid,y,nn,nu)
        av["Gn"]=av["Gn"].tolist()
        chord=b*b-Dn2+av["Knn"]-av["V"]
        res=dict(t=t,n_grid=n_grid,nu=nu,K=K,pressure_pad=int(p.shape[0]),field_sha=a.field,pair_sha=a.pair,x=x.tolist(),rho=float(rho),q=float(q),b=float(b),n=nn.tolist(),d=d.tolist(),Dn=Dn.tolist(),Dn2=Dn2,
            pressure_endpoint=(endp[0]-endp[1]).tolist(),visc_endpoint=(nu*(endlap[0]-endlap[1])).tolist(),bprime_direct=float(direct),bprime_linear_chord=float(chord),
            mean_s_endpoint_error=float(av["s"]+b),mean_Dn_endpoint_error=float(np.linalg.norm(proj@np.array(av["Gn"])-Dn)),
            mean_pressure_endpoint_error=float(av["Knn"]-nn@(endp[0]-endp[1])/rho),
            mean_visc_endpoint_error=float(av["V"]-nu*nn@(endlap[0]-endlap[1])/rho),
            linear=av,nonlinear=[])
        print("CHORD_LINEAR",json.dumps(res),flush=True)
        for order in [32,64,128]:
            v=nonlinear(U,mid,y,nn,order)
            v["b2half"]=b*b/2;v["pressure_aniso"]=av["K0nn"];v["visc_signed"]=-av["V"];v["Q_signed"]=-v["Qgen"];v["Omega_signed"]=v["Omega"];v["angle_signed"]=-Dn2
            v["bprime_general"]=float(v["b2half"]+v["pressure_aniso"]+v["visc_signed"]+v["Q_signed"]+v["Omega_signed"]+v["angle_signed"])
            v["general_minus_direct"]=float(v["bprime_general"]-direct)
            v["poisson_trace_residual"]=float(v["traceG2"]+av["traceK"])
            res["nonlinear"].append(v);print("CHORD_QUAD",json.dumps(v),flush=True)
        res["scope"]="full stored periodic polynomial, exact modal linear integrals, nonlinear Gauss convergence numerical; no continuum trajectory certificate or universal bound"
        Path(a.output).write_text(json.dumps(res,indent=2));print("GENERAL_CHORD_RESULT",json.dumps(res),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--input",required=True);p.add_argument("--t",type=float,required=True);p.add_argument("--field",required=True);p.add_argument("--pair",required=True);p.add_argument("--filesha");p.add_argument("--output",default="chord.json");main(p.parse_args())
