"""Read-only particular annular quadrature of actual original h=|u|u gradient debit.
Not a master R_rem mask or continuum certificate. Preserve full native Fourier support.
"""
import argparse,json,math,hashlib
import numpy as np
from scipy import fft
from numpy.polynomial.legendre import leggauss
from pathlib import Path
C=110000.;c=1/40;Rfar=2*math.pi;delta=1/3
def dot(x,y):return np.einsum('...i,...i->...',x,y)
def Kact(x,n):return .25*x+3*dot(x,n)[...,None]*n
def Dmat(u,r):
    return r[:,None,None]*np.eye(3)+u[:,:,None]*u[:,None,:]/r[:,None,None]
def D2(u,a,r):
    dr=dot(u,a)/r
    return 2*dr[:,None]*a+((dot(a,a)-dr**2)/r)[:,None]*u
def fields(raw,N,M,shift):
    f=np.rint(np.fft.fftfreq(N)*N).astype(int);ix=np.flatnonzero(abs(f)<M//2);iz=np.arange(min(N//2+1,M//2))
    if np.count_nonzero(raw[:,np.abs(f)>=M//2])+np.count_nonzero(raw[:,:,np.abs(f)>=M//2])+np.count_nonzero(raw[:,:,:,len(iz):]):raise ValueError("unretained nonzero Fourier input")
    raw=raw[:,ix][:,:,ix][:,:,:,iz];ff=f[ix]
    phase=np.exp(1j*ff*shift[0])[:,None,None]*np.exp(1j*ff*shift[1])[None,:,None]*np.exp(1j*iz*shift[2])[None,None,:]
    u=np.empty((M**3,3));G=np.empty((M**3,3,3))
    dst=ff%M
    for j in range(3):
        q=raw[j]*phase
        a=np.zeros((M,M,M//2+1),complex)
        a[np.ix_(dst,dst,iz)]=q
        u[:,j]=fft.irfftn(a,s=(M,M,M),norm="forward",workers=2).ravel()
        for i,k in enumerate([ff[:,None,None],ff[None,:,None],iz[None,None,:]]):
            a[np.ix_(dst,dst,iz)]=1j*k*q
            G[:,j,i]=fft.irfftn(a,s=(M,M,M),norm="forward",workers=2).ravel()
    return u,G
def accum(U,V,GU,GV,n,r,Z,A,E,a):
    Rnu=(Z+a)/(Z*A)**.75;x=r/Rnu
    Wcrit=x**delta*min(r*r*A,Z)*math.sqrt(Z*A)/(Z+a);T=x**(-delta)*(1+a/Z)
    L1=(Z*A)**.25*x**-2;L2=(Z+a)**(1/3)*(A/Z)**(1/6)*x**-1
    Cj=min(r**-.5*math.sqrt(E),E**.25*Z**.25);Lp=((Z+a)*(r/Rfar)**delta/(Cj*(Z*A)**(1/3)))**1.5
    rr=math.sqrt(Z/A)*x**(-2)/(1+math.log(x))
    names=["all","exterior","direct","partner","reciprocal","remainder"]
    metrics=["count","O","P","positive_CPminus_cO","actual_positive_defect","actual_negative_defect","signed_Gminus_halfQ","G","Q","Gamma","L","Qeig0","Qeig1","Qeig2","positive_defect_mass","negative_defect_mass"]
    out={m:{v:0. for v in metrics} for m in names};maxerr=0.;excluded=0;minS=1e9
    for i in range(0,len(U),32768):
        A0=U[i:i+32768];B0=V[i:i+32768];GA=GU[i:i+32768];GB=GV[i:i+32768]
        ru=np.sqrt(dot(A0,A0));rv=np.sqrt(dot(B0,B0));w=(ru+rv)/2;du=A0-B0
        # exact smooth h except endpoints at zero. O/P remain finite, omit degenerate sample from Hess audit and report mass.
        good=(ru>1e-12)&(rv>1e-12)
        excluded+=np.count_nonzero(~good)
        if not np.any(good):continue
        A0,B0,GA,GB,ru,rv,w,du=[v[good] for v in [A0,B0,GA,GB,ru,rv,w,du]]
        O=ru*np.sum(GA*GA,axis=(1,2))+rv*np.sum(GB*GB,axis=(1,2));P=rv*np.sum(GA*GA,axis=(1,2))+ru*np.sum(GB*GB,axis=(1,2))
        DA,DB=Dmat(A0,ru),Dmat(B0,rv);PP=(DA+DB)/2;CC=DA-DB
        K=.25*np.eye(3)+3*np.outer(n,n);KP=K@PP;S=(KP+KP.transpose(0,2,1))/2
        # no formal universal positivity inferred; actual sampled minimum eigenvalue and solve where positive.
        eigs,evec=np.linalg.eigh(S);mineig=eigs[:,0];minS=min(minS,float(mineig.min()));assert np.all(mineig>0)
        G=np.zeros(len(O));Q=G.copy();Gamma=G.copy();L=G.copy();Qeig=np.zeros((len(O),3))
        for k in range(3):
            ca,cb=GA[:,:,k],GB[:,:,k];bb=ca-cb;mm=(ca+cb)/2
            ell=np.einsum('ij,...jk,...k->...i',K,CC,mm)
            Is=np.linalg.solve(S,ell[...,None])[...,0];zz=bb+.5*Is
            Q+=2*dot(zz,np.einsum('...ij,...j->...i',S,zz));L+=.5*dot(ell,Is);zproj=np.einsum('...ji,...j->...i',evec,zz);Qeig+=2*eigs*zproj**2
            gg=dot(D2(A0,ca,ru)-D2(B0,cb,rv),Kact(du,n));Gamma+=gg
            G+=gg+2*dot(np.einsum('...ij,...j->...i',DA,ca)-np.einsum('...ij,...j->...i',DB,cb),Kact(bb,n))
        maxerr=max(maxerr,float(np.max(abs(G-(Q+Gamma-L)))))
        outer=(x>1)&(r<Rfar)&(w<Wcrit)&(dot(du,du)>w*T)
        direct=outer&(w<=max(L1,L2));partner=outer&~direct&(w<=Lp);recip=outer&~direct&~partner&(r<=rr)
        masks=[np.ones(len(O),bool),outer,direct,partner,recip,outer&~direct&~partner&~recip]
        for name,mask in zip(names,masks):
            d=out[name];d["count"]+=np.count_nonzero(mask)
            for key,xx in zip(metrics[1:],[O,P,np.maximum(C*P-c*O,0),np.maximum(Q/2-G,0),np.maximum(G-Q/2,0),G-Q/2,G,Q,Gamma,L,Qeig[:,0],Qeig[:,1],Qeig[:,2],(Q/2>G),(G>Q/2)]):d[key]+=float(xx[mask].sum())
    for q in out.values():
        for k in q:q[k]/=len(U)
    return dict(out=out,max_identity_error=maxerr,excluded_fraction=excluded/len(U),minS=minS)
def angles(n):
    v=[(s*np.eye(3)[i],1/6 if n==6 else 1/15) for i in range(3) for s in (-1,1)]
    if n==14:
      import itertools
      v+= [(np.array(x)/math.sqrt(3),3/40) for x in itertools.product([-1,1],repeat=3)]
    return v
def run(raw,N,M,angular,radial,Z,A,E,a):
    U,GU=fields(raw,N,M,np.zeros(3));r,w=leggauss(radial);rs=.9+.1*r;ww=.1*w
    # compact C-infinity radial bump on [0.8,1.0], kernel rho^-3 times shell volume; normalized radial mass
    rw=ww*np.exp(-1/(1-r*r))/rs;rw/=rw.sum()
    result=None;maxerr=0.;excluded=0.;minS=1e9
    for radius,weight in zip(rs,rw):
      for n,aw in angles(angular):
        V,GV=fields(raw,N,M,-radius*n);q=accum(U,V,GU,GV,n,radius,Z,A,E,a);p=weight*aw
        if result is None:result={k:{v:0. for v in z} for k,z in q["out"].items()}
        for k,z in q["out"].items():
          for v,b in z.items():result[k][v]+=p*b
        maxerr=max(maxerr,q["max_identity_error"]);excluded+=p*q["excluded_fraction"];minS=min(minS,q["minS"])
        print("SHELL_PROGRESS",M,angular,radial,float(radius),n.tolist(),flush=True)
    return dict(M=M,angular=angular,radial=radial,result=result,max_identity_error=maxerr,excluded_fraction=excluded,minS=minS)
def main(args):
    z=np.load(args.input);raw=z["u"];N=int(z["n"]);assert hashlib.sha256(raw.tobytes()).hexdigest()==args.field;assert hashlib.sha256(z["x"].tobytes()).hexdigest()==args.pair;assert abs(float(z["t"])-args.t)<1e-12
    raw=raw[:,:,:,:N//2+1]
    Z=args.Z;A=args.A;E=args.E;a=A/Z**2
    out=[]
    for M,angular,radial in [(128,6,2),(160,6,2),(160,14,3)]:
      q=run(raw,N,M,angular,radial,Z,A,E,a);q.update(t=args.t,field=args.field,pair=args.pair,nu=float(z["nu"]));out.append(q);Path("partner_shell_lifecycle.json").write_text(json.dumps(out,indent=2));print("LIFECYCLE_SHELL_RESULT",json.dumps(q),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--input",required=True);p.add_argument("--field",required=True);p.add_argument("--pair",required=True);p.add_argument("--t",type=float,required=True);p.add_argument("--Z",type=float,required=True);p.add_argument("--A",type=float,required=True);p.add_argument("--E",type=float,required=True);main(p.parse_args())
