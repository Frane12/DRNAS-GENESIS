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
    names=["all","exterior","direct","partner","reciprocal","remainder","partial_frozen_before_orient","partial_frozen_after_orient","partial_frozen_extra_fullP","partial_frozen_after_fullP"]
    metrics=["count","O","P","positive_CPminus_cO","actual_positive_defect","actual_opposing","signed_Gminus_halfQ","G","Q","P_half_minus_N","spectral_P_H","spectral_N_H","spectral_margin","spectral_net","tau_grad2"]
    out={m:{v:0. for v in metrics} for m in names};maxerr=0.;spectralErr=0.;excluded=0;minS=1e9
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
        mineig=np.linalg.eigvalsh(S)[:,0];minS=min(minS,float(mineig.min()));assert np.all(mineig>0)
        G=np.zeros(len(O));Q=G.copy();Gamma=G.copy();L=G.copy()
        D=K@CC;kd=Kact(du,n);eU=A0/ru[:,None];eV=B0/rv[:,None]
        def Emat(e):
            return e[:,:,None]*kd[:,None,:]+kd[:,:,None]*e[:,None,:]+dot(e,kd)[:,None,None]*(np.eye(3)-e[:,:,None]*e[:,None,:])
        EU,EV=Emat(eU),Emat(eV);Diff=EU-EV;Sum=EU+EV
        AA=S+Diff/4;XX=D+Sum;MM=Diff-(D.transpose(0,2,1)@np.linalg.solve(S,D))/4
        TT=np.empty((len(O),6,6));TT[:,:3,:3]=AA;TT[:,:3,3:]=XX/2;TT[:,3:,:3]=XX.transpose(0,2,1)/2;TT[:,3:,3:]=MM
        # orthonormal spectral projectors in the fixed (B,m) coordinate; no raw endpoint basis substitution.
        lam,eig=np.linalg.eigh(TT);PH=np.zeros(len(O));NH=PH.copy()
        for k in range(3):
            ca,cb=GA[:,:,k],GB[:,:,k];bb=ca-cb;mm=(ca+cb)/2
            ell=np.einsum('ij,...jk,...k->...i',K,CC,mm)
            Is=np.linalg.solve(S,ell[...,None])[...,0];zz=bb+.5*Is
            Q+=2*dot(zz,np.einsum('...ij,...j->...i',S,zz));L+=.5*dot(ell,Is)
            gg=dot(D2(A0,ca,ru)-D2(B0,cb,rv),Kact(du,n));Gamma+=gg
            G+=gg+2*dot(np.einsum('...ij,...j->...i',DA,ca)-np.einsum('...ij,...j->...i',DB,cb),Kact(bb,n))
            zz6=np.concatenate((bb,mm),axis=1);pr=np.einsum("...ji,...j->...i",eig,zz6)**2;PH+=np.sum(np.maximum(lam,0)*pr,axis=1);NH+=np.sum(np.maximum(-lam,0)*pr,axis=1)
        maxerr=max(maxerr,float(np.max(abs(G-(Q+Gamma-L)))));spectralErr=max(spectralErr,float(np.max(abs((PH-NH)-(G-Q/2)))))
        outer=(x>1)&(r<Rfar)&(w<Wcrit)&(dot(du,du)>w*T)
        direct=outer&(w<=max(L1,L2));partner=outer&~direct&(w<=Lp);recip=outer&~direct&~partner&(r<=rr)
        # Frozen partial ownership on this particular diagnostic annulus, NOT full R3 owner.
        # Manifest R_j=4*2^-j and chi_j=chi0(rho/R_j)-chi0(2rho/R_j).
        # Original unknown weak/strong-cone/relative-gradient/other component allocations omitted.
        # Nothing here can certify all actual remaining ownership or transfer a signed bound to it.
        grad2=np.sum(GA*GA,axis=(1,2))+np.sum(GB*GB,axis=(1,2))
        d2=dot(du,du); before=np.zeros(len(O));after=before.copy();btau=before.copy();atau=before.copy();extra=before.copy();rest=before.copy();etau=before.copy();rtau=before.copy()
        def step(z):
            if z<=0:return 1.
            if z>=1:return 0.
            p=math.exp(-1/(1-z));q=math.exp(-1/z);return p/(p+q)
        def chi0(z):return step(2*z-1)
        R0=4.;Rfar_f=min((math.sqrt(E)*Z/(Z+a))**(2/3),(Z**1.5/(Z+a))**2)
        Rpair=math.sqrt((Z+a)/(Z*A))
        Nnu=sum(4.*2**(-j)>Rnu for j in range(64))
        tlog=(1+a/Z)/(1+Nnu)
        for Rj in [4.,2.,1.,.5,.25]:
            chi=chi0(r/Rj)-chi0(2*r/Rj)
            if chi<=0:continue
            # Micro/Ring and old floor do not activate for Rj>=1, r0,r_c<=1/1024, Rprev<=1/16, Qrecord>=1.
            assert Rj>=1.
            xj=Rj/Rnu
            tau=(xj**(-delta))*(1+a/Z)
            Wj=xj**delta*min(Rj*Rj*A,Z)*math.sqrt(Z*A)/(Z+a)
            B_e=dot((ru**2/(ru+1))[:,None]*A0-(rv**2/(rv+1))[:,None]*B0,Kact(du,n))
            cap=(Rj/R0)**.75*(ru**2+rv**2)
            frac=np.zeros(len(O));active=(ru+rv>=8)
            assert np.all(B_e[active]+cap[active]>0)
            frac[active]=(cap[active]/(B_e[active]+cap[active]))**2
            assert np.all((frac>=0)&(frac<=1+1e-12))
            owner=chi*(1-frac)
            if Rj<=min(R0,Rnu):owner*=0
            elif Rj<=Rpair:owner*=~(w>=math.sqrt(A/Z))
            if xj>1:
                owner*=~(w>=Wj)
                owner*=~(d2<=w*tau)
                owner*=~(d2<=w*tlog)
            owner*=~(P<=(c/C)*O)
            if Rj>=Rfar_f:owner*=0
            if xj>1:
                l1=(Z*A)**.25*xj**-2;l2=(Z+a)**(1/3)*(A/Z)**(1/6)*xj**-1
                cp=min(Rj**-.5*math.sqrt(E),E**.25*Z**.25)
                lp=((Z+a)*(Rj/Rfar_f)**delta/(cp*(Z*A)**(1/3)))**1.5
                rc=math.sqrt(Z/A)*xj**(-2)/(1+math.log(xj))
                owner*=~(w<=min(Wj,max(l1,l2)))
                if Rj<Rfar_f:owner*=~(w<=min(Wj,lp))
                if Rj<=rc:owner*=~((tau/4<w)&(w<Wj))
            # Only exact pointwise T PSD is removed separately for this declared diagnostic,
            # not assumed to implement the unknown previous strong-cone mask.
            owner*=~(lam[:,0]>=0)
            before+=owner;btau+=owner*tau*grad2
            owner2=owner*(NH>PH/2+tau*grad2)
            after+=owner2;atau+=owner2*tau*grad2
            owner3=owner2*(NH<=PH)
            owner4=owner2*(NH>PH)
            extra+=owner3;rest+=owner4;etau+=owner3*tau*grad2;rtau+=owner4*tau*grad2
        assert np.max(abs(extra+rest-after))<1e-14
        masks=[np.ones(len(O),bool),outer,direct,partner,recip,outer&~direct&~partner&~recip,before,after,extra,rest]
        data=[O,P,np.maximum(C*P-c*O,0),np.maximum(Q/2-G,0),np.maximum(G-Q/2,0),G-Q/2,G,Q,.5*np.maximum(G-Q/2,0)-np.maximum(Q/2-G,0),PH,NH,PH/2-NH,PH-NH]
        for name,mask in zip(names,masks):
            d=out[name];d["count"]+=float(mask.sum())
            for key,xx in zip(metrics[1:-1],data):d[key]+=float(np.dot(xx,mask))
            d["tau_grad2"]+=float(btau.sum() if name=="partial_frozen_before_orient" else atau.sum() if name=="partial_frozen_after_orient" else etau.sum() if name=="partial_frozen_extra_fullP" else rtau.sum() if name=="partial_frozen_after_fullP" else np.dot(mask,T*grad2))
    for q in out.values():
        for k in q:q[k]/=len(U)
    return dict(out=out,max_identity_error=maxerr,max_spectral_error=spectralErr,excluded_fraction=excluded/len(U),minS=minS)
def angles(n):
    import itertools
    if n==6:return [(s*np.eye(3)[i],1/6) for i in range(3) for s in (-1,1)]
    if n==14:return [(s*np.eye(3)[i],1/15) for i in range(3) for s in (-1,1)]+[(np.array(x)/math.sqrt(3),3/40) for x in itertools.product([-1,1],repeat=3)]
    if n in [26,50]:
      wa,we,wc,wp=(1/21,4/105,9/280,0) if n==26 else (0.012698412698412698,0.02257495590828924,0.02109375,0.02017333553791887)
      v=[(s*np.eye(3)[i],wa) for i in range(3) for s in (-1,1)]
      for zero in range(3):
        for s1,s2 in itertools.product([-1,1],repeat=2):
          u=np.zeros(3);u[np.arange(3)!=zero]=np.array([s1,s2])/math.sqrt(2);v.append((u,we))
      v += [(np.array(x)/math.sqrt(3),wc) for x in itertools.product([-1,1],repeat=3)]
      if n==50:
        a=1/math.sqrt(11);b=3/math.sqrt(11)
        for j in range(3):
          for sig in itertools.product([-1,1],repeat=3):
            x=np.full(3,a);x[j]=b;x*=sig;v.append((x,wp))
    else:
      sets=[(1,0.,.01154401154401154),(3,0.,.01194390908585628),(4,.3696028464541502,.01111055571060340),(4,.6943540066026664,.01187650129453714),(5,.3742430390903412,.01181230374690448)] if n==86 else [(1,0.,.003828270494937162),(3,0.,.009793737512487512),(4,.1851156353447362,.008211737283191111),(4,.6904210483822922,.009942814891178103),(4,.3956894730559419,.009595471336070963),(5,.4783690288121502,.009694996361663028)]
      assert n in [86,110]
      v=[]
      for kind,a,w in sets:
        if kind==1:v += [(s*np.eye(3)[i],w) for i in range(3) for s in (-1,1)]
        if kind==3:v += [(np.array(x)/math.sqrt(3),w) for x in itertools.product([-1,1],repeat=3)]
        if kind==4:
          for j in range(3):
            for sig in itertools.product([-1,1],repeat=3):
              x=np.full(3,a);x[j]=math.sqrt(1-2*a*a);x*=sig;v.append((x,w))
        if kind==5:
          b=math.sqrt(1-a*a)
          for zero in range(3):
            for p in [(a,b),(b,a)]:
              for sig in itertools.product([-1,1],repeat=2):
                u=np.zeros(3);u[np.arange(3)!=zero]=np.array(p)*sig;v.append((u,w))
    assert len(v)==n and abs(sum(w for x,w in v)-1)<1e-14
    # independent monomial moment check through intended total degree=7 or 11.
    deg={26:7,50:11,86:15,110:17}[n]
    def dfact(k):
      z=1
      while k>0:z*=k;k-=2
      return z
    err=0.
    for i in range(deg+1):
      for j in range(deg+1-i):
        for k in range(deg+1-i-j):
          target=0. if any(q%2 for q in (i,j,k)) else dfact(i-1)*dfact(j-1)*dfact(k-1)/dfact(i+j+k+1)
          got=sum(w*x[0]**i*x[1]**j*x[2]**k for x,w in v)
          err=max(err,abs(got-target))
    assert err<1e-12,(n,err)
    print("ANGULAR_MONOMIAL_CHECK",n,deg,err,flush=True)
    return v
def run(raw,N,M,angular,radial,Z,A,E,a):
    U,GU=fields(raw,N,M,np.zeros(3));r,w=leggauss(abs(radial));
    if radial>0: rs=.9+.1*r;ww=.1*w
    else: rs=np.concatenate([.85+.05*r,.95+.05*r]);ww=np.tile(.05*w,2)
    r=(rs-.9)/.1
    # compact C-infinity radial bump on [0.8,1.0], kernel rho^-3 times shell volume; normalized radial mass
    rw=ww*np.exp(-1/(1-r*r))/rs;rw/=rw.sum()
    result=None;maxerr=0.;spectralErr=0.;excluded=0.;minS=1e9
    radial_records=[]
    for radius,weight in zip(rs,rw):
      point=None
      for n,aw in angles(angular):
        V,GV=fields(raw,N,M,-radius*n);q=accum(U,V,GU,GV,n,radius,Z,A,E,a);p=weight*aw
        if result is None:result={k:{v:0. for v in z} for k,z in q["out"].items()}
        if point is None:point={k:{v:0. for v in z} for k,z in q["out"].items()}
        for k,z in q['out'].items():
          for v,b in z.items():point[k][v]+=aw*b
        for k,z in q["out"].items():
          for v,b in z.items():result[k][v]+=p*b
        maxerr=max(maxerr,q["max_identity_error"]);spectralErr=max(spectralErr,q["max_spectral_error"]);excluded+=p*q["excluded_fraction"];minS=min(minS,q["minS"])
        print("SHELL_PROGRESS",M,angular,radial,float(radius),n.tolist(),flush=True)
      radial_records.append(dict(radius=float(radius),weight=float(weight),result=point))
    return dict(M=M,angular=angular,radial=radial,radial_records=radial_records,result=result,max_identity_error=maxerr,max_spectral_error=spectralErr,excluded_fraction=excluded,minS=minS)
def main(args):
    z=np.load(args.input);raw=z["u"];N=int(z["n"]);assert hashlib.sha256(raw.tobytes()).hexdigest()==args.field;assert hashlib.sha256(z["x"].tobytes()).hexdigest()==args.pair;assert abs(float(z["t"])-args.t)<1e-12
    raw=raw[:,:,:,:N//2+1]
    Z=args.Z;A=args.A;E=args.E;a=A/Z**2
    out=[]
    for M,angular,radial in [(args.grid,args.angular,args.radial)]:
      q=run(raw,N,M,angular,radial,Z,A,E,a);q.update(t=args.t,field=args.field,pair=args.pair,nu=float(z["nu"]),scope="periodic particular bump / partial frozen manifest, not complete R3 owner",record="M=Z diagnostic");out.append(q);Path("partner_shell_spectral_fullP.json").write_text(json.dumps(out,indent=2));print("FULLP_SPECTRAL_SHELL_RESULT",json.dumps(q),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--input",required=True);p.add_argument("--field",required=True);p.add_argument("--pair",required=True);p.add_argument("--t",type=float,required=True);p.add_argument("--Z",type=float,required=True);p.add_argument("--A",type=float,required=True);p.add_argument("--E",type=float,required=True);p.add_argument("--grid",type=int,required=True);p.add_argument("--angular",type=int,required=True);p.add_argument("--radial",type=int,required=True);main(p.parse_args())
