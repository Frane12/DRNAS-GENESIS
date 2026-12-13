"""EXIT67: rational chi^-1 upper bound for the continuous tent reconstruction.
No bound on its error relative to exact p2. All weight integration uses integers.
Run: python exit67_endpoint.py /path/to/exit64_pilot.py [m] [dt]
"""
import sys,math,json,itertools
from pathlib import Path
from fractions import Fraction as F
import numpy as np
S=2**34; U=10**6

def weights(R,m):
    l=np.arange(-m,m,dtype=np.int64);A=m-np.abs(l);B=np.where(l>=0,-1,1);w=2*A+B
    wp=w[:,None,None]*w[None,:,None]*w[None,None,:]
    peak=A+np.maximum(B,0);pk=peak[:,None,None]*peak[None,:,None]*peak[None,None,:]
    axis=[]
    for j in range(R+1):
        V=m*j+l;mn=np.where((V<=0)&(V+1>=0),0,np.minimum(V*V,(V+1)**2));mx=np.maximum(V*V,(V+1)**2)
        num=12*A*V*V+6*(2*A*V+B*V*V)+4*(A+2*B*V)+3*B
        axis.append((mn,mx,num))
    q=np.array([0]+[math.isqrt((U*m)**2//z)+1 for z in range(1,3*(m*(R+1))**2+1)],dtype=np.int64)
    W={};den=8*m**6*U
    for i,j,k in itertools.combinations_with_replacement(range(R+1),3):
        x,y,z=axis[i],axis[j],axis[k]
        lo=x[0][:,None,None]+y[0][None,:,None]+z[0][None,None,:]
        hi=x[1][:,None,None]+y[1][None,:,None]+z[1][None,None,:]
        ps=x[2][:,None,None]*w[None,:,None]*w[None,None,:]+y[2][None,:,None]*w[:,None,None]*w[None,None,:]+z[2][None,None,:]*w[:,None,None]*w[None,:,None]
        mask=lo>0;lm=lo[mask];hm=hi[mask];ww=wp[mask]
        rem=ps[mask]-6*ww*lm;assert np.min(rem)>=0 and np.all(rem<=6*ww*(hm-lm))
        ql=q[lm];qh=q[hm];dif=ql-qh
        assert int(dif.max())*int(rem.max())<2**63
        v=ww*ql-(dif*rem)//(6*(hm-lm));assert np.all(v>=0)
        # For a cell touching k=0, it lies in an octant of radius sqrt(3)/m.
        # Integral 1/r over the octant is 3*pi/(4*m^2); multiply by max tent weight.
        sing=F(3*22*int(pk[~mask].sum()),4*7*m**5)
        W[i,j,k]=F(int(v.sum()),den)+sing
    return W

def endpoint(p,dk,m):
    n=p.shape[0];R=n//2;W=weights(R,m);raw=np.rint(np.stack((p.real,p.imag),axis=-1)*S).astype(np.int64).reshape(-1,6)
    assert np.max(np.abs(raw))<2**29
    total=F(0);groups={}
    for j,row,exact in zip(itertools.product(range(-R,R+1),repeat=3),raw,p.reshape(-1,3)):
        if not np.any(exact):continue
        nn=math.isqrt(sum(int(x)**2 for x in row))+3;key=tuple(sorted(map(abs,j)))
        groups[key]=groups.get(key,0)+nn
    for key,nn in groups.items():total+=W[key]*F(nn,S)
    return dk**2*total,len(W)

def main():
    path=Path(sys.argv[1]);m=int(sys.argv[2]) if len(sys.argv)>2 else 12;dt=float(sys.argv[3]) if len(sys.argv)>3 else .1
    code=path.read_text();needle='p1=h+d1; p2=p1+d2; F=diff(p1,d2); rows.append';assert code.count(needle)==1
    code=code.replace(needle,'p1=h+d1; p2=p1+d2; F=diff(p1,d2); checkpoint(t,p2); rows.append')
    rows=[];dk=F(6,m)
    def checkpoint(t,p2):
        if abs(t-2.4)<1e-9:
            for sub in (8,16,32):
                y,n=endpoint(p2,dk,sub);rows.append(dict(subdivision_per_half=sub,symmetry_classes=n,endpoint_upper=str(y),endpoint_upper_decimal=float(y),passes_reconstruction_only=y<=F(1031,5000)));print(rows[-1],flush=True)
    ns={'__name__':'exit64_import','checkpoint':checkpoint};exec(compile(code,str(path),'exec'),ns);ns['run'](m,float(dk),dt)
    out=dict(status='rational chi^-1 upper for continuous tent reconstruction of binary64 endpoint only',N=2*m+1,dk=str(dk),rows=rows)
    Path(__file__).with_name(f'exit67_endpoint_{m}.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
