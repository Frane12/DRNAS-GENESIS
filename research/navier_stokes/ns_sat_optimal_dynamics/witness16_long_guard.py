import numpy as np, scipy.fft as fft, json, sys, hashlib
from fractions import Fraction
from scipy.integrate import cumulative_trapezoid
KS=np.array([[1,0,1],[0,1,0],[1,0,0],[1,1,0],[2,0,1],[1,1,1],[2,1,1],[3,1,1],[-3,-2,-2],[4,2,2],[-4,-1,-1],[-2,0,0],[-5,-3,-3],[5,2,2],[-6,-3,-3],[-3,0,0]])
X=np.array([1,0,0,0,1,0,0,0,-367290,-367285,10000000,9996442,1,0,0,0,1,0,0,0,2008554,349,3516091,662,1002416,485,1905136,950,582643,-86,1211222,-166,-104659,20,65496,-13,-23351,31,-16916,20,-414,1,24,-1,-3186,1592,-90894,45410,-6634,1,380,0,-6292,2,-5589,1,56,1,-22,0,-123,41,-1013,338]).reshape(-1,4)
SCALE=1e-4; NU=SCALE*float(Fraction("18841412207680189542535966246937/16476229650126106926592807741200"))
def grids(n):
    k=np.fft.fftfreq(n,1/n).round().astype(int)
    z=np.arange(n//2+1)
    K=np.array(np.broadcast_arrays(k[:,None,None],k[None,:,None],z[None,None,:]))
    A=(K*K).sum(axis=0)
    W=np.ones_like(A);W[:,:,1:-1]=2
    return K,A,W
def cross(a,b):
    return np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
def project(v,k,a):
    return v-k*((v*k).sum(axis=0)/np.maximum(a,1))
def prod(u,k):
    n=u.shape[1];real=fft.irfftn(np.concatenate((u,1j*cross(k,u))),s=(n,n,n),axes=(1,2,3),norm='forward',workers=2)
    return fft.rfftn(cross(real[:3],real[3:]),axes=(1,2,3),norm='forward',workers=2)
def inner(u,v,W):
    return float(np.sum((u.conj()*v).real*W))
def initial(n):
    u=np.zeros((3,n,n,n//2+1),complex)
    for k,x in zip(KS,X):
        p=np.cross(k,[1,0,0])
        if not np.any(p):p=np.cross(k,[0,1,0])
        q=np.cross(k,p)
        v=((x[0]+1j*x[2])*p+(x[1]+1j*x[3])*q)/1000*SCALE
        if k[2]<0:k=-k;v=v.conj()
        u[:,k[0]%n,k[1]%n,k[2]]=v
        if k[2]==0:u[:,-k[0]%n,-k[1]%n,0]=v.conj()
    return u
def run(n,dt,end):
    k,a,W=grids(n);cut=(n-1)//3
    mask=(np.abs(k)<=cut).all(axis=0)
    def rhs(u):
        b=project(prod(u,k),k,a)*mask
        return b-NU*a*u
    # n_pad>4*cut, so all nonlinear frequencies from retained field are represented exactly.
    npad=4*cut+2;kp,ap,Wp=grids(npad)
    inds=np.r_[np.arange(cut+1),np.arange(-cut,0)]
    iz=np.arange(cut+1)
    def diag(t,u,eloss,j):
        up=np.zeros((3,npad,npad,npad//2+1),complex)
        up[np.ix_(np.arange(3),inds%npad,inds%npad,iz)]=u[np.ix_(np.arange(3),inds%n,inds%n,iz)]
        bp=project(prod(up,kp),kp,ap);bp[:,0,0,0]=0
        U=inner(up,up,Wp);Z=inner(up,ap*up,Wp);A=inner(ap*up,ap*up,Wp)
        B=inner(bp,bp,Wp);P=inner(ap*up,bp,Wp);D=NU*A;H=P-D;m=Z/U
        c=(ap-m)*up;L=inner(bp-2*NU*c,bp-2*NU*c,Wp)/(4*NU);delta=4*NU*L/B
        tail=np.abs(kp).max(axis=0)>=int(np.ceil(.8*cut));b_out=np.abs(kp).max(axis=0)>cut
        row=dict(t=t,E=U/2,Z=Z,A=A,B=B,P=P,D=D,H=H,m=m,r=A/(U*m*m)-1,L=L,delta=delta,J=j,E_loss=eloss,div=inner((kp*up).sum(axis=0),(kp*up).sum(axis=0),Wp)/Z,energy_defect=inner(up,bp,Wp),square_defect=H-(B/(4*NU)-NU*Z*Z/U-L),tail_E=inner(up,up*tail,Wp)/U,tail_Z=inner(up,ap*up*tail,Wp)/Z,tail_D=inner(ap*up,ap*up*tail,Wp)/A,B_out=inner(bp,bp*b_out,Wp)/B)
        return row
    u=initial(n);steps=round(end/dt);rows=[];j=eloss=0.
    # RK4 with stage quadrature of energy/J; exact retained P and D via RHS at each stage.
    def stage(u):
        w=rhs(u)
        Z=inner(u,a*u,W);H=inner(a*u,w,W)
        return w,NU*Z,max(H,0)**2/Z**3
    for i in range(steps+1):
        if i in (0,1,2) or i%(max(1,round(.2/dt)))==0 or i==steps:
            rows.append(diag(i*dt,u,eloss,j))
            if rows[-1]['tail_D']>1e-4 or rows[-1]['B_out']>1e-4:
                end=i*dt;break
        if i==steps:break
        q1,e1,j1=stage(u);q2,e2,j2=stage(u+.5*dt*q1);q3,e3,j3=stage(u+.5*dt*q2);q4,e4,j4=stage(u+dt*q3)
        u+=(dt/6)*(q1+2*q2+2*q3+q4);eloss+=(dt/6)*(e1+2*e2+2*e3+e4);j+=(dt/6)*(j1+2*j2+2*j3+j4)
    for row in rows:row["energy_balance_relative"]=(row["E"]+row["E_loss"]-rows[0]["E"])/rows[0]["E"]
    return dict(n=n,cut=cut,dt=dt,t_end=end,nu=NU,rows=rows)
if __name__=="__main__":
    print(json.dumps(run(int(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]))))
