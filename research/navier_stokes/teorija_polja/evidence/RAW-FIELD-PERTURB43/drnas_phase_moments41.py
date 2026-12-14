import json, numpy as np
from drnas_threshold_audit import Flow

def audit(f,u):
    a=f.a; nu=f.nu; m=f.dot(u,u); rho=f.dot(u,a*u)/m; B=a-rho
    R=B*u; W=f.dot(R,R)/m; M3=f.dot(R,B*R)/m
    N=f.force(u); Ng=N*f.mask; rhs=Ng-nu*a*u
    P=f.dot(a*u,N); D=nu*m*W; F=P-D
    def DN(h):
        return f.proj(f.fft(f.cross(f.phys(h),f.phys(f.curl(u)))+f.cross(f.phys(u),f.phys(f.curl(h)))))
    def DP(h): return f.dot(a*h,N)+f.dot(a*u,DN(h))
    grad=np.array([[f.phys(1j*f.k[j]*u[i]) for j in range(3)] for i in range(3)])
    S=(grad+grad.swapaxes(0,1))/2; S2=np.einsum('ijxyz,jkxyz->ikxyz',S,S)
    G=4*f.proj(sum(1j*f.k[j]*f.fft(S2[:,j]) for j in range(3)))
    g=np.sum((np.conj(G)*1j*u).real,axis=0); theta=np.sign(g)
    idx=(-np.arange(f.n))%f.n; opp=theta[np.ix_(idx,idx,idx)]; theta=(theta-opp)/2
    h=1j*theta*u; p_s=DP(h); comm=f.dot(a*u,DN(h)-1j*theta*N)
    def measures(v):
        mv=f.dot(v,v); rv=f.dot(v,a*v)/mv; wv=f.dot((a-rv)*v,(a-rv)*v)/mv
        pv=f.dot(a*v,f.force(v)); dv=nu*mv*wv
        return np.array([mv,rv,wv,pv,pv-dv])
    def phase(s): return np.exp(1j*s*theta)*u
    def heat(s):
        v=np.exp(-s*a)*u; return v*np.sqrt(m/f.dot(v,v))
    eps=1e-5; phase_fd=(measures(phase(eps))-measures(phase(-eps)))/(2*eps)
    heat_fd=(measures(heat(eps))-measures(heat(-eps)))/(2*eps)
    time_fd=(measures(u+eps*rhs)-measures(u-eps*rhs))/(2*eps)
    wp=2*f.dot(B*R,Ng)/m-2*nu*M3
    dvisc=-2*nu**2*f.dot(R,a*R)
    dp=DP(rhs); dd=2*nu*f.dot(B*R,Ng)+dvisc
    vals=[measures(phase(s)).tolist() for s in [-.1,0,.1]]
    return dict(m=m,rho=rho,W=W,M3=M3,P=P,D=D,F=F,phase_slope=p_s,gradient_slope=float(np.sum(theta*g)),commutator_defect=abs(comm-p_s),phase_fd_defect=abs(phase_fd[3]-p_s),phase_invariance=max(abs(np.array(vals)[:,:3]-np.array(vals)[1,:3]).ravel()),F_minus=vals[0][4],F_plus=vals[2][4],heat_rho_defect=abs(heat_fd[1]+2*W),heat_W_defect=abs(heat_fd[2]+2*M3),heat_F_defect=abs(heat_fd[4]-(-DP(R)+2*nu*m*M3)),Wdot=wp,Wdot_defect=abs(time_fd[2]-wp),Fdot=dp-dd,Fdot_defect=abs(time_fd[4]-(dp-dd)),tail=float(np.sqrt(f.dot(N-Ng,N-Ng))))

def main():
    out=[]
    for seed,nu in [(141241,.02),(141242,.005),(141243,.005)]:
        for n,K in [(24,5),(32,7)]:
            f=Flow(n,K,nu);u=f.initial(seed,amp=1.3)
            for i in range(13):
                if i in (0,12):
                    row=dict(seed=seed,nu=nu,n=n,K=K,t=i*.0025,**audit(f,u));out.append(row);print(json.dumps(row),flush=True)
                if i<12:u=f.step(u,.0025)
    with open('drnas_phase_moments41.json','w') as fp:json.dump(out,fp,indent=2)
if __name__=='__main__':main()
