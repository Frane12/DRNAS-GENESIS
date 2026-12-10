"""Energy clock: native affine checks and periodic DNS of R=2nu Z/(E A).
No continuum proof. All budgets use positive, unforced smooth prefixes."""
import argparse,json
def row(a,b=0,sense="<="): return {"a":a,"sense":sense,"b":b}
def proposal():
    # x = log-energy loss split over R >= 0.1 and R < 0.1;
    # y = integrated peak-vorticity clock over same subsets.
    p=[row({k:-1}) for k in ("xg","xb","yg","yb")]
    p += [row({"yg":1,"xg":-10}),row({"xb":10,"yb":-1}),row({"xg":1,"xb":1},1)]
    def node(i,a,b=0): return {"id":i,"after":{},"conclusion":row(a,b)}
    nodes=[node("good_clock",{"yg":1},10),
           node("conditional_total",{"yg":1,"xg":-10,"xb":-10}),
           node("energy_only_total",{"yg":1,"yb":1},10),
           node("bad_clock_control",{"yb":1,"xb":-10}),
           {"id":"pde_low_ratio","after":{"good_clock":"IMPLICATION_PROVED","energy_only_total":"IMPLICATION_REFUTED"},
            "question":"Ogradi integral A dt na skupu R<0.1 za jednu proizvoljnu R3 putanju iz cijelog u0. Prag 0.1 je dijagnosticki, nije univerzalna konstanta."}]
    # conditional_total is yg <= 10(xg+xb); no assertion on yb.
    return {"schema_version":"1.0","action":"execute","user_message":"DRNAS energetski sat i aktivni volumen","summary":"Razdvoji kontrolirane i slabo disipativne epizode.",
      "assumptions":["xg,xb su integrali R A dt, yg,yb integrali A dt; log(E(s)/E(t))<=1 u ovom normaliziranom primjeru.","Afina apstrakcija, ne PDE ostvarivost ni dokaz regularnosti."],
      "task":{"kind":"research_campaign","objective":"Provjeri uvjetne ograde i protuprimjere izostavljanju kontrole malog R.","premises":p,"obligations":nodes}}
def dns(n,nu,dt,pert):
    import numpy as np
    from scipy.fft import fftn,ifftn
    x=np.arange(n)*2*np.pi/n; X,Y,Z=np.meshgrid(x,x,x,indexing="ij")
    k=np.array(np.meshgrid(*([np.fft.fftfreq(n,1/n)]*3),indexing="ij")); k2=np.sum(k*k,axis=0); safe=np.where(k2==0,1,k2)
    mask=np.all(np.abs(k)<n/3,axis=0)
    def fft(a):return fftn(a,axes=(1,2,3),workers=2)
    def inv(q):return ifftn(q,axes=(1,2,3),workers=2).real
    def cross(a,b):return np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
    def curl(q):return 1j*cross(k,q)
    def proj(q):return (q-k*np.sum(k*q,axis=0)/safe)*mask
    u=np.array([-1.2*np.sin(Z),-4*np.sin(X),-4*np.sin(Y)-4*np.sin(X+Y)])
    if pert: u[0]+=.4*np.sin(2*Y+Z)
    q=proj(fft(u))
    def rhs(q):return proj(fft(cross(inv(q),inv(curl(q)))))-nu*k2*q
    def diag(q,t):
        u=inv(q); w=inv(curl(q)); mag=np.sqrt(np.sum(w*w,axis=0))
        E=.5*np.mean(np.sum(u*u,axis=0)); Z=.5*np.mean(mag**2); A=mag.max()
        V=2*Z/A**2; R=nu*A*V/E
        spec=np.sum(np.abs(curl(q))**2,axis=0)*k2
        tail=spec[np.sqrt(k2)>=n/4].sum()/spec.sum()
        return [t,E,Z,A,V,R,*[np.mean(mag>=th*A) for th in (.25,.5,.75)],tail]
    T=1.5; steps=round(T/dt); out=[diag(q,0)]
    for j in range(steps):
        a=rhs(q); b=rhs(q+dt*a/2); c=rhs(q+dt*b/2); d=rhs(q+dt*c)
        q=proj(q+dt*(a+2*b+2*c+d)/6);out.append(diag(q,(j+1)*dt))
    v=np.array(out); t,E,Z,A,V,R=v[:,:6].T
    integ=lambda a:float(np.trapezoid(a,t))
    np.savetxt("trace.csv",v,delimiter=",",header="t,E,Z,A,Veff,R,V25,V50,V75,Qtail",comments="")
    return {"n":n,"nu":nu,"dt":dt,"pert":pert,"R_min":float(R.min()),"R_max":float(R.max()),"t_R_min":float(t[R.argmin()]),"A_max":float(A.max()),"clock":integ(A),"clock_low_R":integ(A*(R<.1)),"log_loss":float(np.log(E[0]/E[-1])),"weighted_clock":integ(R*A),"energy_defect":abs(float(E[0]-E[-1])-integ(2*nu*Z)),"Qtail_max":float(v[:,-1].max()),"continuum_R3":"UNKNOWN"}
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--dns",action="store_true");p.add_argument("--n",type=int,default=32);p.add_argument("--nu",type=float,default=.04);p.add_argument("--dt",type=float,default=.005);p.add_argument("--pert",action="store_true");a=p.parse_args()
    print(json.dumps(dns(a.n,a.nu,a.dt,a.pert) if a.dns else proposal(),ensure_ascii=False,indent=2))
