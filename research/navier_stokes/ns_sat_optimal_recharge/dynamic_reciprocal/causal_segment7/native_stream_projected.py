"""Single pressure evaluation signed replay ledger; full pressure support, global projected energy production."""
import json,sys,hashlib
from pathlib import Path
import numpy as np
import native_signed_W_dynamics as W
import nemesis_axial_native_pressure_transition as A

def fast_row(g,u,x,t,loss,E0,dt,steps):
    k,v,K=W.load_modes(u);pk,pv,M,leak=W.pressure_full(k,v,K)
    ep=[]
    for pos in x:
        ve=W.evaluator(k,v,pos);pe=W.evaluator(pk,pv,pos);a=W.endpoint(ve,pe)
        a.update(gp=np.array([pe((j,)) for j in range(3)]),lap=ve(lap=True))
        ep.append(a)
    U,V=ep;d=lambda key:U[key]-V[key];T=d("G");DT=d("dG");DD=d("ddG");LT=d("LG");DLT=d("dLG")
    dp=-d("dK");df=d("DF");J=d("J")
    dot=lambda a,b:float(np.sum(a*b))
    Gamma=.5*dot(T,T);Wv=A.NU/2*dot(DT,DT);Vd=A.NU*dot(T,LT)
    p=-dot(T,d("K"));deform=-dot(T,U["G"]@U["G"]-V["G"]@V["G"])
    WD=A.NU*dot(DT,df);WP=A.NU*dot(DT,dp);WC=-A.NU*dot(DT,J);WL=-A.NU**2*dot(DD,DD);WF=A.NU**2*(dot(DD,DD)+dot(DT,DLT))
    dw=A.NU*dot(DT,df+dp-J+A.NU*DLT)
    assert abs(dw-WD-WP-WC-WL-WF)<1e-8*max(1.,abs(dw))
    ds=d("U");rho=np.linalg.norm(x[0]-x[1]);n=(x[0]-x[1])/rho;q=n@ds;perp=ds-q*n;b=-q/rho
    Kmat=.25*np.eye(3)+3*np.outer(n,n);hh=A.hval(U["U"])-A.hval(V["U"]);B=hh@Kmat@ds;S=B/rho**3
    def force(a,c):return ((A.dh(U["U"])@a-A.dh(V["U"])@c)@Kmat@ds+hh@Kmat@(a-c))/rho**3
    cp=force(-U["gp"],-V["gp"]);cv=force(A.NU*U["lap"],A.NU*V["lap"]);ca=3*hh@(np.outer(perp,n)+np.outer(n,perp))@ds/rho**4;cr=3*b*S
    E,Z,A2=g.energy(u);N=g.nl(u);P=A.realdot(g.k2*u,N)
    native=g.mask*(N-A.NU*g.k2*u);del N
    nk,nv,nK=W.load_modes(native);del native
    vel_native=[];grad_native=[];dgrad_native=[]
    for pos,e in zip(x,ep):
        ne=W.evaluator(nk,nv,pos);U0=e['U'];G0=e['G']
        vel_native.append(ne()+G0@U0)
        grad_native.append(np.column_stack([ne((j,)) for j in range(3)])+np.einsum('l,lij->ij',U0,e['dG']))
        dgrad_native.append(np.stack([np.column_stack([ne((i,j)) for j in range(3)]) for i in range(3)])+np.einsum('l,lijk->ijk',U0,e['ddG']))
    # ddG has shape (l,i,velocity-component,gradient-column); contract only l.
    NG=dot(T,grad_native[0]-grad_native[1]);NW=A.NU*dot(DT,dgrad_native[0]-dgrad_native[1]);NS=force(*vel_native)+cr+ca
    out=dict(t=t,n=int(g.n),dt=dt,steps=steps,E=E,Z=Z,A2=A2,P=P,H=P-A.NU*A2,D=A.NU*A2,loss=loss,energy_error=E-E0+loss,tail=g.tail(u),Gamma=Gamma,grad_rate=p+deform+Vd,pressure=p,self=deform,visc_direct=Vd,grad_loss=2*Wv,grad_diffusion=Vd+2*Wv,W=Wv,D2W=dw,Wdeformation=WD,Wpressure=WP,Wcommutator=WC,Wdissipation=WL,Wdiffusion=WF,Scrit=S,crit_pressure=cp,crit_visc=cv,crit_ang=ca,radial=cr,crit_rate=cp+cv+ca+cr,rho=rho,b=b,hash=hashlib.sha256(u.tobytes()).hexdigest(),pairSha=hashlib.sha256(x.tobytes()).hexdigest(),padding=M,pressure_outside_support_roundoff=leak,grad_rate_native=NG,D2W_native=NW,crit_rate_native=NS,grad_full_minus_native=p+deform+Vd-NG,W_full_minus_native=dw-NW,crit_full_minus_native=cp+cv+ca+cr-NS)
    return A.portable_floats(out)
def stream_fast(out,g,u,x,t,loss,E0,dt,steps):
    row=fast_row(g,u,x,t,loss,E0,dt,steps)
    with (out/"dense_native_signed_steps.jsonl").open("a") as f:f.write(json.dumps(row)+"\n")
    if steps%50==0:print("DENSE_FAST_PROGRESS",steps,t,flush=True)
def main():
    file=Path(sys.argv[1]);z=np.load(file);u=z["u"];x=z["x"];g=A.Grid(int(z["n"]),2)
    a=fast_row(g,u,x,float(z["t"]),float(z["loss"]),float(z["E0"]),float(z["dt"]),int(z["steps"]))
    b=A.portable_floats(A.diag(g,u,x,float(z["t"]),float(z["loss"]),float(z["E0"]),float(z["dt"]),False))
    keys=["E","Z","A2","P","H","D","Gamma","grad_rate","pressure","self","visc_direct","grad_loss","grad_diffusion","Scrit","crit_pressure","crit_visc","crit_ang","radial","crit_rate","rho","b","grad_rate_native","crit_rate_native"]
    errs={k:abs(a[k]-b[k])/max(1.,abs(b[k])) for k in keys}
    assert max(errs.values())<1.e-7,errs
    print("FAST_NATIVE_LEDGER_COMPARE",json.dumps(dict(row=a,scaled_errors=errs)),flush=True)
if __name__=="__main__":main()
