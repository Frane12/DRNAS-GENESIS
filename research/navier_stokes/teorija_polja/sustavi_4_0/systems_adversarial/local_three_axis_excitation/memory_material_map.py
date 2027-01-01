import os
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np
from scipy import fft,integrate
import argparse,json,time

def run(N,dt,T,case,nu=.02,sample=.01):
    n=np.rint(fft.fftfreq(N)*N).astype(int); k=np.array(np.meshgrid(n,n,n,indexing='ij')); k2=np.sum(k*k,axis=0); inv=np.zeros_like(k2,dtype=float); inv[k2>0]=1/k2[k2>0]; K=(N-1)//3; mask=np.max(abs(k),axis=0)<=K
    def I(a): return fft.ifftn(a,axes=(-3,-2,-1),workers=2).real*N**3
    def F(a): return fft.fftn(a,axes=(-3,-2,-1),workers=2)/N**3
    def proj(a): return (a-k*(np.sum(k*a,axis=0)*inv))*mask
    ref=96; x=np.array(np.meshgrid(*([np.arange(ref)*2*np.pi/ref-np.pi]*3),indexing='ij'))
    def loc(center): return (x-np.array(center)[:,None,None,None]+np.pi)%(2*np.pi)-np.pi
    def bump(r,L):
        q=np.sum(r*r,axis=0)/L**2;return np.exp(-q/np.maximum(1-q,1e-14))*(q<1)
    def impulse(c,width,axis):
        r=loc(c);q=np.sum((r/np.array(width)[:,None,None,None])**2,axis=0);return np.array(axis)[:,None,None,None]*np.exp(-q/2)*bump(r,2.95)
    if case=='pulse': V=impulse([.16,-.17,.23],[.62,.76,.83],[1.,.4,-.6])
    elif case=='linear_smooth':
        r=loc([.11,-.19,.25]); A=np.array([[-.7,-.6,.25],[.6,-.3,-.4],[.16,.5,1.]]);rs=np.sin(r);ar=np.einsum('ij,jxyz->ixyz',A,rs);V=-np.cross(rs,ar,axis=0)/3*np.exp(np.sum(np.cos(r)-1,axis=0)/.9**2)
    elif case=='irregular': V=impulse([-.55,.1,.24],[.65,.91,.72],[1,.2,-.4])+ .81*impulse([.44,.5,-.32],[.78,.6,.85],[-.3,1,.6])-.92*impulse([.28,-.72,.45],[.8,.67,.95],[.42,.3,1.])
    else: raise ValueError(case)
    rk1=np.rint(fft.fftfreq(ref)*ref).astype(int);rk=np.array(np.meshgrid(rk1,rk1,rk1,indexing='ij'));VH=fft.fftn(V,axes=(-3,-2,-1),workers=2)/ref**3;UH=1j*np.cross(rk,VH,axis=0);WH=1j*np.cross(rk,UH,axis=0);WH*=np.max(abs(rk),axis=0)<=31;WR=fft.ifftn(WH,axes=(-3,-2,-1),workers=2).real*ref**3;scale=5/np.sqrt(np.sum(WR**2,axis=0)).max();ix=n%ref;u=proj(1j*np.cross(k,VH[:,ix[:,None,None],ix[None,:,None],ix[None,None,:]],axis=0))*scale
    del x,V,VH,UH,WH,WR,rk
    def rhs(u):
        v=I(u);w=I(1j*np.cross(k,u,axis=0));return proj(F(np.cross(v,w,axis=0)))-nu*k2*u
    PN=fft.next_fast_len(4*K+1);pn=np.rint(fft.fftfreq(PN)*PN).astype(int);pk=np.array(np.meshgrid(pn,pn,pn,indexing='ij'));pk2=np.sum(pk*pk,axis=0);pinv=np.zeros_like(pk2,dtype=float);pinv[pk2>0]=1/pk2[pk2>0];pkf=pk.reshape(3,-1)
    ox=np.where(abs(n)<=K)[0];px=n[ox]%PN; active=mask.ravel();kv=k.reshape(3,-1)[:,active]; kq=np.sum(kv*kv,axis=0)
    def coeff(a):return a.reshape(3,-1)[:,active]
    def up(a):
        r=np.zeros(a.shape[:-3]+(PN,PN,PN),complex);r[...,px[:,None,None],px[None,:,None],px[None,None,:]]=a[...,ox[:,None,None],ox[None,:,None],ox[None,None,:]];return r
    def pI(a):return fft.ifftn(a,axes=(-3,-2,-1),workers=2).real*PN**3
    def pF(a):return fft.fftn(a,axes=(-3,-2,-1),workers=2)/PN**3
    def phat(u):
        v=pI(up(u));p=np.zeros((PN,PN,PN),complex)
        for i in range(3):
            for j in range(i,3):p-=pF(v[i]*v[j])*pk[i]*pk[j]*pinv*(1 if i==j else 2)
        return p.ravel()
    center=np.array(json.load(open(f'local_three_axis_excitation/fixed_{case}48.json'))['rows'][0]['x']);points=center+np.concatenate([np.zeros((1,3)),.35*np.eye(3),-.35*np.eye(3)],axis=0)
    # Seven true labels: center, +x,+y,+z,−x,−y,−z. They are never reset.
    def particle(u,points,J):
        U=coeff(u);ph=np.exp(1j*(kv.T@points.T));v=(U@ph).real.T;A=np.stack([(U*(1j*kv[i])@ph).real.T for i in range(3)],axis=-1);return v,A@J
    def calc(u,points):
        U=coeff(u);W=1j*np.cross(kv,U,axis=0);DU=coeff(rhs(u));DW=1j*np.cross(kv,DU,axis=0)
        ph=np.exp(1j*(kv.T@points.T)); pf=np.exp(1j*(pkf.T@points.T)); p=phat(u)
        def ev(a):return (a@ph).real.T
        def grad(a):return np.stack([ev(a*(1j*kv[i])) for i in range(3)],axis=-1)
        v=ev(U);w=ev(W);A=grad(U);S=(A+A.transpose(0,2,1))/2;gW=grad(W);lw=ev(-kq*W);lu=ev(-kq*U);lapA=grad(-kq*U);lapS=(lapA+lapA.transpose(0,2,1))/2
        gp=np.stack([((1j*pkf[i]*p)@pf).real for i in range(3)],axis=-1);Hp=np.stack([np.stack([((-pkf[i]*pkf[j]*p)@pf).real for j in range(3)],axis=-1) for i in range(3)],axis=-2)
        def mv(a,b):return np.einsum('pij,pj->pi',a,b)
        F=mv(S,w);du_pressure=-gp;du_visc=nu*lu;w_visc=nu*lw;F_pressure=-mv(Hp,w);F_visc=nu*(mv(lapS,w)+mv(S,lw))
        Dtu_actual=ev(DU)+mv(A,v);Dtw_actual=ev(DW)+mv(gW,v);Dta=grad(DU)+sum(v[:,i,None,None]*grad(1j*kv[i]*U) for i in range(3));Dts=(Dta+Dta.transpose(0,2,1))/2;DtF_actual=mv(Dts,w)+mv(S,Dtw_actual)
        return dict(x=points.copy(),u=v,w=w,F=F,du_pressure=du_pressure,du_visc=du_visc,w_visc=w_visc,F_pressure=F_pressure,F_visc=F_visc,Dtu_actual=Dtu_actual,Dtw_actual=Dtw_actual,DtF_actual=DtF_actual,
          Htrace_res=np.trace(Hp,axis1=-2,axis2=-1)+np.trace(A@A,axis1=-2,axis2=-1),S=S,H=Hp,A=A,lapA=lapA)
    rows=[];steps=round(T/dt);stride=round(sample/dt);J=np.repeat(np.eye(3)[None],len(points),axis=0)
    for i in range(steps+1):
        if i%stride==0 or i==steps:
            row=calc(u,points);row['t']=i*dt;row['J']=J.copy();row['J_force_pressure']=-row['H']@J;row['J_force_visc']=nu*row['lapA']@J;row['pulled_visc']=np.linalg.solve(J,row['w_visc'][...,None])[...,0];rows.append(row);print(case,N,round(i*dt,4),np.max(np.linalg.norm(row['F_pressure']+row['F_visc']-row['DtF_actual'],axis=-1)),flush=True)
        if i==steps:break
        a=rhs(u);va,ja=particle(u,points,J);ua=u+.5*dt*a;pa=points+.5*dt*va;Ja=J+.5*dt*ja;b=rhs(ua);vb,jb=particle(ua,pa,Ja);ub=u+.5*dt*b;pb=points+.5*dt*vb;Jb=J+.5*dt*jb;c=rhs(ub);vc,jc=particle(ub,pb,Jb);uc=u+dt*c;pc=points+dt*vc;Jc=J+dt*jc;d=rhs(uc);vd,jd=particle(uc,pc,Jc);u+=dt/6*(a+2*b+2*c+d);points+=dt/6*(va+2*vb+2*vc+vd);J+=dt/6*(ja+2*jb+2*jc+jd)
    t=np.array([r['t'] for r in rows]);stack={k:np.stack([r[k] for r in rows]) for k in rows[0] if k!='t'}
    def reconstruct(stride):
        idx=np.arange(0,len(t),stride);tt=t[idx];out=[]
        for j in range(1,len(idx)):
            ids=idx[:j+1];ts=t[ids];a=ts[-1];delta=a-ts[0];kernel=(a-ts)[:,None,None]
            def integ(name,weighted=False):return integrate.simpson(stack[name][ids]*((a-ts).reshape((-1,)+(1,)*(stack[name].ndim-1)) if weighted else 1),x=ts,axis=0)
            pred=dict(x=stack['x'][0]+delta*stack['u'][0]+integ('du_pressure',True)+integ('du_visc',True),u=stack['u'][0]+integ('du_pressure')+integ('du_visc'),w=stack['w'][0]+delta*stack['F'][0]+integ('w_visc')+integ('F_pressure',True)+integ('F_visc',True),F=stack['F'][0]+integ('F_pressure')+integ('F_visc'))
            J_pred=stack['J'][0]+delta*stack['A'][0]+integ('J_force_pressure',True)+integ('J_force_visc',True);J_error=np.max(np.linalg.norm(J_pred-stack['J'][ids[-1]],axis=(1,2)));material_inherited=np.einsum('pij,pj->pi',stack['J'][ids[-1]],stack['w'][0]);material_visc=np.einsum('pij,pj->pi',stack['J'][ids[-1]],integ('pulled_visc'));material_error=np.max(np.linalg.norm(material_inherited+material_visc-stack['w'][ids[-1]],axis=-1));out.append(dict(t=a,J_pred=J_pred,J_error=float(J_error),J_pressure_memory=integ('J_force_pressure',True),J_visc_memory=integ('J_force_visc',True),material_inherited=material_inherited,material_visc=material_visc,material_error=float(material_error),pred=pred,max_axis_error={k:np.max(abs(v-stack[k][ids[-1]]),axis=0) for k,v in pred.items()},max_vector_error={k:np.max(np.linalg.norm(v-stack[k][ids[-1]],axis=-1)) for k,v in pred.items()},w_channels=dict(initial=stack['w'][0],inherited=delta*stack['F'][0],direct_visc=integ('w_visc'),pressure_memory=integ('F_pressure',True),visc_memory=integ('F_visc',True))))
        return out
    return dict(case=case,N=N,PN=PN,K=K,dt=dt,sample=sample,T=T,rows=rows,reconstruction_dense=reconstruct(1),reconstruction_half=reconstruct(2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--N',type=int,required=True);p.add_argument('--dt',type=float,required=True);p.add_argument('--T',type=float,default=.2);p.add_argument('--sample',type=float,default=.01);p.add_argument('--case',required=True);p.add_argument('--out',required=True);a=p.parse_args();json.dump(run(a.N,a.dt,a.T,a.case,sample=a.sample),open(a.out,'w'),default=lambda o:o.tolist() if isinstance(o,np.ndarray) else float(o),separators=(',',':'))
