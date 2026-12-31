"""Chronological triangle split, distinct from exchanging slots of a symmetric form."""
from fresh import Frozen, Box,large,Path,sys,np,fft,axes
import json

def split(w,dt,end=3.75):
    name,k,m,nu,eps,beta,phase,_,_,_,_,shift,depth=large[3]
    box=Box(k,m,nu,shift,depth)
    u=box.initial(eps,beta,phase,True)
    terminal=np.load(w/f'{name}_{int(round(end/.025))}.npy')
    a=Frozen(box,terminal)
    assert a.q0<2 and a.q0>1 and a.modes.max()==32
    # Pressure q=2,4 discards remote pairs with max dyadic edge >=16,32.
    # All other retained outputs see the full current donor union.
    weights=[]
    for q in np.unique(a.q):
        if q<=a.q0:continue
        allowed=[j for j in np.unique(a.modes) if not (j>=8*q and q**5<=8*a.mu*j*j)]
        weights.append((q,max(allowed)))
    kernels={}
    for mm in set(m for q,m in weights):
        mask=np.isin(a.q,[q for q,m in weights if mm==m])
        kernels[mm]=fft.irfftn(a.dual*mask,s=a.shape,axes=axes,norm='forward')
    def form(x,y):
        G,H=a.grad(x),a.grad(y)
        S=(G+G.swapaxes(0,1))/2
        T=(H+H.swapaxes(0,1))/2
        stress=np.einsum('ij...,jk...->ik...',S,T)
        raw=np.sum(np.mean(stress*(a.nn-np.mean(a.nn,axis=axes,keepdims=True)),axis=axes))
        p=0.
        for edge,phi in kernels.items():
            cut=a.modes<=edge
            g,h=(G,H) if cut.all() else (a.grad(x*cut),a.grad(y*cut))
            p+=np.mean(phi*np.einsum('ij...,ji...->...',g,h))
        return raw+p
    count=round(end/dt)
    acc=np.zeros((2,)+u.shape,complex)
    direct,reverse=0.,0.
    for i in range(count+1):
        F=box.N(u)
        def dn(g):return (box.N(u+g)-box.N(u-g))/2
        v=end-i*dt
        src=np.stack([dn(F),nu*(box.L*F-dn(box.L*u))])
        step=(dt/2 if i in (0,count) else dt)*v*np.exp(-nu*box.L*v)*src*a.mask
        # The two equal-time half weights reconstruct the diagonal once.
        direct+=form(step[0],acc[1]+step[1]/2)
        reverse+=form(step[1],acc[0]+step[0]/2)
        acc+=step
        if i<count:u=box.step(u,F-nu*box.L*u,dt)
    total=(a.pair(acc.sum(axis=0))-a.pair(acc[0])-a.pair(acc[1]))[:2].sum()/2
    assert abs(direct+reverse-total)<1.e-10
    return dict(dt=dt,t=end,N_late=direct,nu_late=reverse,one_slot=total,
                two_slots=2*(direct+reverse),error=direct+reverse-total,
                terminal_diff=float(np.max(abs(u-terminal))))
if __name__=='__main__':
    d=split(Path(sys.argv[1]),float(sys.argv[2]))
    Path('order_'+sys.argv[2]+'.json').write_text(json.dumps(d,indent=2)+'\n')
    print(d)
