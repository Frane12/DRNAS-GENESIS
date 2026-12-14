"""Material log-amplification budget. Keep the signs of both strain and viscosity."""
import sys,json
import numpy as np
from pathlib import Path
from scipy.integrate import simpson
from material04 import Fields,cross
def run(n,m,deg):
    F=Fields(n,m,deg)
    g=F.g
    groups=[]
    for start in [52,136]:
        f=np.load(f'trace-{n}-{m}-{deg}-{start}.npz')
        T=f['T'];r=f['R'];a=f['x0']
        assert r.min()>1
        data=np.zeros((*r.shape,4))
        for end,step in [(0,-1),(160,1)]:
            x=a.copy();u=F.grid(F.a[start])
            for i in range(start,end+step,step):
                v=F.a[i];w=-cross(g.k,v)
                sample=lambda v:F.sample(F.grid(v,odd=False),x)
                om=sample(w)
                rho=np.linalg.norm(om,axis=1)
                assert abs(rho-r[i]).max()<1e-8
                xi=om/rho[:,None]
                alpha=sum((xi*sample(-v*k)).sum(axis=1)*xi[:,j] for j,k in enumerate(g.k))
                visc=g.nu*(xi*sample(-g.x*w)).sum(axis=1)/rho
                data[i]=np.stack([np.maximum(alpha,0),np.maximum(-alpha,0),
                                  np.maximum(visc,0),np.maximum(-visc,0)],axis=1)
                if i==end:break
                x,u=F.advance(x,i,i+step,u)
        windows=[]
        for i,j in [(0,52),(52,100),(100,136),(52,136),(136,160)]:
            sel=slice(i,j+1)
            integ=simpson(data[sel],x=T[sel],axis=0)
            trap=np.trapezoid(data[sel],x=T[sel],axis=0)
            net=np.array([1.,-1.,1.,-1.])
            actual=np.log(r[j]/r[i])
            err=actual-integ@net
            mean=integ.mean(axis=0)
            s=dict(t0=float(T[i]),t1=float(T[j]),stretch_pos=mean[0],stretch_neg_abs=mean[1],
                   visc_pos=mean[2],visc_neg_abs=mean[3],stretch=mean[0]-mean[1],visc=mean[2]-mean[3],
                   measured_gain=float(actual.mean()),rise=int((actual>0).sum()),
                   pos_net_stretch=int((integ[:,0]>integ[:,1]).sum()),
                   abs_err_max=float(abs(err).max()),err_mean=float(err.mean()),
                   abs_quad_net_max=float(abs((trap-integ)@net).max()))
            windows.append(s)
            print(n,start,i,j,'alpha visc gain errmax',*(round(s[k],8) for k in ['stretch','visc','measured_gain','abs_err_max']),s['rise'],s['pos_net_stretch'],flush=True)
        groups.append(dict(start=float(T[start]),size=len(a),windows=windows))
    Path(f'work04-{n}.json').write_text(json.dumps(groups,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':run(*map(int,sys.argv[1:]))
