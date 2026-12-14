"""One initial state with nonempty pressure cuts. Check the complementary
velocity identity by differentiating phi*p_high in Fourier space."""
from atom10 import np, inv, ft, initial, dot, grid, window, center, layer
from pathlib import Path
import json

def check(M):
    k,q,qi,_=grid(M)
    a=initial(M)
    u=inv(a)
    grad=np.array([inv(1j*a*k[i])for i in range(3)])
    ph=ft(np.einsum('ij...,ji...->...',grad,grad))*qi
    ph[0,0,0]=0
    p=inv(ph)
    s=np.sqrt(dot(u,u))
    xi=u/np.maximum(s,1.e-100)
    g=np.einsum('ij...,i...,j...->...',grad,xi,xi)
    del grad,a,xi
    phi=window(M,center())[0]
    U=.5
    U0=.25
    L=U0**2*(U/U0)**(5/3)
    H=U0**2*(U/U0)**3
    _,c,w=layer(s,U)
    low=np.clip(p,-L,L)
    high=(p-low)*np.clip((abs(p)-H)/H,0.,1.)
    mid=p-low-high
    direct=phi*w*g
    F=ft(phi*high)
    complement=sum(((1-c)*u[i]*inv(1j*k[i]*F)).mean()for i in range(3))
    signed=[(z*direct).mean() for z in [low,mid,high,p]]
    assert abs(sum(signed[:3])-signed[3])<1.e-15
    assert min(abs(z) for z in signed)>1.e-8
    return dict(M=M,U=U,U0=U0,L=L,H=H,low=signed[0],middle=signed[1],
                high=signed[2],full=signed[3],complement=complement,
                relative_gap=abs(signed[2]-complement)/abs(signed[2]),
                active_fraction=np.mean((w>0)&(abs(p)>H)))

if __name__=='__main__':
    rows=[check(m) for m in [48,72,96,128]]
    print(rows)
    Path('high10.json').write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
