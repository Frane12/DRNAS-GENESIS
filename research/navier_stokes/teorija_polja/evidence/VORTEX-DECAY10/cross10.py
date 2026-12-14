"""Finer time sampling near changes in the internal pressure work.
Compare against global spectral energy flux on the same states."""
import sys,csv
import numpy as np
from atom10 import Sample,grid,initial,ft,vec,dot,inv
def check(n,M,dt):
    k,q,qi,m=grid(n)
    mask=3*m<n
    a=-initial(n)
    assert np.max(abs(a*(~mask)))==0
    nu=.05
    def rhs(x):
        b=ft(vec(inv(x),inv(1j*vec(k,x))))
        return (b-k*dot(k,b)*qi)*mask-nu*q*x
    samp=Sample(n,M)
    rows=[]
    for j in range(round(.3/dt)+1):
        p=rhs(a)
        t=j*dt
        if j%round(.015/dt)==0 or (.051-1.e-10<=t<=.063+1.e-10) or (.225-1.e-10<=t<=.24+1.e-10):
            layer=samp.read(t,a,p,nu)['layers']
            row=dict(n=n,M=M,dt=dt,t=t,P1=layer['2']['pressure_work'],P15=layer['3']['pressure_work'])
            power=dot(np.conj(a),p+nu*q*a).real
            assert abs(power.sum())<1.e-13
            for cut in [2,3,4,5,6]:
                row['flux_above_'+str(cut)]=power[q>cut**2].sum()
            rows.append(row)
        if j==round(.3/dt):break
        b=rhs(a+.5*dt*p);c=rhs(a+.5*dt*b);d=rhs(a+dt*c)
        a+=dt/6*(p+2*b+2*c+d)
    with open(f'cross10-{n}-{M}.csv','w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    for k in ['P1','P15']+[f'flux_above_{i}' for i in [2,3,4,5,6]]:
        print(n,M,k,[(x['t'],y['t'],x[k],y[k])for x,y in zip(rows,rows[1:])if x[k]*y[k]<0])
if __name__=='__main__':check(int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]))
