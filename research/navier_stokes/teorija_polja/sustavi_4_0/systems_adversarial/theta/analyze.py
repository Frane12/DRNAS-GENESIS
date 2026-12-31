"""Signed quadrature on completed first hits. This experiment has just one
initial dip. Reject any other interpolated topology instead of skipping returns."""
from evolve import cases,nu,cuts
import numpy as np
from scipy.interpolate import CubicHermiteSpline,CubicSpline
from numpy.polynomial.legendre import leggauss
import json
from pathlib import Path

def read(path):return np.genfromtxt(path+'.csv',names=True,delimiter=',')
def analyze(tag):
    data=read(tag)
    t=data['t']
    h=t[1]
    z=CubicHermiteSpline(t,data['Z'],data['Y'])
    z0=z(0.)
    roots=lambda p,y=0:p.solve(y,extrapolate=False)
    dips=roots(z.derivative())
    assert len(dips)==1 and z.derivative()(0)<0 and z.derivative()(t[-1])>0
    back=roots(z,z0)[-1]
    hits=[0.]+[roots(z,z0*2**j)[0] for j in range(1,4)]
    assert z(t[-1])<16*z0 and 0<dips[0]<back<hits[1]
    def R(x):return np.where(x<back,z0,z(x))
    F={q:CubicSpline(t,data[q]) for q in data.dtype.names}
    x,w=leggauss(12)
    def integ(f,l,r):
        edges=np.unique(np.clip(np.r_[t,l,r,back,dips],l,r))
        mid=.5*(edges[1:]+edges[:-1])
        half=.5*np.diff(edges)
        nodes=mid[:,None]+half[:,None]*x
        return float(np.sum(half[:,None]*w*f(nodes)))
    def parts(f,l,r):
        return [integ(f,l,r),integ(lambda x:np.minimum(f(x),0),l,r)]
    def maximum(a):return float(abs(a).max())
    jp=sum(data[q] for q in ['W2','pressure','transport','heat'])
    direct=data['a0']+data['c0']+data['e0']-data['dp0']
    checks=dict(Yp=maximum(direct-data['Yp']),Jp=maximum(jp-data['Yp']-2*data['Dp']),
          div=maximum(data['div']),tail=maximum(data['tail']),unresolved=maximum(data['residual']),
          energy=float(data['E'][-1]-data['E'][0]+2*nu*integ(z,0,t[-1])),
          Z=float(data['Z'][-1]-z0-integ(F['Y'],0,t[-1])),
          secant=maximum((data['Y'][2:]-data['Y'][:-2])/(2*h)-data['Yp'][1:-1]))
    assert checks['Yp']<1e-10 and checks['div']<1e-10 and np.max(np.diff(data['E']))<0
    blocks=[]
    for j,(l,r) in enumerate(zip(hits,hits[1:])):
        level=z0*2**j
        m=integ(z,max(back,l),r)
        row=dict(j=j,t=r,m=m,lower=2*np.log(2)**2/m,E=F['E'](r).item(),cuts=[])
        for i,K in enumerate(cuts):
            g=lambda q:F[q+str(i)]
            diff=lambda x:g('a')(x)+g('c')(x)+g('e')(x)
            Q=lambda x:g('p')(x)-g('diss')(x)
            qp=lambda x:(diff(x)-g('dp')(x))/np.maximum(level,R(x))**2
            theta=parts(qp,0,r)
            ibp=Q(r)/(2*level)**2-Q(0)/level**2+2*integ(lambda x:Q(x)*z.derivative()(x)/z(x)**3,max(l,back),r)
            row['cuts'].append(dict(K=K,S=integ(Q,l,r)/level,theta=theta,ibp_error=theta[0]-ibp,
                J=parts(lambda x:(diff(x)+g('dp')(x))/R(x)**2,l,r),
                Q=parts(Q,l,r),mixed=parts(g('mix'),l,r),flux=parts(g('flux'),l,r)))
        blocks.append(row)
    whole={q:parts(F[q],0,t[-1]) for q in ['W2','pressure','transport','heat','Y','Yp','flux1','flux3']}
    return dict(checks=checks,dip=dips[0],back=back,Zmin=z(dips[0]).item(),blocks=blocks,
                whole=whole,flatness=[float(data['flatness'][i]) for i in [0,-1]],
                flux3_roots=roots(F['flux3']).tolist())

def phases(tag,suffix):
    d=read(tag)
    f=read(tag+'_'+suffix)
    assert np.array_equal(d['t'],f['t'])
    integ=lambda x:np.trapezoid(x,x=d['t'])
    out=[]
    for i,k in enumerate([0,1,1,2]):
        sub=lambda key:f[key+str(i)]
        amp=integ(sub('amp'))
        p=d['p'+str(k)]
        out.append(dict(tau=sub('normI')[0]/amp,xi=integ(sub('p'))/amp,
              signed=integ(sub('p')),negative=integ(sub('neg')),
              error=integ(abs(sub('p')-p)),P=integ(p),angular=integ(sub('angular')),
              heat=integ(sub('heat')),net_source=integ(sub('dp')-sub('heat'))))
    return out

if __name__=='__main__':
    runs={}
    for tag in cases:
        if not Path(tag+'.csv').exists():continue
        r=runs[tag]=analyze(tag)
        for suffix in ['0.0005','0.0002','5e-05']:
            if Path(tag+'_'+suffix+'.csv').exists():r[suffix]=phases(tag,suffix)
        print(tag,r['checks'])
        for b in r['blocks']:
            print(b['j'],b['t'],b['lower'],[(round(c['S'],8),round(c['theta'][0],6),round(c['ibp_error'],8)) for c in b['cuts']])
    Path('summary.json').write_text(json.dumps(runs,indent=2,allow_nan=False)+'\n')
