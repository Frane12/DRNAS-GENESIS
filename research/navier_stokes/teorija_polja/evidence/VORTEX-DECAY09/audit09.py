"""Crossings, balance tests and physical times for VORTEX-DECAY09."""
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicHermiteSpline,CubicSpline
from scipy.optimize import brentq
import json,csv
def openrun(n,nu,dt):
    data=json.loads(Path(f'flow09-{n}-{nu}-{dt}.json').read_text())
    rows=data['rows']
    t,e,y,x,p,edge,force,var=[np.array([v[k] for v in rows])for k in ['t','E','Y','X','P','Xedge','force','var']]
    assert np.all(np.diff(e)<0) and np.all(y>0)
    Y=CubicHermiteSpline(t,y,2*(p-nu*x))
    E=CubicHermiteSpline(t,e,-nu*y)
    j=1;tt=[0.]
    while (idx:=np.flatnonzero(y>=y[0]*2**j)).size:
        k=idx[0]
        tt.append(brentq(lambda z:Y(z)-2**j*y[0],t[k-1],t[k],xtol=1.e-14))
        j+=1
    R=2*e*x/y**2
    assert min(R)>1-1.e-12
    q=p/(nu*x)
    w=R*(q-1)
    rate=(nu*y/e)*w
    assert max(abs(rate-2*(p-nu*x)/y))<1.e-11
    a=(x**3/y)**.25
    eta=p/(a*y)
    assert max(abs(p)-np.sqrt(2*e*var*force))<1e-8
    kernels=CubicSpline(t,np.stack([rate,a,p/y,nu*x/y,nu*y,nu*y/e,nu*y*q/e],axis=1))
    out=[]
    for j,(s,z) in enumerate(zip(tt,tt[1:])):
        start=2**j*y[0]
        v=float(E(s));dE=v-float(E(z));r=(start*v)**.25/nu
        tau=np.log(v/(v-dE))
        logy,intr,prod,dis,loss,elog,qlog=map(float,kernels.integrate(s,z))
        out.append(dict(step=j+1,Y_start=start,t0=s,t1=z,dt=z-s,E_start=v,dE=dE,relative_loss=dE/v,
             R_start=r,cost=r*dE/v,intrinsic_duration=intr,mean_eta=prod/intr,mean_d=dis/intr,
             logE_loss=tau,gain_per_logE=np.log(2.)/tau,mean_q_logE=qlog/tau,
             logY_residual=abs(logy-np.log(2.)),energy_residual=abs(dE-loss),logE_residual=abs(tau-elog)))
    details=dict(n=data['n'],dt=dt,nu=nu,events=out,Y_end=y[-1],E_end=e[-1],max_Xedge=max(edge),
                 max_Xedge_to_last_cross=max(edge[t<=tt[-1]]),end=t[-1],minimum_R=min(R),
                 last_energy_fraction=1-float(E(tt[-1]))/e[0])
    return details,np.array([t,y,e,x,p,R,q,a,eta,edge]).T
cases={'lower':(36,.000375,.025),'fine':(48,.000375,.025),'half':(36,.000375,.0125),
       'reference':(36,.00075,.025),'higher':(36,.0015,.025)}
def main():
    data={name:openrun(*args) for name,args in cases.items()}
    for key,(item,mat) in data.items():
        events=item['events']
        print(key,item['Y_end'],item['max_Xedge'],item['last_energy_fraction'])
        for v in events:print(' ',*[round(v[k],8)for k in ['t1','dt','dE','cost','mean_eta','intrinsic_duration','gain_per_logE','mean_q_logE']])
        assert len(events)==(3 if key=='higher' else 4)
    compare={}
    for key in ('fine','half'):
        a,x=data['lower'];b,y=data[key]
        y=y[::(len(y)-1)//(len(x)-1)]
        assert np.allclose(x[:,0],y[:,0])
        compare[key]=dict(max_abs_Y=max(abs(x[:,1]-y[:,1])),max_abs_E=max(abs(x[:,2]-y[:,2])),
            **{s:max(abs(p[s]-q[s]) for p,q in zip(a['events'],b['events'])) for s in ['t1','dE','cost']})
    events=[v for item,mat in data.values()for v in item['events']]
    maxres={key:max(v[key] for v in events) for key in ('logY_residual','energy_residual','logE_residual')}
    print(compare,maxres)
    assert maxres['logY_residual']<1e-6 and maxres['energy_residual']<1e-8
    assert all(v['max_abs_Y']<1e-5 and v['t1']<1e-5 for v in compare.values())
    report=dict(convention='Spatial means on T3. Crossing times use local cubic Hermite interpolation in the first sampled bracket. Integral checks use cubic splines of sampled rates.',
                cases={k:v[0]for k,v in data.items()},lower_vs=compare,maxres=maxres)
    Path('audit09.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    with open('physical09.csv','w',newline='') as f:
        csvout=csv.writer(f,lineterminator='\n')
        csvout.writerow(['nu','t','Y','E','X','P','2EX/Y2','P/(nuX)','a','eta','Xedge'])
        for key in ['higher','reference','fine']:
            d,mat=data[key]
            for row in mat[::4]:csvout.writerow([d['nu']]+[format(v,'.11g') for v in row])
if __name__=='__main__':main()
