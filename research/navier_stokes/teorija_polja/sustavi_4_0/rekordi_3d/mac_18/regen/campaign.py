"""Small fixed panel of initial conditions for the same unforced MAC operator."""
import csv
import json
from pathlib import Path
import numpy as np
from replay import MAC, ip, point


def initial(n,name):
    h=2*np.pi/n
    z,y,x=np.indices((n,n,n))*h
    a=np.stack([2*np.sin(z)+.12*np.sin(y)*np.cos(z),
                .6*np.sin(x)-.24*np.sin(z)*np.cos(x),
                .6*np.sin(y)+.072*np.sin(x)*np.cos(y)])
    if name=='shear':
        a[0]=np.sin(y)
        a[1:]=0
    elif name!='odd':
        a+=np.stack([.45*np.cos(y+z),.32*np.sin(2*x+z+.42),.2*np.cos(2*y-x)])
        if name=='mix':
            a+=np.stack([.3*np.sin(3*y-2*z),.27*np.cos(3*z+x),.25*np.sin(3*x-y+.7)])
        if name=='asymmetric_reverse':
            a*=-1
    grid=MAC(n,.12 if name=='strong_viscosity' else .001)
    return grid,grid.project(a)


def run(grid,u,dt,end):
    points=[]
    for j in range(round(end/dt)+1):
        f=grid.rhs(u)
        obs=point(grid,u,f)
        if j==0:
            anchor=obs
        for tag in ('lab','perp'):
            k='D'+tag
            obs['I_'+tag]=1.5*np.log(anchor['U']/obs['U'])+.5*np.log(anchor[k]/obs[k])
        points.append(dict(t=dt*j,**obs))
        if j<round(end/dt):
            w=u+dt*f
            w=.75*u+.25*(w+dt*grid.rhs(w))
            u=u/3+2/3*(w+dt*grid.rhs(w))
    return points


def evaluate(ps):
    def arr(key):return np.array([s[key] for s in ps])
    l,r=arr('Gamma_lab'),arr('Gamma_perp')
    hit=(l*r<0)&(np.minimum(abs(l),abs(r))>1.e-5)
    return dict(Gamma0=[l[0],r[0]],I_end=[ps[-1]['I_lab'],ps[-1]['I_perp']],
                shift_max=arr('shift_fraction').max(),max_correction=abs(arr('lattice_correction')).max(),
                C_ratio=ps[-1]['C']/ps[0]['C'],Z_ratio=ps[-1]['Z']/ps[0]['Z'],
                first_opposite=ps[np.argmax(hit)]['t'] if hit.any() else None,
                energy_error=abs(arr('energy_defect')).max(),rank=sorted(set(map(int,arr('rank')))))


if __name__=='__main__':
    plan=json.loads(Path('plan.json').read_text())['prospective']
    report={}
    for name in plan['names']:
        data=[]
        result=[]
        for n,dt in [[plan['base_n'],plan['dt']],*plan['controls']]:
            ps=run(*initial(n,name),dt,plan['end'])
            data.append(ps[::round(plan['dt']/dt)])
            result.append(dict(n=n,dt=dt,**evaluate(ps)))
        def robust(rows):
            l=np.array([p['Gamma_lab'] for p in rows])
            r=np.array([p['Gamma_perp'] for p in rows])
            return np.all(l>1.e-5) and np.all(r< -1.e-5) or np.all(r>1.e-5) and np.all(l< -1.e-5)
        stable=[rows[0]['t'] for rows in zip(*data) if robust(rows)]
        report[name]=dict(runs=result,opposite_common_times=stable)
        print(name,stable[:2],result[0]['max_correction'],flush=True)
    Path('panel.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
