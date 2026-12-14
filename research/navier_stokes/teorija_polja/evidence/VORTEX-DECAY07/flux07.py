"""Measure net energy transfer through directional and radial cuts on the same trajectory."""
import sys,json
import numpy as np
from pathlib import Path
from scipy.integrate import simpson
from flow07 import Grid
def run(nx,ny,nz,dt):
    nu=.003
    g=Grid((nx,ny,nz),nu)
    v=g.start(.01,'both')
    old=json.loads(Path(f'flow07-{nx}-{ny}-{nz}-0.01-{dt}.json').read_text())['rows']
    cuts={key+str(j):(x<j) for key,x in [('x',abs(g.k[0])),('r',np.sqrt(g.k2))] for j in [3,4,5]}
    rows={key:[] for key in cuts}
    for i,rec in enumerate(old):
        p=g.rhs(v)
        en=(v*v).sum(0)*g.w*.5
        tr=(v*(p+nu*g.k2*v)).sum(0)*g.w
        y=2*en*g.k2
        assert abs(tr.sum())<1.e-10 and abs(y.sum()-rec['Y'])<1.e-10
        assert abs(g.k2@tr-rec['P'])<1.e-10
        for key,m in cuts.items():
            rows[key].append([rec['t'],en[m].sum(),y[m].sum(),tr[m].sum(),(tr*g.k2)[m].sum(),nu*(g.k2*y)[m].sum(),rec['Y']-y[m].sum()])
        if i+1==len(old):break
        q=g.rhs(v+dt*p/2);r=g.rhs(v+dt*q/2);s=g.rhs(v+dt*r)
        v+=dt*(p+2*q+2*r+s)/6
    report={}
    for key,vals in rows.items():
        total=[]
        for start,end in [(0,2.175),(2.175,3.825),(3.825,5.375),(3.825,7.675),(0,9)]:
            t,e,y,f,p,d,high=np.asarray(vals[round(start/dt):round(end/dt)+1]).T
            assert np.isclose(t[0],start) and np.isclose(t[-1],end)
            ix=lambda x:float(simpson(x,x=t))
            total.append(dict(t0=start,t1=end,net_energy_into_low=ix(f),abs_energy_flux_integral=ix(abs(f)),
                   energy_diss_low=nu*ix(y),energy_change_low=e[-1]-e[0],energy_defect=abs(e[-1]-e[0]+nu*ix(y)-ix(f)),
                   Y_low_start=y[0],Y_low_end=y[-1],Y_high_start=high[0],Y_high_end=high[-1],
                   Y_change_low=y[-1]-y[0],Y_change_high=high[-1]-high[0],prod_low=2*ix(p),diss_low=2*ix(d),
                   Y_defect=abs(y[-1]-y[0]-2*ix(p-d))))
        report[key]=total
    Path(f'flux07-{nx}-{dt}.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(nx,dt,report['x4'][3],report['r4'][3])
def audit():
    data={name:json.loads(Path(f'flux07-{name}.json').read_text()) for name in ['48-0.025','48-0.0125','60-0.025']}
    fine=data['60-0.025']
    for name,v in data.items():
        for key,arr in v.items():
            for i,row in enumerate(arr):
                assert row['Y_defect']<1.e-5 and row['energy_defect']<1.e-7
                for field in ['net_energy_into_low','Y_change_low','Y_change_high']:
                    assert abs(fine[key][i][field]-row[field])<3.e-5
    Path('flux07.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':
    if len(sys.argv)==1:audit()
    else:run(*map(int,sys.argv[1:4]),float(sys.argv[4]))
