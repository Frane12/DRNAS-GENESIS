"""Audit local layer identities. Run after the eight simulations in reproduce10.sh."""
from pathlib import Path
import csv, json
from scipy.integrate import simpson
import numpy as np
from atom10 import layer

paths=['atom10-24-0.006-48-0.03','atom10-32-0.003-48-0.015',
       'atom10-32-0.003-72-0.015','atom10-32-0.0015-72-0.015',
       'atom10-42-0.003-72-0.015','atom10-42-0.003-96-0.015',
       'reverse10-42-0.003-72-0.015','reverse10-42-0.003-96-0.015']
baseline={24:(.4210897731019787,4.942120505118346),32:(.42108969257818907,4.942149953921422)}
fields=['advection','boundary_p','pressure_work','diffusion','loss','truncation']
signs=np.array([1.,1.,1.,1.,-1.,1.])
def audit(obj,key):
    rows=obj['rows']
    t=np.array([r['t'] for r in rows])
    assert np.isclose(t[-1],.3) and np.allclose(np.diff(t),obj['every'])
    d=[r['layers'][key] for r in rows]
    def val(k):
        return np.array([a[k] for a in d])
    def integrate(y,step=1):
        return float(simpson(y[::step],x=t[::step]))
    delta=val('H')[-1]-val('H')[0]
    rhs=signs@np.array([val(f) for f in fields])
    assert max(abs(val('dH')-rhs-val('defect')))<1.e-15
    a=dict(start=val('H')[0],end=val('H')[-1],delta=delta,
           peak_abs_defect=max(abs(val('defect'))),gauge=max(abs(val('gauge_err'))),
           signed_integrals={k:sg*integrate(val(k))for k,sg in zip(fields,signs)},
           balance_error=delta-integrate(rhs),time_error=delta-integrate(val('dH')),
           gate_error=integrate(val('defect')))
    assert abs(a['balance_error']-a['time_error']-a['gate_error'])<2.e-15
    if len(t)==21:
        a['balance_error_stride2']=delta-integrate(rhs,2)
    if key!='0':
        split={k:integrate(val(k)) for k in ['low','middle','high']}
        assert abs(sum(split.values())-integrate(val('pressure_work')))<1.e-15
        a['pressure_split']=split
    return a

def gate_test():
    x=np.arange(0.,3.001,.001)
    step=1.e-5
    worst=0.
    for U in [1.,1.5]:
        H,c,w=layer(x,U)
        a,b,_=layer(x+step,U)
        d,e,_=layer(x-step,U)
        err=max(max(abs((a-d)/(2*step)-x*c)), max(abs(x*(b-e)/(2*step)-w)))
        assert min(H)>-1.e-12 and max(H-x*x/2)<1.e-12 and err<1.e-7
        worst=max(worst,err)
    return worst

out={'gate_fd_check':gate_test(),'runs':{}}
series=[]
for name in paths:
    obj=json.loads(Path(name+'.json').read_text())
    rows=obj['rows']
    sgn=-1 if name.startswith('reverse') else 1
    assert obj.get('sign',1)==sgn
    res=dict(sign=sgn,center=obj['center_index'],E0=rows[0]['E'],ET=rows[-1]['E'],
             YT=rows[-1]['Y'],max_speed=max(r['max_speed'] for r in rows),
             max_pressure=max(r['pressure_max']for r in rows),
             max_residual=max(r['pde_residual']for r in rows),
             layers={str(k/2):audit(obj,str(k))for k in [0,2,3]})
    if name in paths[:2]:
        legacy=baseline[obj['n']]
        res['abs_reference_errors']=[abs(res['ET']-legacy[0]),abs(res['YT']-legacy[1])]
        assert max(res['abs_reference_errors'])<1.e-12
    assert res['max_pressure']<8. and res['max_residual']<1.e-9
    assert res['layers']['0.0']['peak_abs_defect']<1.e-12
    out['runs'][name]=res
    if obj['M']==96:
        for r in rows:
            for k,values in r['layers'].items():
                series.append(dict(sign=sgn,t=r['t'],U=int(k)/2,E=r['E'],Y=r['Y'],**values))
        assert max(v['peak_abs_defect']for v in res['layers'].values())<1.e-7
        for key in ['1.0','1.5']:
            v=res['layers'][key]
            print(name,key,'delta',v['delta'],'err',v['balance_error'],'work',v['signed_integrals']['pressure_work'])
a,b=[[r for r in series if r['t']==0 and r['sign']==q] for q in (1,-1)]
for x,y in zip(a,b):
    for k in ['pressure_work','boundary_p','advection','truncation']:
        assert abs(x[k]+y[k])<1.e-14
    for k in ['H','loss','diffusion']:
        assert abs(x[k]-y[k])<1.e-14
with open('series10.csv','w',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=list(series[-1]),lineterminator='\n')
    writer.writeheader()
    writer.writerows(series)
Path('audit10.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
