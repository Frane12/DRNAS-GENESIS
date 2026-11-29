"""Development fixtures with target expressions separate from search tasks."""
from field_engine import *
from copy import deepcopy
from collections import Counter
import sys

def fixtures(c):
    cases=[]
    def case(name,laws,target,known,axes,expected,observable=None,obs_expected=None,extra_assumptions=(),prolongation=1):
        p=dict(laws=laws,target=target,known=known,axes=axes,prolongation=prolongation,assumptions=sorted(set(extra_assumptions)|{a for l in laws for a in c.source_meta[l]['conditions']}))
        if observable:p['observable']=observable
        cases.append((name,p,expected,obs_expected))
    osc=['osc.force','osc.hooke','osc.kinematics']
    case('oscillator',osc,'d(d(q,t),t)',['q','k','m'],['t'],'-k*q/m')
    case('oscillator_energy',osc+['osc.kinetic','osc.total','osc.potential'],'d(H,t)',[],['t'],'0')
    case('spring_work',['work.hooke'],'workrate',['k','x'],[],'-k*x',{'op':'integral','variable':'x','lower':'0','upper':'X'},'-k*X**2/2')
    em=['em.ampere','em.faraday','em.gaussE','em.gaussB']
    xyz=['x','y','z']
    for fld in ('E','B'):
        for i in range(3):
            s=f'{fld}[{i}]';case(f'wave_{fld}{i}',em,f'd(d({s},t),t)',['c']+[f'd(d({s},{a}),{a})' for a in xyz],xyz+['t'],f'c**2*lap({s})')
    for i in range(3):
        s=f'u[{i}]';case(f'pressure_acceleration_{i}',['fluid.momentum','fluid.pressure'],f'd({s},t)',['density',f'd(pres,{xyz[i]})'],xyz,f'-d(pres,{xyz[i]})/density')
    case('heat',['heat.fourier','heat.balance'],'d(Temp,t)',['density','cp','K']+[f'd(d(Temp,{a}),{a})' for a in xyz],xyz,'K*lap(Temp)/(density*cp)')
    case('heat_storage',['heat.fourier','heat.balance','heat.storage'],'d(uHeat,t)',['K']+[f'd(d(Temp,{a}),{a})' for a in xyz],xyz+['t'],'K*lap(Temp)')
    case('mass_continuity',['fluid.mass','fluid.flux'],'d(rhof,t)',['rhof']+[f'u[{i}]' for i in range(3)]+[f'd(u[{i}],{a})' for i,a in enumerate(xyz)]+[f'd(rhof,{a})' for a in xyz],xyz,'-dot(u,grad(rhof))-rhof*div(u)')
    case('stress_trace',['solid.hooke','solid.trace'],'stressTrace',['shear','lambdaL']+[f'strain[{i}][{i}]' for i in range(3)],[],'(2*shear+3*lambdaL)*trace(strain)')
    case('stress_from_displacement',['solid.strain','solid.hooke'],'sigma[0][1]',['shear','d(disp[0],y)','d(disp[1],x)'],[],'shear*(d(disp[0],y)+d(disp[1],x))')
    case('trace_transpose',['solid.transpose','solid.matrix_trace'],'Atrace',[f'sigma[{i}][{i}]' for i in range(3)],[],'trace(sigma)')
    case('stress_contraction',['solid.contract','fluid.pressure'],'sigmaSq',['pres'],[],'3*pres**2')
    rlc=['circuit.ohm','circuit.cap','circuit.current','circuit.inductor','circuit.kvl']
    case('RLC',rlc,'d(d(Q,t),t)',['Vdrive','Q','I','R','C','L'],['t'],'(Vdrive-R*I-Q/C)/L')
    case('power',['circuit.ohm','circuit.power'],'Pow',['R','I'],[],'R*I**2')
    case('capacitor_energy_rate',['circuit.cap','circuit.current','circuit.energy'],'d(Joule,t)',['Q','I','C'],['t'],'Q*I/C')
    case('parallel_limit',['parallel.g','parallel.r'],'Rpar',['R1','R2'],[],'R1*R2/(R1+R2)',{'op':'limit','variable':'R2','point':'infinity'},'R1')
    case('poynting_balance',['em.ampere_material','em.faraday','em.energy','em.flux','em.balance_observable'],'Balance',[],xyz+['t'],'0')
    case('divergence_of_curl',['em.divcurl_observable'],'divCurlE',[],xyz,'0')
    # In these cases only discipline and assumptions are supplied, not law IDs.
    for name,task,expected,oe in list(cases):
        if name in ('wave_E0','heat','RLC','oscillator_energy','stress_trace','poynting_balance'):
            q=deepcopy(task);q['domains']=sorted({c.source_meta[l]['domain'] for l in q.pop('laws')});cases.append((name+'_catalog_selection',q,expected,oe))
    return cases

def main():
    c=FieldCatalog();cases=fixtures(c);records=[]
    for name,p,expected,oe in cases:
        r=derive(c,p,budget=25000,seconds=5)
        ok=False
        if r['status']=='DERIVED':
            v=c.parse(expected)
            # Reconstruct result by comparison via safe parser of generated
            # symbols (not eval). Add already registered component/jet names.
            env=c.values.copy();c.values.update(c.symbols)
            try:
                got=c.parse(r['expression']);ok=equiv(got,v)
                if oe:ok=ok and equiv(c.parse(r['observable']['expression']),c.parse(oe))
            finally:c.values=env
        records.append(dict(name=name,task=p,expected=expected,observable_expected=oe,correct=bool(ok),result=r))
        print(name,r['status'],ok,r['work'],r.get('expression',''),r.get('observable',{}).get('expression',''),flush=True)
    out={'results':records,'summary':dict(total=len(records),correct=sum(r['correct'] for r in records),statuses=dict(Counter(r['result']['status'] for r in records))),'source_hashes':{n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in ['field_engine.py','field_catalog.json','catalog.json','catalog_engine.py','benchmark_fields.py']}}
    (ROOT/'results_0_5.json').write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n');print(out['summary'],flush=True)
if __name__=='__main__':main()
