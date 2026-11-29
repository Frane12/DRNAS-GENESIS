"""Finite, goal-first search of an explicit energy-process grammar.

Search sees only candidate id, designated input, advertised output and carrier.
Reconstruction subsequently opens parameters and accounts for other ports/stocks.
All numbers are exact rationals. The grammar itself assumes known physics;
this is not a law-independent search or a new experimental energy measurement.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import csv, hashlib, json

FAMILIES = ['heat_pump','external_converter','external_heat_engine','stored_energy',
            'motor_generator_loop','heat_pump_engine_loop','qubit_pulses','apparent_meter']

def grids():
    for tc,dt,a in product([270,285,300],[5,10,20,40,80],['1/4','2/5','11/20','7/10','1']):
        yield 'heat_pump',dict(tc=tc,th=tc+dt,a=a)
    for source,effs in [('solar',['1/10','1/5','3/10']),('wind',['3/20','3/10','9/20']),('mechanical',['1/2','3/4','9/10'])]:
        for q,eff in product([10,20,50,100],effs):
            yield 'external_converter',dict(source=source,q=q,eta=eff)
    for tc,th,a,q in product([280,300],[350,450,600,900],['1/4','1/2','3/4','1'],[10,50,100]):
        yield 'external_heat_engine',dict(tc=tc,th=th,a=a,q=q)
    for stock,q,eff in product(['chemical','spring','capacitor'],[1,10,100],['1/2','4/5','19/20']):
        yield 'stored_energy',dict(stock=stock,q=q,eta=eff)
    for em,eg,n in product(['1/2','7/10','9/10','19/20','1'],['1/2','7/10','9/10','19/20','1'],[1,2,5,10]):
        yield 'motor_generator_loop',dict(em=em,eg=eg,passes=n)
    for tc,dt,a,b in product([270,285,300],[5,10,20,40,80],['1/4','2/5','11/20','7/10','1'],['1/4','1/2','3/4','1']):
        yield 'heat_pump_engine_loop',dict(tc=tc,th=tc+dt,a=a,b=b)
    for p in ['0','1/4','1/2','3/4','1']:
        for pulses in product(['-1','-1/2','0','1/2','1'],repeat=4):
            yield 'qubit_pulses',dict(p=p,pulses=list(pulses),overhead='1/100')
    for pf,eta in product(['1/10','1/5','1/2','4/5','1'],['4/5','9/10','1']):
        yield 'apparent_meter',dict(power_factor=pf,eta=eta)

def evaluate(f,p):
    w=F(1); env=F(0); delta=F(0); loss=F(0); carrier='work'; unit='J'
    restored=True; detail={}
    if f=='heat_pump':
        tc,th,a=F(p['tc']),F(p['th']),F(p['a'])
        out=a*th/(th-tc);env=out-w;carrier='heat'
        detail={'hot_K':str(th),'cold_K':str(tc),'COP':str(out),
                'reservoir_entropy_J_per_K':str(out/th-env/tc)}
    elif f=='external_converter':
        env=F(p['q']);out=F(p['eta'])*env;loss=w+env-out
    elif f=='external_heat_engine':
        tc,th=F(p['tc']),F(p['th']);env=F(p['q'])
        out=env*F(p['a'])*(1-tc/th);loss=w+env-out
        detail={'hot_K':str(th),'cold_K':str(tc),
                'reservoir_entropy_J_per_K':str((env-out)/tc-env/th+w/tc)}
    elif f=='stored_energy':
        delta=-F(p['q']);out=-delta*F(p['eta']);loss=w-delta-out;restored=False
    elif f=='motor_generator_loop':
        out=(F(p['em'])*F(p['eg']))**p['passes'];loss=w-out
    elif f=='heat_pump_engine_loop':
        tc,th=F(p['tc']),F(p['th']);qh=F(p['a'])*th/(th-tc)
        out=qh*F(p['b'])*(1-tc/th);loss=w-out
        detail={'internal_heat_J':str(qh),'heat_pump_absorption_J':str(qh-w),
                'engine_heat_rejection_J':str(qh-out),'cold_sink_net_J':str(loss),
                'reservoir_entropy_J_per_K':str(loss/tc)}
    elif f=='qubit_pulses':
        # H=diag(0,1), density matrix [[aa,b],[b,d]]. Energy unit is the gap,
        # not an engineering assertion about a one-joule physical qubit.
        d=F(p['p']);aa=1-d;b=F(0);initial=(aa,b,d);w=F(p['overhead']);out=F(0)
        energies=[str(d)];drive=[]
        for raw in p['pulses']:
            t=F(raw);c=(1-t*t)/(1+t*t);s=2*t/(1+t*t)
            A=c*c*aa-2*c*s*b+s*s*d;B=c*s*(aa-d)+(c*c-s*s)*b;D=s*s*aa+2*c*s*b+c*c*d
            de=D-d;w+=max(de,F(0));out+=max(-de,F(0));drive.append(str(de))
            aa,b,d=A,B,D;energies.append(str(d))
        delta=d-initial[2];loss=F(p['overhead']);restored=(aa,b,d)==initial;unit='gap_energy'
        detail={'energies':energies,'drive_changes':drive,'final_density':[str(aa),str(b),str(d)],
                'initial_ergotropy':str(max(F(0),2*initial[2]-1))}
    elif f=='apparent_meter':
        # Apparent power times duration is deliberately screened as if it were
        # output energy, then rejected as a carrier/measurement mismatch.
        out=F(p['eta']);loss=w-out
        detail={'power_factor':p['power_factor'],'rms_product_times_duration':str(1/F(p['power_factor']))}
    else:raise ValueError('family')
    raw=F(detail['rms_product_times_duration']) if f=='apparent_meter' else out
    return dict(input=str(w),advertised_output=str(raw),actual_output=str(out),
                environment_input=str(env),stock_delta=str(delta),rejected_heat=str(loss),
                carrier='apparent_VA_time' if f=='apparent_meter' else carrier,energy_unit=unit,
                working_state_restored=restored,detail=detail)

def reconstruct(row):
    r=row['ports'];w,out,env,delta,loss=map(F,[r[k] for k in ['input','actual_output','environment_input','stock_delta','rejected_heat']])
    residual=w+env-out-loss-delta
    stock_used=max(F(0),-delta);total_supplied=w+env+stock_used
    if r['carrier']=='apparent_VA_time':category='METER_ARTIFACT'
    elif env>0:category='EXTERNAL_RESOURCE'
    elif stock_used>0:category='STORED_RESOURCE'
    elif r['working_state_restored']:category='DEVICE_CYCLE'
    else:category='NONCYCLIC_STATE_CHANGE'
    return dict(category=category,balance_residual=str(residual),stock_consumed=str(stock_used),
                restoration_energy_lower_bound=str(stock_used),total_supplied=str(total_supplied),
                actual_output_over_total=str(out/total_supplied),
                output_after_total_supplied=str(out-total_supplied),
                # Restore working state; external resource must ALSO be counted.
                repeatable_without_external_resource=bool(env==0 and r['working_state_restored']),
                internal_energy_only_reset_bound=True)

def search(spec,work):
    if spec.get('grammar','energy_ports_v1')!='energy_ports_v1':raise ValueError('unknown grammar')
    rows=[]
    for i,(family,params) in enumerate(grids()):
        rows.append(dict(id=f'E{i:05d}',family=family,parameters=params,ports=evaluate(family,params)))
    # The target selector sees no balance, mechanism name, stock or environment.
    observed=[dict(id=x['id'],input=x['ports']['input'],output=x['ports']['advertised_output'],carrier=x['ports']['carrier']) for x in rows]
    hits=[x['id'] for x in observed if F(x['output'])>F(x['input'])]
    for r in rows:r['reconstruction']=reconstruct(r)
    groups={}
    for family in FAMILIES:
        rs=[r for r in rows if r['family']==family]
        best=max(rs,key=lambda r:F(r['ports']['advertised_output'])/F(r['ports']['input']))
        cycles=[r for r in rs if r['reconstruction']['repeatable_without_external_resource'] and r['ports']['carrier']=='work']
        groups[family]=dict(candidates=len(rs),target_hits=sum(r['id'] in hits for r in rs),
            best_id=best['id'],best_raw_ratio=str(F(best['ports']['advertised_output'])/F(best['ports']['input'])),
            repeatable_candidates=len(cycles),repeatable_gain_hits=sum(F(r['ports']['actual_output'])>F(r['ports']['input']) for r in cycles))
    summary=dict(candidates=len(rows),target_hits=len(hits),families=groups,
        total_energy_gain_hits=sum(F(r['reconstruction']['output_after_total_supplied'])>0 for r in rows),
        repeatable_gain_hits=sum(g['repeatable_gain_hits'] for g in groups.values()),
        maximum_balance_residual=str(max(abs(F(r['reconstruction']['balance_residual'])) for r in rows)),
        target_ids=hits)
    content=json.dumps(rows,ensure_ascii=False,separators=(',',':'))
    (work/'candidates.json').write_text(content)
    with (work/'candidates.csv').open('w',newline='') as f:
        writer=csv.writer(f);writer.writerow(['id','family','input','advertised_output','actual_output','carrier','environment_input','stock_delta','rejected_heat','total_supplied','category'])
        for r in rows:
            a,b=r['ports'],r['reconstruction'];writer.writerow([r['id'],r['family']]+[a[k] for k in ['input','advertised_output','actual_output','carrier','environment_input','stock_delta','rejected_heat']]+[b['total_supplied'],b['category']])
    (work/'energy_summary.json').write_text(json.dumps(summary,indent=2))
    return dict(status='EXACT_CONDITIONAL',claim='Finite target-first energy search and resource reconstruction in eight supplied model families',
        certificate={'file':'candidates.json','sha256':hashlib.sha256(content.encode()).hexdigest(),'summary':summary,'grammar':'energy_ports_v1'},
        assumptions=['Explicit finite grammar; no laboratory measurements or exhaustive search over physics',
          'Supplied converter efficiencies and heat-engine/heat-pump constitutive relations',
          'Work, transferred heat and apparent VA-time are kept distinct',
          'Ideal external reservoirs and phenomenological efficiencies; no power, size or cost optimization',
          'Qubit: H=diag(0,1), four rational real unitary pulses; all positive drive work counted, overhead=0.01 gap units',
          'State restoration energy is a lower bound, not a full entropy/control implementation cost',
          'Reconstruction identifies the supplied candidate model, not a unique inverse solution from output alone'],
        metrics={k:summary[k] for k in ['candidates','target_hits','total_energy_gain_hits','repeatable_gain_hits','maximum_balance_residual']})
