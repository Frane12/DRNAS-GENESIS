"""Separate rational replay; does not import the search generator/evaluator."""
from fractions import Fraction as F
from itertools import product
import hashlib,json

COUNTS={'heat_pump':75,'external_converter':36,'external_heat_engine':96,'stored_energy':27,
        'motor_generator_loop':100,'heat_pump_engine_loop':300,'qubit_pulses':3125,'apparent_meter':15}

def replay(row):
    p=row['parameters'];f=row['family'];r=row['ports'];w=F(1);e=d=h=F(0);unit='J';carrier='work';restored=True;detail={}
    if f=='qubit_pulses':
        pop=F(p['p']);rho=[[1-pop,F(0)],[F(0),pop]];initial=[x[:] for x in rho]
        w=F(p['overhead']);o=F(0);energies=[str(pop)];drive=[]
        for raw in p['pulses']:
            t=F(raw);u=[[(1-t*t)/(1+t*t),-2*t/(1+t*t)],[2*t/(1+t*t),(1-t*t)/(1+t*t)]]
            nxt=[[sum(u[i][a]*rho[a][b]*u[j][b] for a,b in product(range(2),repeat=2)) for j in range(2)] for i in range(2)]
            de=nxt[1][1]-rho[1][1]
            if de>0:w+=de
            else:o-=de
            rho=nxt;energies.append(str(rho[1][1]));drive.append(str(de))
        d=rho[1][1]-pop;h=F(p['overhead']);restored=rho==initial;unit='gap_energy'
        detail={'energies':energies,'drive_changes':drive,'final_density':[str(rho[0][0]),str(rho[0][1]),str(rho[1][1])],
                'initial_ergotropy':str(max(F(0),2*pop-1))}
    elif f=='heat_pump':
        tc,th=F(p['tc']),F(p['th']);o=F(p['a'])/(1-tc/th);e=o-1;carrier='heat'
        detail={'hot_K':str(th),'cold_K':str(tc),'COP':str(o),'reservoir_entropy_J_per_K':str(o/th-e/tc)}
    elif f=='external_converter':e=F(p['q']);o=e*F(p['eta']);h=1+e-o
    elif f=='external_heat_engine':
        tc,th=F(p['tc']),F(p['th']);e=F(p['q']);o=F(p['a'])*e*(th-tc)/th;h=1+e-o
        detail={'hot_K':str(th),'cold_K':str(tc),'reservoir_entropy_J_per_K':str((e-o+1)/tc-e/th)}
    elif f=='stored_energy':d=-F(p['q']);o=F(p['q'])*F(p['eta']);h=1-d-o;restored=False
    elif f=='motor_generator_loop':
        o=F(1)
        for _ in range(p['passes']):o*=F(p['em']);o*=F(p['eg'])
        h=1-o
    elif f=='heat_pump_engine_loop':
        tc,th=F(p['tc']),F(p['th']);o=F(p['a'])*F(p['b']);qh=F(p['a'])/(1-tc/th);h=1-o
        detail={'internal_heat_J':str(qh),'heat_pump_absorption_J':str(qh-1),'engine_heat_rejection_J':str(qh-o),'cold_sink_net_J':str(h),'reservoir_entropy_J_per_K':str(h/tc)}
    elif f=='apparent_meter':
        o=F(p['eta']);h=1-o;carrier='apparent_VA_time'
        detail={'power_factor':p['power_factor'],'rms_product_times_duration':str(1/F(p['power_factor']))}
    else:raise ValueError('unknown family')
    raw=1/F(p['power_factor']) if f=='apparent_meter' else o
    expected=dict(input=str(w),advertised_output=str(raw),actual_output=str(o),environment_input=str(e),stock_delta=str(d),rejected_heat=str(h),carrier=carrier,energy_unit=unit,working_state_restored=restored,detail=detail)
    used=max(F(0),-d);supplied=w+e+used
    category=('METER_ARTIFACT' if carrier=='apparent_VA_time' else 'EXTERNAL_RESOURCE' if e>0 else 'STORED_RESOURCE' if used>0 else 'DEVICE_CYCLE' if restored else 'NONCYCLIC_STATE_CHANGE')
    rec=dict(category=category,balance_residual=str(w+e-o-h-d),stock_consumed=str(used),restoration_energy_lower_bound=str(used),total_supplied=str(supplied),actual_output_over_total=str(o/supplied),output_after_total_supplied=str(o-supplied),repeatable_without_external_resource=bool(e==0 and restored),internal_energy_only_reset_bound=True)
    return r==expected and row['reconstruction']==rec and (w+e-o-h-d)==0 and min(w,e,o,h)>=0 and F(detail.get('reservoir_entropy_J_per_K','0'))>=0

def check(spec,result,work):
    c=result['certificate'];path=work/c['file'];rows=json.loads(path.read_text());summary=c['summary'];checks=[]
    checks += [spec.get('grammar','energy_ports_v1')==c['grammar']=='energy_ports_v1',hashlib.sha256(path.read_bytes()).hexdigest()==c['sha256'],result['status']=='EXACT_CONDITIONAL']
    checks += [len(rows)==sum(COUNTS.values()),len({r['id'] for r in rows})==len(rows),all(replay(r) for r in rows)]
    # Domain and full Cartesian coverage checks, not only counts.
    def actual(f,keys):return {tuple(str(r['parameters'][k]) for k in keys) for r in rows if r['family']==f}
    for f in ['heat_pump','heat_pump_engine_loop']:
        expected={(str(tc),str(tc+dt),a)+((b,) if f.endswith('_loop') else ()) for tc,dt,a,b in product([270,285,300],[5,10,20,40,80],['1/4','2/5','11/20','7/10','1'],['1/4','1/2','3/4','1'])}
        checks.append(actual(f,['tc','th','a']+(['b'] if f.endswith('_loop') else []))==expected)
    checks.append(actual('external_converter',['source','q','eta'])=={(src,str(q),eta) for src,effs in [('solar',['1/10','1/5','3/10']),('wind',['3/20','3/10','9/20']),('mechanical',['1/2','3/4','9/10'])] for q,eta in product([10,20,50,100],effs)})
    checks.append(actual('external_heat_engine',['tc','th','a','q'])=={tuple(map(str,x)) for x in product([280,300],[350,450,600,900],['1/4','1/2','3/4','1'],[10,50,100])})
    checks.append(actual('stored_energy',['stock','q','eta'])=={tuple(map(str,x)) for x in product(['chemical','spring','capacitor'],[1,10,100],['1/2','4/5','19/20'])})
    checks.append(actual('motor_generator_loop',['em','eg','passes'])=={tuple(map(str,x)) for x in product(['1/2','7/10','9/10','19/20','1'],['1/2','7/10','9/10','19/20','1'],[1,2,5,10])})
    checks.append(actual('apparent_meter',['power_factor','eta'])==set(product(['1/10','1/5','1/2','4/5','1'],['4/5','9/10','1'])))
    qrows=[r for r in rows if r['family']=='qubit_pulses']
    checks.append({(r['parameters']['p'],tuple(r['parameters']['pulses']),r['parameters']['overhead']) for r in qrows}=={(p,ts,'1/100') for p in ['0','1/4','1/2','3/4','1'] for ts in product(['-1','-1/2','0','1/2','1'],repeat=4)})
    hits=[r['id'] for r in rows if F(r['ports']['advertised_output'])>F(r['ports']['input'])]
    checks += [summary['candidates']==len(rows),summary['target_hits']==len(hits),summary['target_ids']==hits,set(summary['families'])==set(COUNTS)]
    gain=0
    for f,count in COUNTS.items():
        rs=[r for r in rows if r['family']==f];g=summary['families'][f]
        best=max(rs,key=lambda r:F(r['ports']['advertised_output'])/F(r['ports']['input']))
        cycles=[r for r in rs if r['reconstruction']['repeatable_without_external_resource'] and r['ports']['carrier']=='work']
        n=sum(F(r['ports']['actual_output'])>F(r['ports']['input']) for r in cycles);gain+=n
        checks.append(g==dict(candidates=count,target_hits=sum(r['id'] in hits for r in rs),best_id=best['id'],best_raw_ratio=str(F(best['ports']['advertised_output'])/F(best['ports']['input'])),repeatable_candidates=len(cycles),repeatable_gain_hits=n) and len(rs)==count)
    checks += [summary['repeatable_gain_hits']==gain,summary['total_energy_gain_hits']==sum(F(r['reconstruction']['output_after_total_supplied'])>0 for r in rows),summary['maximum_balance_residual']==str(max(abs(F(r['reconstruction']['balance_residual'])) for r in rows))]
    checks.append(result['metrics']=={k:summary[k] for k in ['candidates','target_hits','total_energy_gain_hits','repeatable_gain_hits','maximum_balance_residual']})
    return dict(accepted=all(checks),checks=len(checks),failed_indices=[i for i,x in enumerate(checks) if not x],scope='Exact independent rational replay and full finite-grid coverage; assumptions of supplied models remain external premises')
