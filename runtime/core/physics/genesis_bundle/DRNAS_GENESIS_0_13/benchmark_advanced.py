"""Analytic development oracles, generated coefficient instances, alternate routes and controls."""
import copy,json,random,time,hashlib
from pathlib import Path
from advanced import solve,audit,catalog,Parser,eq,VERSION
ROOT=Path(__file__).resolve().parent

def task(goal,inp,symbols=None,conditions=(),exclude=()):
    return dict(schema=1,goal=goal,symbols=symbols or {},conditions=sorted(conditions),inputs=inp,exclude_rules=list(exclude))
def mat(rows):return {'matrix':rows}
def parse(t,e):
    p=Parser(t['symbols'],t['conditions'])
    def f(v):
        if isinstance(v,dict):return p.mat(v['matrix'])
        if isinstance(v,(tuple,list)):return tuple(f(x) for x in v)
        return p.scalar(v)
    return f(e)
def matches(t,r,e):return r.get('status')=='DERIVED' and r.get('audit')=='VERIFIED' and eq(parse(t,r['result']),parse(t,e))
X=[[0,1],[1,0]];Y=[[0,'-I'],['I',0]];Z=[[1,0],[0,-1]];ID=[[1,0],[0,1]];O=[[0,0],[0,0]];plus=['1/sqrt(2)','1/sqrt(2)'];ip=['1/sqrt(2)','I/sqrt(2)'];up=[1,0]
FIX='fixed_endpoint_variation';CH='local_nondegenerate_chart';LOC='local_expression_domain';NOD='no_explicit_operator_time_dependence'
def geo(goal,g,x,more=None,sy=None,conditions=(),exclude=()):return task(goal,{'coords':x,'metric':g,**(more or {})},sy or {k:'real' for k in x},conditions,exclude)
def cases():
    out=[]
    def add(name,t,e,group):out.append(dict(id=name,task=t,expected=e,group=group))
    add('Q01_commutator',task('commutator',{'A':X,'B':Y}),mat([['2*I',0],[0,'-2*I']]),'quantum')
    add('Q02_anticommutator',task('anticommutator',{'A':X,'B':Y}),mat(O),'quantum')
    add('Q03_density',task('density',{'state':ip}),mat([['1/2','-I/2'],['I/2','1/2']]),'quantum')
    add('Q04_purity',task('purity',{'state':ip}),1,'quantum')
    add('Q05_expectation',task('expectation_A',{'A':Y,'state':ip}),1,'quantum')
    add('Q06_variance',task('variance_A',{'A':Z,'state':plus}),1,'quantum')
    add('Q07_Robertson',task('robertson_gap',{'A':X,'B':Y,'state':up}),0,'quantum')
    add('Q08_Gram',task('schrodinger_gap',{'A':X,'B':Y,'state':ip}),0,'quantum')
    add('Q09_unitary',task('unitarity_defect',{'U':[['1/sqrt(2)','1/sqrt(2)'],['1/sqrt(2)','-1/sqrt(2)']]}),mat(O),'quantum')
    add('Q10_Heisenberg',task('heisenberg_rate',{'H':[['h*w/2',0],[0,'-h*w/2']],'A':X,'hbar':'h'},{'h':'positive','w':'real'},[NOD]),mat([[0,'I*w'],['-I*w',0]]),'quantum')
    add('Q11_spectrum',task('spectrum_A',{'A':Y}),[-1,1],'quantum')
    add('Q12_energy_gradient',task('energy_gradient',{'H':Z,'state':['cos(a)','sin(a)'],'parameters':['a']},{'a':'real'}),['-2*sin(2*a)'],'bridge')
    add('Q13_energy_hessian',task('energy_hessian',{'H':Z,'state':['cos(a)','sin(a)'],'parameters':['a']},{'a':'real'}),mat([['-4*cos(2*a)']]),'bridge')
    pol=[[1,0],[0,'r**2']];xy=['r','p'];ps={'r':'positive','p':'real','u':'real','v':'real','a':'real','b':'real'}
    add('G01_polar_flat',geo('scalar_curvature',pol,xy,sy=ps),0,'geometry')
    add('G02_metric_compatibility',geo('covariant_metric',pol,xy,sy=ps),[mat(O),mat(O)],'geometry')
    add('G03_radial_divergence',geo('covariant_divergence',pol,xy,{'vector':['r',0]},ps),2,'geometry')
    add('G04_covector',geo('covariant_covector',pol,xy,{'covector':[1,0]},ps),mat([[0,0],[0,'r']]),'geometry')
    add('G05_polar_geodesic',geo('geodesic_acceleration',pol,xy,{'velocity':['u','v'],'acceleration':['a','b']},ps,[FIX]),['r*v**2','-2*u*v/r'],'bridge')
    sp={'R':'positive','t':'real','p':'real'};sphere=[['R**2',0],[0,'R**2*sin(t)**2']]
    add('G06_sphere_scalar',geo('scalar_curvature',sphere,['t','p'],sy=sp,conditions=[CH,LOC]),'2/R**2','geometry')
    hy={'x':'real','y':'positive'};hyp=[['1/y**2',0],[0,'1/y**2']]
    add('G07_hyperbolic_scalar',geo('scalar_curvature',hyp,['x','y'],sy=hy),-2,'geometry')
    add('G08_hyperbolic_Ricci',geo('ricci',hyp,['x','y'],sy=hy),mat([['-1/y**2',0],[0,'-1/y**2']]),'geometry')
    add('G09_Rindler_flat',geo('scalar_curvature',[['-r**2',0],[0,1]],['t','r'],sy={'r':'positive','t':'real'}),0,'geometry')
    cos={'t':'positive','x':'real','y':'real','z':'real'};frw=[[-1,0,0,0],[0,'t**2',0,0],[0,0,'t**2',0],[0,0,0,'t**2']]
    add('G10_FLRW_scalar',geo('scalar_curvature',frw,['t','x','y','z'],sy=cos),'6/t**2','geometry')
    add('G11_FLRW_Einstein',geo('einstein_tensor',frw,['t','x','y','z'],sy=cos),mat([['3/t**2',0,0,0],[0,-1,0,0],[0,0,-1,0],[0,0,0,-1]]),'geometry')
    sch={'t':'real','r':'positive','th':'real','ph':'real','M':'positive'};g=[['-(1-2*M/r)',0,0,0],[0,'1/(1-2*M/r)',0,0],[0,0,'r**2',0],[0,0,0,'r**2*sin(th)**2']]
    add('G12_Schwarzschild_Ricci',geo('ricci',g,['t','r','th','ph'],sy=sch,conditions=[CH,LOC]),mat([[0]*4 for _ in range(4)]),'geometry')
    ms={'t':'real','q':'real','v':'real','a':'real','m':'positive','k':'positive'};mi={'q':['q'],'dq':['v'],'ddq':['a'],'time':'t','lagrangian':'m*v**2/2-k*q**2/2'}
    add('V01_oscillator',task('euler_lagrange',mi,ms,[FIX]),['-m*a-k*q'],'variation')
    add('V02_momentum',task('canonical_momentum',mi,ms),['m*v'],'variation')
    add('V03_energy',task('lagrangian_energy',mi,ms),'(m*v**2+k*q**2)/2','variation')
    kg={z:'real' for z in ['t','x','p','pt','px','ptt','ptx','pxx']};kg['m']='positive';ki={'coords':['t','x'],'fields':['p'],'field_jets':[['pt','px']],'field_hessians':[[['ptt','ptx'],['ptx','pxx']]],'field_lagrangian':'(pt**2-px**2-m**2*p**2)/2'}
    add('V04_Klein_Gordon',task('field_EL',ki,kg,[FIX]),['-ptt+pxx-m**2*p'],'variation')
    ss={'t':'real','x':'real','h':'positive','m':'positive','V':'real'};ss.update({z:'formal' for z in ['p','b','pt','px','bt','bx','ptt','ptx','pxx','btt','btx','bxx']})
    si={'coords':['t','x'],'fields':['p','b'],'field_jets':[['pt','px'],['bt','bx']],'field_hessians':[[['ptt','ptx'],['ptx','pxx']],[['btt','btx'],['btx','bxx']]],'field_lagrangian':'I*h*(b*pt-p*bt)/2-h**2*bx*px/(2*m)-V*b*p'}
    add('V05_Schrodinger_action',task('field_EL',si,ss,[FIX,'independent_complex_fields']),['-I*h*bt+h**2*bxx/(2*m)-V*b','I*h*pt+h**2*pxx/(2*m)-V*p'],'variation')
    add('G13_Schwarzschild_Kretschmann',geo('kretschmann',g,['t','r','th','ph'],sy=sch,conditions=[CH,LOC]),'48*M**2/r**6','geometry')
    add('G14_sphere_Kretschmann',geo('kretschmann',sphere,['t','p'],sy=sp,conditions=[CH,LOC]),'4/R**4','geometry')
    return out

def generated(seed=2026112707):
    r=random.Random(seed);out=[]
    for i,(a,b) in enumerate(r.sample([(a,b) for a in range(1,18) for b in range(1,18)],8)):
        A=[[0,a],[a,0]];B=[[0,f'-{b}*I'],[f'{b}*I',0]]
        out.append(dict(id=f'TQ{i}',group='transfer_quantum',task=task('commutator',{'A':A,'B':B}),expected=mat([[f'{2*a*b}*I',0],[0,f'-{2*a*b}*I']])))
    for i,(a,b) in enumerate(r.sample([(a,b) for a in range(1,12) for b in [1,2,3]],8)):
        sy={'r':'positive','p':'real'};g=[[1,0],[0,f'{a*a}*r**{2*b}']]
        out.append(dict(id=f'TG{i}',group='transfer_geometry',task=geo('scalar_curvature',g,['r','p'],sy=sy),expected=f'{-2*b*(b-1)}/r**2'))
    for i,(m,k,p) in enumerate(r.sample([(m,k,p) for m in range(1,18) for k in range(1,18) for p in [2,3,4]],8)):
        sy={v:'real' for v in ['t','q','v','a']};inp={'q':['q'],'dq':['v'],'ddq':['a'],'time':'t','lagrangian':f'{m}*v**2/2-{k}*q**{p}'}
        out.append(dict(id=f'TV{i}',group='transfer_variation',task=task('euler_lagrange',inp,sy,[FIX]),expected=[f'-{m}*a-{k*p}*q**{p-1}']))
    return out

def run_cases(panel):
    rows=[]
    for c in panel:
        start=time.monotonic();r=solve(c['task'],seconds=30,budget=2000);ok=matches(c['task'],r,c['expected']);rows.append({**c,'pass':ok,'certificate':r,'wall_s':time.monotonic()-start});print(c['id'],ok,r.get('status'),f'{rows[-1]["wall_s"]:.3f}s',flush=True)
    return rows

def main():
    freeze={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in ['advanced.py','benchmark_advanced.py','run_advanced.py']}
    dev=run_cases(cases());gen=run_cases(generated());by={x['id']:x for x in dev};cross=[]
    for name,excluded in [('Q05_expectation','expectation_ket_A'),('G05_polar_geodesic','geodesic_from_connection'),('G06_sphere_scalar','ricci_direct'),('G07_hyperbolic_scalar','ricci_direct'),('G10_FLRW_scalar','ricci_direct')]:
        c=by[name];t=copy.deepcopy(c['task']);t['exclude_rules']=[excluded];r=solve(t,seconds=30,budget=2000);ok=matches(t,r,c['expected']);cross.append(dict(id=name,blocked=excluded,task=t,expected=c['expected'],certificate=r,pass_=ok));cross[-1]['pass']=cross[-1].pop('pass_');print('ROUTE',name,ok,flush=True)
    control=[]
    def rejection(name,t):
        try:r=solve(t,seconds=3);ok=r.get('status')=='UNKNOWN';reason=r.get('reason')
        except (ValueError,TypeError,KeyError,ArithmeticError,SyntaxError) as exc:ok=True;reason=str(exc)
        control.append({'id':name,'pass':ok,'reason':reason});print('CONTROL',name,ok,reason,flush=True)
    rejection('non_normalized',task('density',{'state':[1,1]}))
    rejection('nonhermitian_expectation',task('expectation_A',{'state':up,'A':[[0,1],[0,0]]}))
    rejection('dimension_mismatch',task('commutator',{'A':X,'B':[[1]]}))
    rejection('negative_hbar',task('heisenberg_rate',{'A':X,'H':Z,'hbar':-1},conditions=[NOD]))
    rejection('missing_time_condition',task('heisenberg_rate',{'A':X,'H':Z,'hbar':1}))
    rejection('singular_metric',geo('ricci',O,['x','y']))
    rejection('nonsymmetric_metric',geo('ricci',[[1,2],[0,1]],['x','y']))
    rejection('unspecified_chart',geo('ricci',[[1,0],[0,'x**2']],['x','y']))
    rejection('unsafe_division_cancelled',task('commutator',{'A':[['x/x',0],[0,1]],'B':Z},{'x':'real'}))
    rejection('unsafe_expression',task('density',{'state':['__import__("os")',0]}))
    rejection('missing_variation_assumption',{**by['V01_oscillator']['task'],'conditions':[]})
    rejection('missing_complex_variation_assumption',{**by['V05_Schrodinger_action']['task'],'conditions':[FIX]})
    rejection('missing_source',task('ricci',{'coords':['x','y']},{'x':'real','y':'real'}))
    rejection('nonreal_coordinate',geo('ricci',ID,['x','y'],sy={'x':'formal','y':'real'}))
    orig=by['G06_sphere_scalar'];t=orig['task'];cert=orig['certificate']
    for name,mutate in [('forged_result',lambda c:c.update(result='999')),('forged_hash',lambda c:c.update(task_sha256='x')),('forged_step',lambda c:c['trace'][0].update(value='0')),('forged_operator',lambda c:c['trace'][0].update(rule='ricci_direct')),('wrong_step_inputs',lambda c:c['trace'][0].update(needs=[])),('missing_parent',lambda c:c['trace'].pop(0)),('excluded_proof',lambda c:c.update(excluded=['levi_civita']))]:
        bad=copy.deepcopy(cert);mutate(bad);ok=not audit(t,bad);control.append({'id':name,'pass':ok});print('CONTROL',name,ok,flush=True)
    result=dict(version=VERSION,seed=2026112707,freeze=freeze,catalog=catalog(),development=dev,transfer=gen,alternate_routes=cross,controls=control);(ROOT/'results_0_6.json').write_text(json.dumps(result,indent=2,ensure_ascii=False));(ROOT/'advanced_catalog.json').write_text(json.dumps(catalog(),indent=2));summary={k:{'passed':sum(x['pass'] for x in v),'total':len(v)} for k,v in [('development',dev),('transfer',gen),('alternate_routes',cross),('controls',control)]};print('SUMMARY',json.dumps(summary),flush=True)
    return 0 if all(x['pass'] for x in dev+gen+cross+control) else 1
if __name__=='__main__':raise SystemExit(main())
