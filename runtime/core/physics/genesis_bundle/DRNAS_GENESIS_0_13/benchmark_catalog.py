"""Curated development smoke panel, not independent blind benchmark."""
import copy,hashlib,json,time
from pathlib import Path
import sympy as S
from catalog_engine import Catalog,derive,audit,VERSION,read_json
from operators import run_operator
C=Catalog(); R=[]
def derive_case(name,target,known,domains,conditions,expected,exclude=(),min_laws=2):
    task=dict(target=target,known=known.split(),domains=domains.split(),assumptions=conditions.split(),exclude_laws=list(exclude))
    r=derive(C,task,budget=2500,seconds=4);want=C.parse(expected)[0];got=None
    if r['status']=='DERIVED':
        # audit already reconstructed the exact expression. Parse expected only;
        # result expression is trusted as internally generated, not user input.
        got=S.sympify(r['expression'],locals=C.symbols)
    ok=got is not None and r['audit']=='VERIFIED' and S.simplify(got-want)==0 and sum(x['op']=='law' for x in r['steps'])>=min_laws
    R.append(dict(name=name,type='derivation',ok=bool(ok),task=task,expected=expected,result=r));print(name,ok,r['status'],r.get('expression'),r['work'],round(r['seconds'],3),flush=True)
    return r,task

a,p=derive_case('joule_power','P','current resistance','circuits','ohmic_resistor instantaneous_dc_power','current**2*resistance')
derive_case('capacitor_charge_energy','Ee','charge capacitance','circuits','ideal_capacitor','charge**2/(2*capacitance)')
derive_case('photon_wavelength','photon_E','wave_v lambda_w hplanck','waves quantum','monochromatic_wave single_photon','hplanck*wave_v/lambda_w')
derive_case('photon_hbar_wavelength','photon_E','wave_v lambda_w hbar','waves quantum','monochromatic_wave single_photon planck_definition','2*pi*hbar*wave_v/lambda_w',min_laws=3)
derive_case('photon_period','photon_E','hplanck period','waves quantum','periodic_wave single_photon','hplanck/period')
derive_case('oscillation_period','period','ks m','mechanics waves','ideal_undamped_oscillator periodic_wave','2*pi*sqrt(m/ks)',min_laws=3)
derive_case('gravity_acceleration','g','G Mbody r','gravity','newtonian_spherical_exterior local_gravitational_force_magnitude','G*Mbody/r**2')
derive_case('escape_speed','escape_v','G Mbody r','gravity','newtonian_spherical_exterior newtonian_escape_zero_at_infinity','sqrt(2*G*Mbody/r)')
derive_case('buoyancy_gravity','buoyant','rho volume G Mbody r','fluids gravity','archimedes_displaced_fluid_volume newtonian_spherical_exterior local_gravitational_force_magnitude','rho*volume*G*Mbody/r**2',min_laws=3)
derive_case('relativistic_energy','rel_E','gamma m c','relativity','special_relativity_rest_mass','gamma*m*c**2')
derive_case('reversible_engine_work','work','Qhot Tcold Thot','thermodynamics','heat_engine_cycle reversible_two_reservoir_engine','Qhot*(1-Tcold/Thot)')
derive_case('gray_surface_power','P','area emissivity sigma temp','thermodynamics','gray_surface_hemispheric_emission uniform_surface_emission','area*emissivity*sigma*temp**4')
derive_case('gas_mass','pressure','m mass_molar Rg temp volume','thermodynamics chemistry','ideal_gas molar_mass_definition','m*Rg*temp/(mass_molar*volume)')
derive_case('gas_constant_relation','Rg','N_A kb','thermodynamics chemistry','ideal_gas particle_count_definition','N_A*kb',min_laws=3)
derive_case('vacuum_alpha','alpha','echarge hbar mu0 eps0','quantum electromagnetism','low_energy_si_definition classical_vacuum_em','echarge**2*sqrt(mu0)/(4*pi*hbar*sqrt(eps0))')
derive_case('rotational_energy_momentum','rot_E','angular_momentum inertia','mechanics','fixed_axis_rotation','angular_momentum**2/(2*inertia)')
derive_case('kinetic_momentum','Ek','p m','mechanics','newtonian_translation newtonian_constant_mass','p**2/(2*m)')
derive_case('light_energy_density','intensity','eps0 efield c','electromagnetism','linear_vacuum_em vacuum_plane_wave_instantaneous','c*eps0*efield**2')

# For each explicit operator, compare exact symbolic expression/structure to a hand-constructed reference.
def opcase(name,task,expected):
    try:
        r=run_operator(C,task)
        def cmp(a,b):
            if isinstance(a,list):return isinstance(b,list) and len(a)==len(b) and all(cmp(x,y) for x,y in zip(a,b))
            return S.simplify(S.sympify(a['expression'],locals=C.symbols)-C.parse(b)[0])==0
        ok=cmp(r,expected)
    except Exception as e:r={'error':str(e)};ok=False
    R.append(dict(name=name,type='operator',ok=bool(ok),task=task,expected=expected,result=r));print(name,ok,flush=True)

opcase('velocity_from_position',dict(op='diff',expression='x0+v0*t+a*t**2/2',variable='t'),'v0+a*t')
opcase('position_from_velocity',dict(op='integrate',expression='v0+a*t',variable='t',lower='0',upper='duration'),'v0*duration+a*duration**2/2')
opcase('inverse_square_limit',dict(op='limit',expression='G*Mbody/r**2',variable='r',point='inf'),'0')
opcase('phase_taylor',dict(op='series',expression='sin(angle)',variable='angle',point='0',order=5),'angle-angle**3/6+angle**5/120')
opcase('expand_energy',dict(op='expand',expression='m*(v+v0)**2/2'),'m*v**2/2+m*v*v0+m*v0**2/2')
opcase('factor_energy',dict(op='factor',expression='m*v**2/2+m*v*v0+m*v0**2/2'),'m*(v+v0)**2/2')
opcase('substitute_velocity',dict(op='substitute',expression='m*v**2/2',variable='v',value='a*t'),'m*a**2*t**2/2')
opcase('gradient_potential',dict(op='gradient',expression='ks*(x**2+y**2+z**2)/2',variables=['x','y','z']),['ks*x','ks*y','ks*z'])
opcase('laplacian_potential',dict(op='laplacian',expression='ks*(x**2+y**2+z**2)/2',variables=['x','y','z']),'3*ks')
opcase('divergence_velocity',dict(op='divergence',vector=['omega*x','omega*y','omega*z'],variables=['x','y','z']),'3*omega')
opcase('curl_velocity',dict(op='curl',vector=['-omega*y','omega*x','omega*z'],variables=['x','y','z']),['0','0','2*omega'])
opcase('jacobian',dict(op='jacobian',vector=['omega*x','omega*y'],variables=['x','y']),[['omega','0'],['0','omega']])
opcase('dot',dict(op='dot',a=['x','y','z'],b=['x','y','z']),'x**2+y**2+z**2')
opcase('cross',dict(op='cross',a=['x','0','0'],b=['0','y','0']),['0','0','x*y'])
opcase('matrix_multiplication',dict(op='matmul',a=[['m','0'],['0','m']],b=[['v'],['v0']]),[['m*v'],['m*v0']])
opcase('determinant',dict(op='det',a=[['m','0'],['0','m']]),'m**2')
opcase('trace',dict(op='trace',a=[['m','0'],['0','m']]),'2*m')

opcase('hessian',dict(op='hessian',expression='ks*(x**2+y**2)/2',variables=['x','y']),[['ks','0'],['0','ks']])
for name,task,expected in [('buckingham_pi',dict(op='dimensionless_basis',variables=['m','ks','omega']),{'m':'-1','ks':'1','omega':'-2'}),('dimensional_gravity_wave_scale',dict(op='dimension_match',target='P',variables=['c','G']),{'c':'5','G':'-1'}),('dimensional_oscillator',dict(op='dimension_match',target='period',variables=['m','ks']),{'m':'1/2','ks':'-1/2'})]:
    r=run_operator(C,task)
    if task['op']=='dimension_match':ok=r.get('particular')==expected and r.get('status')=='DIMENSIONAL_CANDIDATE'
    else:
        # Basis may differ by a nonzero scalar. Test direction, not normalization.
        b=r['basis'];xs=task['variables'];u=S.Matrix([S.Rational(expected.get(x,0)) for x in xs]);v=S.Matrix([S.Rational(b[0].get(x,0)) for x in xs]) if len(b)==1 else S.zeros(len(xs),1);ok=len(b)==1 and v!=S.zeros(len(xs),1) and S.Matrix.hstack(u,v).rank()==1
    R.append(dict(name=name,type='operator',ok=bool(ok),task=task,expected=expected,result=r));print(name,ok,r,flush=True)

# Negative controls
for name,task in [('wrong_addition',dict(op='expand',expression='m+current')),('unsafe_division',dict(op='expand',expression='1/v')),('dimensionful_exponential',dict(op='expand',expression='exp(t)')),('dimensionful_log',dict(op='expand',expression='log(m)')),('invalid_sqrt',dict(op='expand',expression='sqrt(v)')),('invalid_limit',dict(op='limit',expression='1/r',variable='r',point='0',direction='-')),('bad_substitution',dict(op='substitute',expression='m*v**2/2',variable='v',value='current')),('negative_positive_substitution',dict(op='substitute',expression='m*v**2/2',variable='m',value='-Mbody')),('unsafe_syntax',dict(op='expand',expression='__import__("os")')),('bad_laplacian',dict(op='laplacian',expression='x**2',variables=['x','t']))]:
    try:r=run_operator(C,task);ok=False
    except (ValueError,KeyError,S.PolynomialError,TypeError,SyntaxError) as e:r={'rejected':str(e)};ok=True
    R.append(dict(name=name,type='negative',ok=ok,result=r));print(name,ok,flush=True)
for name,task in [('missing_law_conditions',{**p,'assumptions':['ohmic_resistor']}),('excluded_law',{**p,'exclude_laws':['C01']}),('no_energy_from_unrelated_laws',dict(target='photon_E',known=['current'],domains=['circuits','quantum'],assumptions=['ohmic_resistor','single_photon']))]:
    r=derive(C,task);ok=r['status']=='UNKNOWN';R.append(dict(name=name,type='negative',ok=ok,task=task,result=r));print(name,ok,flush=True)
for name,change in [('tampered_expression',{'expression':'resistance*current'}),('tampered_catalog',{'catalog_sha256':'bad'}),('tampered_trace',{'steps':[{'op':'law','id':'Q01'}],'final':0})]:
    z={**a,**change};ok=not audit(C,p,z);R.append(dict(name=name,type='negative',ok=ok));print(name,ok,flush=True)
summary={kind:dict(passed=sum(x['ok'] for x in R if x['type']==kind),total=sum(x['type']==kind for x in R)) for kind in ['derivation','operator','negative']}
print('SUMMARY',summary,flush=True)
files=['catalog_engine.py','operators.py','catalog.json','benchmark_catalog.py','run_catalog.py']; hashes={x:hashlib.sha256(Path(x).read_bytes()).hexdigest() for x in files}
Path('results_0_4.json').write_text(json.dumps(dict(version=VERSION,scope='curated development smoke panel',summary=summary,sha256=hashes,cases=R),ensure_ascii=False,indent=2)+'\n')
