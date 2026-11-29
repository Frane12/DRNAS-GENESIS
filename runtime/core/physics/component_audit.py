"""Acceptance for reviewed component adapters; claims retain their original scope."""
from pathlib import Path
from fractions import Fraction as F
import csv,hashlib,itertools,json,math
import numpy as np
import sympy as s
from component_registry import ROOT,lookup

def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def check(spec,result,work):
    entry,ad=lookup(spec['component']);c=result['certificate'];p=c['products'];checks=[]
    checks += [result['status']=='ARCHIVE_REPLAY',c['component']==spec['component'],c['archive_sha256']==entry['sha256']==digest(ROOT/entry['archive']),c['source_library_version']==entry['version_id'],set(p)==set(ad['products']),len(c['steps'])==len(ad['steps'])]
    for a,b in zip(c['steps'],ad['steps']):checks += [a['argv']==b['argv'],a['returncode']==0]
    for name,meta in p.items():
        expected=str(Path('replay')/ad['cwd']/name)
        path=(work/meta['path']).resolve()
        if meta['path']!=expected or not path.is_relative_to(work.resolve()):
            return {'accepted':False,'checks':len(checks)+1,'failed_indices':[len(checks)],'scope':'Product path outside the registered component output'}
        checks += [digest(path)==meta['sha256'],path.stat().st_size==meta['bytes']]
    def path(n):return work/p[n]['path']
    def read(n):return json.loads(path(n).read_text())
    def array(n):return np.genfromtxt(path(n),delimiter=',',names=True)
    def csvrows(n):return list(csv.DictReader(path(n).open()))
    kind=ad['audit'];scope='Source-pinned replay, fresh outputs, independent adapter checks; not new physical validation'
    if kind=='generator':
        d=read('results.json');L=s.Matrix([[1,-1,0],[-1,2,-1],[0,-1,1]]);I=s.eye(3)
        vectors={v for v in itertools.product(range(-2,3),repeat=3) if any(v) and math.gcd(*v)==1 and next(x for x in v if x)>0}
        checks += [d['candidate_count']==49,len(d['candidates'])==49,{tuple(r['w']) for r in d['candidates']}==vectors]
        k,g,drag=s.symbols('k g d',positive=True);Q=s.Matrix(s.symbols('q1:4',real=True));V=s.Matrix(s.symbols('v1:4',real=True));passed=[]
        for row in d['candidates']:
            w=s.Matrix(row['w']);lam=(w.T*L*w)[0]/w.dot(w);eigen=L*w==lam*w
            checks.append((row['status'] in ['CONSERVED','DISSIPATIVE'])==eigen)
            if not eigen:continue
            omega=k+g*lam;beta=drag*lam;E=s.expand((omega*w.dot(Q)**2+w.dot(V)**2)/2)
            checks += [row['omega_squared']==str(omega),row['beta']==str(beta),row['expression']==str(E),row['derivative']==str(-beta*w.dot(V)**2),row['status']==('CONSERVED' if lam==0 else 'DISSIPATIVE')];passed.append(w)
        weights=[s.Rational(x) for x in d['weights']];mix=sum((a*w*w.T for a,w in zip(weights,passed)),s.zeros(3))
        checks += [len(passed)==d['accepted']==3,d['conserved']==1,len(weights)==3,all(a>0 for a in weights),mix==I,d['holdout_states']==4096,max(d['max_derivative_error'],d['max_decomposition_error'],d['max_balance_error'])<1e-8]
        H=s.diag(2*I+3*L,I);expected='p op psd 6\n'+'\n'.join(' '.join(str(v) for v in H.row(i)) for i in range(6))+'\n'
        checks += [(work/c['operator_file']).read_text()==expected,digest(work/c['operator_file'])==c['operator_sha256']]
        trajectory=array('trajectory.csv');checks += [len(trajectory)==201,np.max(abs(trajectory['E0']+trajectory['E1']+trajectory['E2']-trajectory['total']))<1e-12,np.ptp(trajectory['E2'])<1e-10,np.max(np.diff(trajectory['total']))<1e-10]
        scope='Exact independent eigenvector/quadratic reconstruction plus trajectory checks; native PSD proof is a separate follow-up'
    elif kind=='mechanism':
        d=read('audit.json');rows=csvrows('results.csv');best=min(rows,key=lambda r:(-float(r['work_J']),float(r['peak_spring_N'])))
        a,k=float(best['a']),float(best['k_N_m']);energy=9.6*math.atan(a)/(math.atan(a)+a/(1+a*a));travel=math.sqrt(2*energy/k)
        checks += [int(best['family'])==0,abs(d['a']-a)<1e-13,d['k']==k,abs(d['work_J']-energy)<1e-11,abs(d['quadrature_J']-energy)<1e-11,d['tolerance_cases']==9,d['fine_grid_points']==100001,d['min_radius_finite_diff_m']>=.012]
        tol=csvrows('tolerances.csv');checks.append(len(tol)==9)
        for t in tol:
            ks,ys=float(t['k_scale']),float(t['profile_scale']);force=96*ks*ys**2;normal=math.hypot(k*ks*travel*ys,force);angle=math.degrees(math.atan(ys*travel/.1*math.sqrt(a/math.atan(a))))
            checks += [abs(float(t['force_N'])-force)<1e-9,abs(float(t['normal_N'])-normal)<1e-9,abs(float(t['angle_deg'])-angle)<1e-9,force<=100,normal<=450,angle<=40,1000*travel*ys<=60,k*ks*travel*ys<=400]
        checks.append(len(csvrows('cam_profile.csv'))==201)
        scope='Independent work/tolerance arithmetic and winner selection; curvature sampled, not certified manufacturing geometry'
    elif kind=='thermal':
        d=read('results.json');v=read('verification.json');h=array('holdout.csv')
        checks += [d['designs']==1176,d['holdout']==512,len(h)==512,v['scenarios']==512,v['scalar_subsystems']==1024,v['max_net_error_W']<1e-9,v['max_water_error_L_day']<1e-8,v['max_heat_residual_W']<1e-8,v['carnot_violations']==0,v['max_fraction_of_carnot']<=1,v['min_cold_K']>273.15,abs(d['zero_control_gross_W'])<1e-18]
        stat=d['winners']['all']['holdout'];checks += [abs(np.mean(h['winner_net_W'])-stat['mean_W'])<1e-12,abs(np.quantile(h['winner_net_W'],.1)-stat['p10_W'])<1e-12]
        scope='Fresh original vector/scalar coupled-root cross-check and summary recomputation; synthetic scenarios only'
    elif kind=='repair':
        d=read('summary.json');phase=read('phase_summary.json');checks += [d['symbolic_difference']=='0',phase['symbolic_squared_difference']=='0',phase['winner']['mean']=='geometric',phase['winner']['indices']==[0,2],phase['holdout_n']==4096,phase['passed']==4096]
        for name in ['symmetric','asymmetric','loss_and_asymmetry']:
            a=array('holdout_'+name+'.csv');X,Z,A,H=[a[k] for k in ['x','z','attenuation','phase']];den=(1+Z)*np.cosh(A+1j*H)+(X+Z/X)*np.sinh(A+1j*H);reference=4*Z/abs(den)**2
            checks += [len(a)==2048,np.max(abs(a['predicted']-reference))<1e-9,np.max(abs(a['predicted']-a['observed']))<1e-9,d['holdouts'][name]['passes']==2048]
        for name in ['incoherent','complex_characteristic_impedance']:
            a=array('holdout_'+name+'.csv');checks += [np.max(abs(a['predicted']-a['observed']))>1e-2,d['holdouts'][name]['passes']<2048]
        a=array('holdout_phase_averaged.csv');X,Z,A=[a[k] for k in ['x','z','attenuation']];r1=((X-1)/(X+1))**2;r2=((Z-X)/(Z+X))**2;e=np.exp(-2*A);ref=(1-r1)*(1-r2)*e/(1-r1*r2*e**2)
        checks += [len(a)==4096,np.max(abs(a['predicted']-ref))<1e-9]
    elif kind=='conversion':
        d=read('summary.json');b=read('bypass_summary.json');a=array('holdout.csv');ref=(a['gamma']-a['lambda']/2)*a['RA']*a['RB']/(a['RA']+a['RB'])*(a['IA']-a['IB'])**2-a['p']
        checks += [d['symbolic']=='0',len(a)==8192,np.max(abs(ref-a['actual']))<1e-10,np.max(abs(ref-a['predicted']))<1e-10,d['audit_n']==32,d['partitions_evaluated']==11888,d['audit_max_residual']<1e-8]
        sweep=array('bypass_sweep.csv');gain=sweep['dp_eta']/sweep['bypass_eta']-1
        checks += [len(sweep)==512,b['sweep_n']==512,np.min(gain)>-1e-9,np.max(abs(gain-sweep['relative_gain']))<1e-12,np.max(abs(np.quantile(gain,[0,.25,.5,.75,.9,1])-b['quantiles']))<1e-12]
    elif kind=='optics':
        d=read('summary.json');g=read('gaussian_summary.json');v=read('verification.json');rates=list(map(s.Rational,g['rates']));co=list(map(s.Rational,g['coefficients']));t=s.Symbol('t')
        checks += [d['input']==374,d['exact_matches']==13,d['unique_matched']==9,len(rates)==len(co)==5,sum(co)==1,sum(a*b for a,b in zip(rates,co))==0,sum(a*a*b for a,b in zip(rates,co))==-2]
        P=s.Poly(sum(a*b*t**int(4*a) for a,b in zip(rates,co)),t);rem=P
        for x in [0,1]:
            while rem.eval(x)==0:rem=rem.exquo(s.Poly(t-x,t))
        checks += [rem.count_roots(0,1)==0,P.eval(s.Rational(1,2))>0,v['exact_global_restoring'] is True,v['interior_roots']==0,v['independent_points']==5000]
    elif kind=='transfer':
        a=csvrows('audit.csv');checks += [len(a)==28,path('results.csv').read_bytes()==path('repeat.csv').read_bytes(),not any(x['status']=='REJECTED' for x in a)]
        checks += [sum(x['status']=='VERIFIED' for x in a if x['mode']=='baseline')==2,sum(x['status']=='VERIFIED' for x in a if x['mode']=='memory')==12]
        for row in a:
            if row['status']=='VERIFIED':checks += [row['ode']=='True',row['initial']=='True',row['fixture']=='True',int(row['holdout'])==128,float(row['max_error'])<1e-50]
        scope='Fresh original symbolic verifier and result consistency; fixed illustrative tasks, not a general solver comparison'
    elif kind=='recurrence':
        rows=csvrows('results.csv');cert=read('certificates.json');tasks={t['id']:t for t in read('tasks.json')};x,t=s.symbols('x t');checks += [len(rows)==11,len(cert)==9,sum(r['status']=='VERIFIED_BOUND' for r in rows)==9,sum(r['status'].startswith('UNKNOWN') for r in rows)==2]
        def coeff(expr,anchor):
            p=s.Poly(s.sympify(expr,locals={'x':x}).subs(x,t+s.Rational(anchor)),t);return [F(str(p.nth(i))) for i in range(max(0,int(p.degree()) if not p.is_zero else 0)+1)]
        for key,c0 in cert.items():
            task=tasks[key];order=c0['order'];degree=c0['degree'];R=F(c0['radius']);a=[coeff(v,c0['anchor']) for v in task['co']];f=coeff(task['rhs'],c0['anchor']);res=[]
            for b,raw in enumerate(c0['basis']):
                cs=list(map(F,raw));rr=[F(0)]*(degree+max(map(len,a))+1)
                checks += [len(cs)==degree+1,all(cs[j]*math.factorial(j)==int(b==j) for j in range(order))]
                for j,aj in enumerate(a):
                    for i in range(j,len(cs)):
                        val=cs[i]*math.prod(range(i-j+1,i+1))
                        for k,ak in enumerate(aj):rr[i-j+k]+=val*ak
                if b==order:
                    for i,v0 in enumerate(f):rr[i]-=v0
                checks.append(all(v0==0 for v0 in rr[:degree-order+1]));res.append(sum(abs(v0)*R**i for i,v0 in enumerate(rr)))
            norm=lambda p:sum(abs(v)*R**i for i,v in enumerate(p));low=abs(a[-1][0])-sum(abs(v)*R**i for i,v in enumerate(a[-1]) if i);L=max(F(1) if order>1 else F(0),sum(norm(aj) for aj in a[:-1])/low)
            bound=R/low*3**math.ceil(L*R)*(10*sum(res[:-1])+res[-1]);checks += [low>0,F(c0['leading_lower'])==low,F(c0['L'])==L,F(c0['exact_bound'])==bound,bound<F(1,10**10),c0['initial_derivative_cap']==10]
        scope='Independent exact Fraction residual and truncation-bound reconstruction; assumes initial derivative cap and polynomial ODE model'
    elif kind=='ew':
        d=read('results.json');co=d['coefficients'];A=co['A_DeltaAlpha_per_alpha'];B=co['B_EW1_without_DeltaAlpha_per_alpha'];C=co['C_reducible_per_alpha_squared'];q=d['target_free_partial'];z=d['mass_convention']['published_Z_example'];cp=z['running_mass']**2/(1+1j*z['width']/z['running_mass'])
        checks += [abs(C-(A*A+2*A*B))<1e-12,abs(q['shift']-(q['with_reducible_inverse']-q['K11_inverse']))<1e-12,abs(z['pole_mass']**2-cp.real)<1e-10,d['conditional_fit_audit']['included_in_inference'] is False]
        for row in q['synthetic_scaling']:checks.append(abs(row['reducible']-row['alpha']**2*C)<1e-14)
        m=d['mass_convention'];checks.append(abs(1+m['delta_pole_algebraically_equivalent']-(1+m['delta_running_partial'])*m['Kpole_over_Krunning'])<1e-14)
        scope='Arithmetic/convention audit of a partial archived EW calculation; inherited QCD input not recomputed, no full theory-error claim'
    else:raise ValueError('unreviewed component audit')
    return {'accepted':bool(all(checks)),'checks':len(checks),'failed_indices':[i for i,x in enumerate(checks) if not x],'scope':scope}
