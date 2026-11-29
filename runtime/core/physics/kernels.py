"""Restricted, explicit physics tasks. Every claim retains its model assumptions."""
import itertools,json,math,random,subprocess,sys,shutil,hashlib,importlib.util
from pathlib import Path
import numpy as np
import sympy as s
ROOT=Path(__file__).resolve().parent

def matrix_words():
    p=dict(zip('IXYZ',(s.eye(2),s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-s.I],[s.I,0]]),s.diag(1,-1))))
    return {a+b:s.kronecker_product(A,B) for a,A in p.items() for b,B in p.items()}

def lorentz(spec,work):
    u,t,x=s.symbols('u t x',real=True)
    # Rational rapidity parameter: |u|<1, beta=2u/(1+u²), gamma=(1+u²)/(1-u²).
    L=s.Matrix([[1+u*u,-2*u],[-2*u,1+u*u]])/(1-u*u)
    eta=s.diag(-1,1); delta=(L.T*eta*L-eta).applyfunc(s.factor)
    assert delta==s.zeros(2)
    # Generate exponent candidates and reject on exact rational witnesses.
    exponents=[s.Rational(k,2) for k in range(-4,5)]
    beta=s.Rational(3,5); accepted=[]; rejected=[]
    for q in exponents:
        f=(1-beta**2)**q; residual=s.simplify(f*f*(1-beta**2)-1)
        (accepted if residual==0 else rejected).append(str(q))
    return dict(status='EXACT_CONDITIONAL',claim='Lorentz metric invariance and exponent selection in supplied ansatz',certificate={'u_domain':'-1<u<1','exponents':list(map(str,exponents)),'accepted':accepted,'rejected':rejected,'identity_numerators':[str(s.cancel(v).as_numer_denom()[0]) for v in delta]},assumptions=['1+1 inertial coordinates','c=1','linear symmetric boost ansatz','Minkowski metric (-,+)'],metrics={'candidates':len(exponents),'accepted':len(accepted)})

def schwarzschild(spec,work):
    t,r,theta,phi=s.symbols('t r theta phi',real=True);M=s.symbols('M',positive=True)
    eps=s.Rational(str(spec.get('epsilon','0'))); f=1-2*M/r+eps*M*M/r**2
    g=s.diag(-f,1/f,r*r,r*r*s.sin(theta)**2);gi=g.inv();coords=[t,r,theta,phi]
    G={}
    for a,b,c in itertools.product(range(4),repeat=3):
        G[a,b,c]=s.simplify(sum(gi[a,d]*(s.diff(g[d,c],coords[b])+s.diff(g[d,b],coords[c])-s.diff(g[b,c],coords[d])) for d in range(4))/2)
    Ric=s.zeros(4)
    for a,b in itertools.product(range(4),repeat=2):
        Ric[a,b]=s.simplify(sum(s.diff(G[c,a,b],coords[c])-s.diff(G[c,a,c],coords[b])+sum(G[c,c,d]*G[d,a,b]-G[c,b,d]*G[d,a,c] for d in range(4)) for c in range(4)))
    vacuum=Ric==s.zeros(4)
    witness=[[str(v.subs({r:5,M:1,theta:s.pi/2})) for v in list(Ric.row(i))] for i in range(4)]
    return dict(status='EXACT_CONDITIONAL' if vacuum else 'COUNTEREXAMPLE_IN_MODEL',claim='Vacuum Ricci tensor of specified static spherical metric',certificate={'epsilon':str(eps),'ricci':[[str(v) for v in Ric.row(i)] for i in range(4)],'witness_r5_M1':witness,'vacuum':vacuum},assumptions=['specified metric ansatz','r>2M, M>0, 0<theta<pi','vacuum Einstein equation without Lambda','nonzero Ricci may require matter; not a disproof of general relativity'],metrics={'nonzero_components':sum(v!=0 for v in Ric)})

def dirac(spec,work):
    words=matrix_words();names=[k for k in words if k!='II'];z=s.zeros(4)
    sets=[q for q in itertools.combinations(names,4) if all(words[a]*words[b]+words[b]*words[a]==z for a,b in itertools.combinations(q,2))]
    if 'alpha' in spec:
        selected=spec['alpha']+[spec['beta']]
        if len(selected)!=4 or not all(k in words for k in selected):raise ValueError('invalid YM54 bridge')
    else:selected=list(sets[0])
    px,py,pz,m,c=s.symbols('px py pz m c',real=True)
    A=[words[k] for k in selected];H=c*(px*A[0]+py*A[1]+pz*A[2])+m*c*c*A[3]
    square=(H*H-(c*c*(px*px+py*py+pz*pz)+m*m*c**4)*s.eye(4)).applyfunc(s.simplify)
    assert square==z
    # Rational finite 1+1 example: unshifted H=3X+4Z has energies ±5.
    # Shifting by 5I gives a finite two-state gap of 10, no field-theory gap claim.
    (work/'dirac.op').write_text('p op auto-gap 2 10\n9 3\n3 1\n')
    return dict(status='EXACT_CONDITIONAL',claim='Dirac Clifford factorization from Pauli candidate library',certificate={'words':selected,'searched':math.comb(15,4),'anticommuting_sets':len(sets),'operator_file':'dirac.op','operator_sha256':hashlib.sha256((work/'dirac.op').read_bytes()).hexdigest()},assumptions=['free Hermitian first-order Hamiltonian','supplied Pauli tensor grammar','natural units for finite native example','finite 2x2 gap is not the Yang-Mills gap'],metrics={'candidate_sets':1365,'valid_sets':len(sets)})

def bell(spec,work):
    W=matrix_words();X=s.Matrix([[0,1],[1,0]]);Z=s.diag(1,-1)
    A0=Z;A1=X;B0=(Z+X)/s.sqrt(2);B1=(Z-X)/s.sqrt(2)
    B=s.kronecker_product(A0,B0+B1)+s.kronecker_product(A1,B0-B1)
    bound=(8*s.eye(4)-B*B).applyfunc(s.simplify)
    assert all(v>=0 for v in bound.eigenvals())
    (work/'bell.op').write_text('p op psd 4\n'+'\n'.join(' '.join(str(v) for v in bound.row(i)) for i in range(4))+'\n')
    psi=s.Matrix([1,0,0,1])/s.sqrt(2);value=s.simplify((psi.T*B*psi)[0])
    local=[a*b+a*d+c*b-c*d for a,c,b,d in itertools.product([-1,1],repeat=4)]
    # Non-selective remote projective measurement; compare reduced Alice state.
    rho=psi*psi.T;no_signal=[]
    for axis in [X,Z,(X+Z)/s.sqrt(2)]:
        out=s.zeros(4)
        for sign in [-1,1]:
            K=s.kronecker_product(s.eye(2),(s.eye(2)+sign*axis)/2);out+=K*rho*K.H
        partial=s.Matrix(2,2,lambda i,j:sum(out[2*i+k,2*j+k] for k in range(2)))
        no_signal.append(partial.applyfunc(s.simplify)==s.eye(2)/2)
    return dict(status='EXACT_CONDITIONAL',claim='CHSH finite quantum correlations and no-signalling controls',certificate={'local_values':local,'quantum':str(value),'square_eigenvalues':[0,8],'no_signalling':no_signal,'operator_file':'bell.op','operator_sha256':hashlib.sha256((work/'bell.op').read_bytes()).hexdigest()},assumptions=['two qubits and specified projectors','Born rule','non-selective remote measurement','local hidden-variable bound also assumes measurement independence'],metrics={'local_bound':max(local),'quantum_value':float(value),'no_signalling_controls':sum(no_signal)})

def evolution(spec,work):
    from scipy.sparse import diags,eye
    from scipy.sparse.linalg import splu
    N=int(spec.get('N',64));N=min(max(32,N),512);L=24.;T=.4;h=L/N;x=np.arange(N)*h-L/2
    psi=np.exp(-x*x/2+1j*.7*x);psi/=np.linalg.norm(psi)
    lap=diags([np.ones(N-1),-2*np.ones(N),np.ones(N-1)],[-1,0,1],format='lil')/h**2;lap[0,-1]=lap[-1,0]=1/h**2
    H=(-.5*lap).tocsc();steps=N;dt=T/steps;I=eye(N,format='csc');solve=splu(I+1j*dt*H/2);right=I-1j*dt*H/2
    y=psi.copy()
    for _ in range(steps):y=solve.solve(right@y)
    k=2*np.pi*np.fft.fftfreq(N,d=h);ref=np.fft.ifft(np.fft.fft(psi)*np.exp(-.5j*k*k*T))
    err=float(np.linalg.norm(y-ref));drift=float(abs(np.linalg.norm(y)-1));energy=float(abs(np.vdot(y,H@y)-np.vdot(psi,H@psi)))
    np.savez(work/'evolution.npz',initial=psi,final=y,reference=ref,N=N,L=L,T=T)
    return dict(status='NUMERICAL_CHECK',claim='Periodic free Schrodinger evolution: finite differences vs Fourier evolution',certificate={'N':N,'file':'evolution.npz','sha256':hashlib.sha256((work/'evolution.npz').read_bytes()).hexdigest(),'error':err,'norm_drift':drift,'energy_drift':energy},assumptions=['free nonrelativistic scalar wavefunction','periodic finite box','dimensionless hbar=m=1','grid convergence is numerical evidence'],metrics={'N':N,'error':err,'norm_drift':drift,'energy_drift':energy},suggested_refinement=N*2 if err>float(spec.get('tolerance',1e-4)) and N<256 else None)

def limits(spec,work):
    p,m,c=s.symbols('p m c',positive=True);E=s.sqrt(m*m*c**4+p*p*c*c)
    lim=s.limit((E-m*c*c)/p**2,p,0)
    assert lim==1/(2*m)
    return dict(status='EXACT_CONDITIONAL',claim='Nonrelativistic limit of positive free relativistic energy',certificate={'kinetic_coefficient':str(lim),'series':str(s.series(E-m*c*c,p,0,6))},assumptions=['m>0,c>0','p/(mc) tends to zero','positive energy branch'],metrics={'leading_power':2})

def measurements(spec,work):
    # Rounded published summaries; NOT raw data or new experimental validation.
    gamma=29.327;sg=.004;tau=2.19711;st=.00008;y=64.419;sy=.058
    pred=gamma*tau;sig=math.sqrt(sy*sy+(tau*sg)**2+(gamma*st)**2);z=(y-pred)/sig
    return dict(status='PUBLISHED_DATA_COMPARISON',claim='Published muon lifetime and CHSH summaries',certificate={'muon':{'gamma':gamma,'sigma_gamma':sg,'rest_us':tau,'sigma_rest_us':st,'observed_us':y,'sigma_observed_us':sy,'predicted_us':pred,'residual_z':z},'bell':{'S':2.42,'sigma':.20,'trials':245,'local_bound':2,'published_p':.039}},assumptions=['historical rounded summary values','independent errors assumed for descriptive muon residual','no raw-event likelihood recomputation','Bell local bound differs from imperfect-device quantum prediction'],metrics={'muon_residual_z':z,'bell_excess_over_local':.42},sources=['https://doi.org/10.1038/268301a0','https://cds.cern.ch/record/133509/files/cer-000044091.pdf','https://arxiv.org/html/1508.05949v1'])

LEGACY={
 'ym54':('YM54',['discover54.py'],['summary54.json']),
 'ym86':('.',['vacuum86.py','gap_shift86.py','cert84.py'],['results86.json','gap_shift86.json']),
 'carnot':('.',['drnas_carnot01.py','drnas_carnot01_verify.py','drnas_carnot02.py','drnas_carnot03.py','drnas_carnot23_verify.py'],['drnas_carnot01_results.json','drnas_carnot01_verification.json','drnas_carnot02_results.json','drnas_carnot03_results.json','drnas_carnot23_verification.json']),
 'dg5':('dg5',['dg5.py','refine.py'],['results.json','refinement.json']),
 'k07':('DRNAS_K07',['logicki_izvor.py'],['rezultati_K07.json']),
}

def legacy(spec,work):
    key=spec['module'];src=ROOT/'vendor'/key;dst=work/'legacy';shutil.copytree(src,dst)
    # Verify every vendored byte before running, never execute arbitrary archive files.
    manifest=json.loads((ROOT/'vendor_provenance.json').read_text())
    for item in manifest:
        if item['module']==key and hashlib.sha256((ROOT/item['vendored_path']).read_bytes()).hexdigest()!=item['sha256']:raise ValueError('vendored source changed')
    if key=='rc5':
        sys.path.insert(0,str(dst));import rc5
        mem=json.loads((dst/'memory.json').read_text());task=rc5.task(np.random.default_rng(81736));method=rc5.choose(task,mem);design,calls=rc5.candidates(task,[method])[method];u,p,n=rc5.evaluate(task,design)
        result={'selected_method':method,'utility':u,'power':p,'positive_scenarios':n,'dp_calls':calls,'training_examples':len(mem)}
        (work/'replay_results.json').write_text(json.dumps(result,indent=2));return dict(status='ARCHIVE_REPLAY',claim='RC5 frozen policy first archived test case replay',certificate={'module':key,'results':'replay_results.json','source_files':sum(x['module']==key for x in manifest)},assumptions=['synthetic atmospheric scenarios','one known held-out case replayed','not a new holdout or material validation'],metrics=result)
    sub,scripts,outputs=LEGACY[key];cwd=dst/sub;steps=[]
    # Remove generated outputs so archived outputs cannot masquerade as fresh results.
    expected={name:json.loads((cwd/name).read_text()) for name in outputs if (cwd/name).exists()}
    for name in outputs:(cwd/name).unlink(missing_ok=True)
    for script in scripts:
        p=subprocess.run([sys.executable,script],cwd=cwd,capture_output=True,text=True)
        (work/(script+'.log')).write_text(p.stdout+p.stderr)
        if p.returncode:raise RuntimeError(script+' failed: '+p.stderr[-1000:])
        steps.append(script)
    result={name:json.loads((cwd/name).read_text()) for name in outputs}
    # Exact structure/core metrics only; timing and platform-dependent floats excluded.
    checks={}
    if key=='ym54':checks={'kg_coefficients':result['summary54.json']['KG']['terms']==expected['summary54.json']['KG']['terms'],'dirac_sets':result['summary54.json']['Dirac']['anticommuting_sets']==30}
    if key=='ym86':checks={'stress_rank':result['results86.json']['stress_constraints']['rank']==9,'null_rank':result['results86.json']['identifiability']['rank']==4}
    if key=='dg5':checks=result['results.json']['checks']
    (work/'replay_results.json').write_text(json.dumps(result,indent=2))
    return dict(status='ARCHIVE_REPLAY',claim=key+' original source replay',certificate={'module':key,'scripts':steps,'results':'replay_results.json','checks':checks,'source_files':sum(x['module']==key for x in manifest)},assumptions=['original archived premises apply','replayed assertions are not an independent formal proof','no new data; source unchanged'],metrics={'scripts_executed':len(steps),'checks_pass':all(checks.values())})

def core_gap(spec,work):
    core=ROOT.parent;src=Path(spec['source']);data=src.read_bytes()
    if hashlib.sha256(data).hexdigest()!=spec['sha256']:raise ValueError('source bridge hash mismatch')
    shutil.copy2(src,work/'input.op')
    p=subprocess.run([sys.executable,str(core/'run.py'),str(work/'input.op'),str(work/'gap.cert'),'--seconds','5','--audit-seconds','5'],capture_output=True,text=True)
    (work/'core.log').write_text(p.stdout+p.stderr)
    if p.returncode not in [0,10,20,30]:raise RuntimeError(p.stdout[-1000:]+p.stderr[-1000:])
    data=json.loads(p.stdout);ok=data.get('status')=='PROVED'
    return dict(status='CORE_VERIFIED' if ok else 'UNKNOWN',claim=spec.get('claim','Native CORE finite operator certificate'),certificate={'native':data,'input':'input.op','proof':'gap.cert','source_sha256':spec['sha256']},assumptions=['finite rational real symmetric matrix','operator-specific semantics encoded in the checked input','native verifier contract, not a continuum field-theory claim'],metrics={'accepted':ok})

# JSON expression grammar avoids eval/sympify of user strings.
def expression(node,variables,depth=0):
    if depth>20:raise ValueError('expression depth limit')
    if isinstance(node,int):return s.Integer(node)
    if isinstance(node,str):
        if node in variables:return variables[node]
        from fractions import Fraction
        q=Fraction(node)
        if len(node)>100:raise ValueError('rational too long')
        return s.Rational(q.numerator,q.denominator)
    if not isinstance(node,dict) or len(node)!=1:raise ValueError('invalid expression')
    op,args=next(iter(node.items()))
    if not isinstance(args,list) or not 1<=len(args)<=12:raise ValueError('invalid operands')
    a=[expression(v,variables,depth+1) for v in args]
    if op=='add':return s.Add(*a)
    if op=='mul':return s.Mul(*a)
    if op=='pow' and len(a)==2 and a[1].is_Integer and abs(a[1])<=8:return a[0]**a[1]
    raise ValueError('supported grammar: add,mul,pow with bounded integer power')

def hypothesis(spec,work):
    vars=spec.get('variables',[])
    if len(vars)>8 or len(set(vars))!=len(vars) or any(not isinstance(v,str) or not v.isidentifier() for v in vars):raise ValueError('invalid variables')
    V={v:s.Symbol(v,real=True) for v in vars};lhs=expression(spec['lhs'],V);rhs=expression(spec['rhs'],V);raw=lhs-rhs
    num,den=s.together(raw).as_numer_denom();poly=s.Poly(num,*V.values()) if V else None
    exact=s.expand(num)==0;witness=None;rng=random.Random(spec.get('seed',72611))
    domains=spec.get('domains',{v:[-5,5] for v in V})
    if set(domains)!=set(V):raise ValueError('one domain per variable required')
    for interval in domains.values():
        if not isinstance(interval,list) or len(interval)!=2 or not all(isinstance(x,int) for x in interval) or interval[0]>interval[1] or max(map(abs,interval))>10**6:raise ValueError('integer closed sampling interval required')
    if not exact:
        for _ in range(256):
            sub={V[k]:s.Integer(rng.randint(*domains[k])) for k in V}
            if den.subs(sub)==0:continue
            val=raw.subs(sub)
            if val.is_finite and val!=0:witness={'values':{str(k):str(v) for k,v in sub.items()},'residual':str(val)};break
    return dict(status='EXACT_CONDITIONAL' if exact else ('COUNTEREXAMPLE_IN_MODEL' if witness else 'UNKNOWN'),claim='User-supplied rational-expression identity',certificate={'spec':spec,'polynomial_zero':exact,'witness':witness,'denominator':str(den)},assumptions=['rational expression grammar','all original denominators must be nonzero','declared sample intervals apply to witnesses; exact identity is algebraic'],metrics={'witness_found':witness is not None})

KERNELS={'lorentz':lorentz,'schwarzschild':schwarzschild,'dirac':dirac,'bell':bell,'evolution':evolution,'limits':limits,'measurements':measurements,'legacy':legacy,'core_gap':core_gap,'hypothesis':hypothesis}

def run(spec,work):
    if spec['kind'] not in KERNELS:raise ValueError('unsupported task kind')
    return KERNELS[spec['kind']](spec,work)

def dimensions(spec,work):
    names=spec['names'];vectors=spec['dimensions'];target=spec['target']
    if not 1<=len(names)<=12 or len(names)!=len(vectors) or not 1<=len(target)<=8 or any(len(v)!=len(target) for v in vectors):raise ValueError('dimension shape')
    if any(type(v) is not int or abs(v)>20 for row in vectors for v in row) or any(type(v) is not int or abs(v)>20 for v in target):raise ValueError('bounded integer dimensions and target only')
    D=s.Matrix(vectors).T;y=s.Matrix(target)
    if any(not v.is_Integer or abs(v)>20 for v in D):raise ValueError('bounded integer dimensions only')
    try:
        sol,params=D.gauss_jordan_solve(y);sol=sol.subs({v:0 for v in params});possible=True
    except ValueError:sol=None;possible=False
    null=D.nullspace()
    return dict(status='EXACT_CONDITIONAL',claim='Dimensional monomial compatibility; not identification of a physical law',certificate={'names':names,'dimensions':vectors,'target':target,'solution':list(map(str,sol)) if sol is not None else None,'nullspace':[list(map(str,v)) for v in null],'rank':D.rank(),'possible':possible},assumptions=['listed base units','monomial grammar','normalization constants not inferred'],metrics={'rank':D.rank(),'dimensionless_directions':len(null),'possible':possible})

def identifiability(spec,work):
    raw=spec['matrix'];A=s.Matrix([[s.Rational(str(v)) for v in row] for row in raw])
    if not 1<=A.rows<=64 or not 1<=A.cols<=12:raise ValueError('matrix size')
    ns=A.nullspace();suggest=[]
    for row in spec.get('measurement_menu',[])[:64]:
        b=s.Matrix([[s.Rational(str(v)) for v in row]])
        if b.cols!=A.cols:raise ValueError('measurement width')
        suggest.append({'row':row,'rank':A.col_join(b).rank()})
    return dict(status='EXACT_CONDITIONAL',claim='Identifiability of specified linear observation map',certificate={'matrix':raw,'rank':A.rank(),'nullspace':[list(map(str,v)) for v in ns],'suggestions':suggest},assumptions=['given linear forward model','hypothetical added rows may not be experimentally available','non-identifiability is model-specific'],metrics={'rank':A.rank(),'unknowns':A.cols,'unidentified_directions':len(ns)})

def infer(spec,work):
    train=spec['train'];hold=spec['holdout'];maxd=int(spec.get('max_degree',4))
    if not 1<=len(train)<=128 or not 1<=len(hold)<=128 or not 0<=maxd<=6:raise ValueError('bounded univariate search')
    tr=[(s.Rational(str(x)),s.Rational(str(y))) for x,y in train];ho=[(s.Rational(str(x)),s.Rational(str(y))) for x,y in hold]
    if set(x for x,y in tr)&set(x for x,y in ho):raise ValueError('training/holdout x overlap')
    tried=[];co=None
    for d in range(maxd+1):
        A=s.Matrix([[x**i for i in range(d+1)] for x,y in tr]);b=s.Matrix([y for x,y in tr]);tried.append(d)
        if A.rank()!=d+1:continue
        try:
            co=A.gauss_jordan_solve(b)[0];break
        except ValueError:continue
    if co is None:return dict(status='UNKNOWN',claim='No exact polynomial in supplied degree budget',certificate={'spec':spec,'degrees':tried,'coefficients':None},assumptions=['finite supplied dataset','exact rational interpolation'],metrics={'candidates':len(tried)})
    errors=[s.simplify(sum(c*x**i for i,c in enumerate(co))-y) for x,y in ho]
    return dict(status='CONDITIONAL_CANDIDATE',claim='Lowest-degree exact training fit, evaluated on withheld supplied x values',certificate={'spec':spec,'degrees':tried,'coefficients':list(map(str,co)),'holdout_residuals':list(map(str,errors))},assumptions=['bounded supplied polynomial grammar','data provenance and physics are external premises','zero holdout error is not a theorem or independent measurement'],metrics={'degree':len(co)-1,'train_points':len(tr),'holdout_points':len(ho),'holdout_max_abs':float(max(map(abs,errors)))})

KERNELS.update(dimensions=dimensions,identifiability=identifiability,infer=infer)

def energy_inverse(spec,work):
    from energy_inverse import search
    return search(spec,work)

KERNELS.update(energy_inverse=energy_inverse)

def causality(spec,work):
    from causality import run as test_causality
    return test_causality(spec,work)

KERNELS.update(causality=causality)

def component(spec,work):
    from component_runtime import run as run_component
    return run_component(spec,work)

KERNELS.update(component=component)
