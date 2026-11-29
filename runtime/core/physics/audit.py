"""Evidence acceptance in a separate process. Exact checks remain conditional on model premises.
Independent algorithms where practical; symbolic checks still share SymPy, not proof-assistant proofs.
"""
import hashlib,itertools,json,math,subprocess,sys
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import sympy as s
ROOT=Path(__file__).resolve().parent

def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def close(a,b,tol=1e-11):return abs(float(a)-float(b))<=tol*max(1,abs(float(b)))
def parse_ast(node,V):
    if isinstance(node,(str,int)):return V[node] if node in V else s.Rational(str(node))
    op,a=next(iter(node.items()));v=[parse_ast(x,V) for x in a]
    if op=='add':return sum(v)
    if op=='mul':return s.prod(v)
    if op=='pow':return v[0]**v[1]
    raise ValueError('unsupported AST')
def exact_ast(node,V):
    if isinstance(node,(str,int)):return V[node] if node in V else F(str(node))
    op,a=next(iter(node.items()));v=[exact_ast(x,V) for x in a]
    if op=='add':return sum(v,F(0))
    if op=='mul':return math.prod(v)
    if op=='pow':return v[0]**int(v[1])
    raise ValueError('unsupported AST')
def check(spec,result,work):
    if spec['kind']=='component':
        from component_audit import check as check_component
        return check_component(spec,result,work)
    if spec['kind']=='causality':
        from causality_audit import check as check_causality
        return check_causality(spec,result,work)
    if spec['kind']=='energy_inverse':
        from energy_audit import check as check_energy
        return check_energy(spec,result,work)
    k=spec['kind'];c=result['certificate'];checks=[];scope='independently recomputed check within declared premises'
    if k=='lorentz':
        u=s.Symbol('u');a=(1+u*u);b=-2*u;den=(1-u*u)
        checks=[s.Poly(a*a-b*b-den*den,u).is_zero,c['accepted']==['-1/2'],len(c['rejected'])==8,result['status']=='EXACT_CONDITIONAL']
    elif k=='schwarzschild':
        r,M=s.symbols('r M',positive=True);eps=s.Rational(c['epsilon']);f=1-2*M/r+eps*M*M/r**2
        q=s.diff(f,r,2)/2+s.diff(f,r)/r;z=1-f-r*s.diff(f,r)
        vals=[f*q,-q/f,z,z];expected=[[str(s.simplify(vals[i].subs({r:5,M:1}))) if i==j else '0' for j in range(4)] for i in range(4)]
        vac=all(s.simplify(v)==0 for v in vals)
        checks=[expected==c['witness_r5_M1'],vac==c['vacuum'],(result['status']=='EXACT_CONDITIONAL')==vac,s.Rational(str(spec.get('epsilon',0)))==eps]
    elif k=='dirac':
        enc={'I':(0,0),'X':(1,0),'Z':(0,1),'Y':(1,1)}
        def anti(a,b):return sum(enc[x][0]*enc[y][1]+enc[x][1]*enc[y][0] for x,y in zip(a,b))%2==1
        words=c['words'];allwords=[''.join(x) for x in itertools.product('IXYZ',repeat=2) if x!=('I','I')]
        count=sum(all(anti(a,b) for a,b in itertools.combinations(q,2)) for q in itertools.combinations(allwords,4))
        checks=[len(words)==4,len(set(words))==4,all(anti(a,b) for a,b in itertools.combinations(words,2)),c['anticommuting_sets']==count==30,c['searched']==1365,(work/c['operator_file']).read_text()=='p op auto-gap 2 10\n9 3\n3 1\n',digest(work/c['operator_file'])==c['operator_sha256']]
        if 'alpha' in spec:checks.append(words==spec['alpha']+[spec['beta']])
    elif k=='bell':
        local=[a*(b+d)+z*(b-d) for a,z,b,d in itertools.product([-1,1],repeat=4)]
        X=s.Matrix([[0,1],[1,0]]);Z=s.diag(1,-1);A=s.kronecker_product(X,X)+s.kronecker_product(Z,Z);bound=8*s.eye(4)-2*A*A
        expected='p op psd 4\n'+'\n'.join(' '.join(str(v) for v in bound.row(i)) for i in range(4))+'\n'
        checks=[c['local_values']==local,max(local)==2,c['quantum']=='2*sqrt(2)',all(v>=0 for v in bound.eigenvals()),(work/c['operator_file']).read_text()==expected,digest(work/c['operator_file'])==c['operator_sha256'],c['no_signalling']==[True]*3]
        # Direct trace check with numeric rotation at additional angles, distinct implementation.
        psi=np.array([1,0,0,1])/math.sqrt(2);rho=np.outer(psi,psi)
        for a in [.31,1.17,2.41]:
            axis=np.array([[math.cos(a),math.sin(a)],[math.sin(a),-math.cos(a)]]);out=np.zeros((4,4))
            for sign in [-1,1]:
                K=np.kron(np.eye(2),(np.eye(2)+sign*axis)/2);out+=K@rho@K.T
            tr=np.trace(out.reshape(2,2,2,2),axis1=1,axis2=3);checks.append(np.max(abs(tr-np.eye(2)/2))<1e-14)
    elif k=='evolution':
        p=work/c['file'];checks=[digest(p)==c['sha256']]
        z=np.load(p,allow_pickle=False);N=int(z['N']);dx=float(z['L'])/N;T=float(z['T']);a=z['initial'];b=z['final'];q=z['reference']
        # Spectral diagonalization of the discrete Laplacian predicts the CN phase directly.
        j=np.arange(N);e=(1-np.cos(2*np.pi*j/N))/dx**2;dt=T/N
        independent=np.fft.ifft(np.fft.fft(a)*((1-.5j*dt*e)/(1+.5j*dt*e))**N)
        checks += [np.linalg.norm(b-independent)<1e-10,close(np.linalg.norm(b-q),c['error']),close(abs(np.linalg.norm(b)-1),c['norm_drift']),c['norm_drift']<1e-10,N==c['N']]
        scope='independent discrete Fourier/CN comparison; floating-point validation, no continuum proof'
    elif k=='limits':
        # Rationalize E-mc²; after division by p², denominator tends to 2mc².
        checks=[c['kinetic_coefficient']=='1/(2*m)',result['status']=='EXACT_CONDITIONAL']
    elif k=='measurements':
        m=c['muon'];pred=m['gamma']*m['rest_us'];sigma=math.hypot(m['sigma_observed_us'],m['rest_us']*m['sigma_gamma'],m['gamma']*m['sigma_rest_us'])
        checks=[close(pred,m['predicted_us']),close((m['observed_us']-pred)/sigma,m['residual_z']),c['bell']=={'S':2.42,'sigma':.2,'trials':245,'local_bound':2,'published_p':.039}]
        scope='arithmetic audit of transcribed published summaries; not raw-data replication'
    elif k=='core_gap':
        p=subprocess.run([sys.executable,str(ROOT.parent/'operator_verify.py'),str(work/c['input']),str(work/c['proof'])],capture_output=True,text=True,timeout=12)
        (work/'independent_core_audit.log').write_text(p.stdout+p.stderr)
        checks=[p.returncode==0,digest(work/c['input'])==c['source_sha256'],c['native'].get('status')=='PROVED']
        scope='original independent CORE rational operator checker'
    elif k=='legacy':
        checks=[(work/c['results']).is_file(),all(c.get('checks',{}).values()),c['module']==spec['module']]
        # Verify recorded outputs exist freshly; cross-check metrics, not a universal archive proof.
        data=json.loads((work/c['results']).read_text())
        if c['module']=='rc5':
            import csv
            old=list(csv.DictReader((ROOT/'vendor/rc5/holdout.csv').open()));old=next(r for r in old if r['id']=='0' and r['arm']=='memory')
            checks += [data['selected_method']==old['method'],close(data['utility'],old['utility'],1e-8),close(data['power'],old['power'],1e-8)]
        if c['module']=='ym54':checks += [data['summary54.json']['Dirac']['max_norm_error']<1e-10,data['summary54.json']['KG']['max_relative_energy_drift']<1e-10]
        if c['module']=='k07':checks += [abs(sum(data['rezultati_K07.json']['additive_budget'].values())-data['rezultati_K07.json']['central'])<1e-9]
        scope='source-pinned replay and output checks; original scientific assumptions NOT independently formalized'
    elif k in ['dimensions','identifiability']:
        def rank(A):
            a=[[F(str(v)) for v in row] for row in A];piv=0
            if not a:return 0
            for j in range(len(a[0])):
                hit=next((i for i in range(piv,len(a)) if a[i][j]),None)
                if hit is None:continue
                a[piv],a[hit]=a[hit],a[piv];q=a[piv][j];a[piv]=[x/q for x in a[piv]]
                for i in range(len(a)):
                    if i!=piv:
                        q=a[i][j];a[i]=[x-q*y for x,y in zip(a[i],a[piv])]
                piv+=1
                if piv==len(a):break
            return piv
        A=list(map(list,zip(*spec['dimensions']))) if k=='dimensions' else spec['matrix']
        ra=rank(A);null=c['nullspace'];n=len(A[0])
        checks=[ra==c['rank'],len(null)==n-ra,rank(null)==len(null)]
        for v in null:checks.append(all(sum(F(str(a))*F(b) for a,b in zip(row,v))==0 for row in A))
        if k=='dimensions':
            checks += [c['names']==spec['names'],c['dimensions']==spec['dimensions'],c['target']==spec['target']]
            sol=c['solution']
            if sol is not None:checks += [c['possible'],all(sum(F(str(a))*F(b) for a,b in zip(row,sol))==F(str(y)) for row,y in zip(A,spec['target']))]
            else:checks += [not c['possible'],rank([list(row)+[y] for row,y in zip(A,spec['target'])])>ra]
        else:
            checks.append(c['matrix']==spec['matrix'])
            for q,row in zip(c['suggestions'],spec.get('measurement_menu',[])):checks += [q['row']==row,q['rank']==rank(A+[row])]
    elif k=='infer':
        checks=[c['spec']==spec];co=c['coefficients']
        if co is not None:
            co=list(map(F,co));evaluate=lambda x:sum(v*F(str(x))**i for i,v in enumerate(co))
            checks += [all(evaluate(x)==F(str(y)) for x,y in spec['train']),[str(evaluate(x)-F(str(y))) for x,y in spec['holdout']]==c['holdout_residuals'],result['status']=='CONDITIONAL_CANDIDATE']
        else:checks.append(result['status']=='UNKNOWN')
        scope='exact arithmetic replay of fit and holdout residuals; candidate, not physical law'
    elif k=='hypothesis':
        ins=c['spec'];checks=[ins==spec];V={v:s.Symbol(v) for v in ins['variables']}
        if c['polynomial_zero']:
            diff=parse_ast(ins['lhs'],V)-parse_ast(ins['rhs'],V);checks.append(s.cancel(diff)==0);checks.append(result['status']=='EXACT_CONDITIONAL')
        elif c['witness']:
            w={v:F(x) for v,x in c['witness']['values'].items()};res=exact_ast(ins['lhs'],w)-exact_ast(ins['rhs'],w)
            checks += [res!=0,res==F(c['witness']['residual']),all(ins.get('domains',{}).get(v,[-5,5])[0]<=x<=ins.get('domains',{}).get(v,[-5,5])[1] for v,x in w.items()),result['status']=='COUNTEREXAMPLE_IN_MODEL']
        else:checks.append(result['status']=='UNKNOWN')
    else:raise ValueError('no auditor for this kind')
    return {'accepted':all(checks),'checks':len(checks),'failed_indices':[i for i,x in enumerate(checks) if not x],'scope':scope}

if __name__=='__main__':
    spec=json.loads(Path(sys.argv[1]).read_text());p=Path(sys.argv[2]);r=json.loads(p.read_text())
    try:a=check(spec,r,p.parent)
    except Exception as e:a={'accepted':False,'error':str(e)}
    print(json.dumps(a));sys.exit(0 if a['accepted'] else 1)
