"""GENESIS 0.6: bounded typed exact operator graph (no eval, no CDCL).
Rules are trusted implementations, not machine-invented theorems. Local charts.
"""
import ast, hashlib, heapq, itertools, json, time
from dataclasses import dataclass
import sympy as s

VERSION='0.6.0'
class DomainError(ValueError): pass

def canonical(x):
    if isinstance(x,s.MatrixBase): return {'matrix':[[canonical(x[i,j]) for j in range(x.cols)] for i in range(x.rows)]}
    if isinstance(x,(tuple,list)):return [canonical(y) for y in x]
    return str(x)
def digest(x):return hashlib.sha256(json.dumps(x,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def sm(x):
    if isinstance(x,s.MatrixBase): return s.ImmutableMatrix(x.applyfunc(sm))
    if isinstance(x,(tuple,list)): return tuple(sm(y) for y in x)
    return s.simplify(x)
def zero(x):
    if isinstance(x,s.MatrixBase):return all(zero(v) for v in x)
    if isinstance(x,(tuple,list)):return all(zero(v) for v in x)
    return sm(x)==0
def check(b,msg):
    if not b:raise DomainError(msg)
def eq(a,b):
    if isinstance(a,(list,tuple)) and isinstance(b,(list,tuple)):return len(a)==len(b) and all(eq(x,y) for x,y in zip(a,b))
    try:return zero(a-b)
    except (TypeError,ValueError):return False

class Parser:
    def __init__(self,decl,conditions=()):
        self.conditions=set(conditions)
        check(isinstance(decl,dict) and len(decl)<=100,'symbol declarations')
        self.env={'I':s.I,'pi':s.pi}
        for name,kind in decl.items():
            check(isinstance(name,str) and name.isidentifier() and not name.startswith('_') and name not in self.env,'symbol name')
            check(kind in ('real','positive','nonzero','complex','formal'),'symbol domain')
            kw={'real':{'real':True},'positive':{'positive':True},'nonzero':{'real':True,'nonzero':True},'complex':{'complex':True},'formal':{}}[kind]
            self.env[name]=s.Symbol(name,**kw)
    def scalar(self,x):
        if type(x)==int:check(abs(x)<=10**12,'integer bound');return s.Integer(x)
        check(isinstance(x,str) and len(x)<=1000,'scalar expression')
        root=ast.parse(x,mode='eval');check(len(list(ast.walk(root)))<=160,'expression complexity')
        def walk(n):
            if isinstance(n,ast.Constant) and type(n.value)==int:return self.scalar(n.value)
            if isinstance(n,ast.Name) and n.id in self.env:return self.env[n.id]
            if isinstance(n,ast.UnaryOp) and isinstance(n.op,(ast.UAdd,ast.USub)):
                a=walk(n.operand);return a if isinstance(n.op,ast.UAdd) else -a
            if isinstance(n,ast.BinOp):
                a,b=walk(n.left),walk(n.right)
                if isinstance(n.op,ast.Add):return a+b
                if isinstance(n.op,ast.Sub):return a-b
                if isinstance(n.op,ast.Mult):return a*b
                if isinstance(n.op,ast.Div):
                    check(b.is_zero is not True,'zero denominator');check(b.is_zero is False or 'local_expression_domain' in self.conditions,'unproved nonzero denominator');return a/b
                if isinstance(n.op,ast.Pow):
                    check(b.is_Rational and abs(b)<=12 and b.q<=8,'bounded rational power')
                    if b<0:check(a.is_zero is not True and (a.is_zero is False or 'local_expression_domain' in self.conditions),'power denominator')
                    if b.q!=1:check(a.is_nonnegative is True or 'local_expression_domain' in self.conditions,'power branch condition required')
                    return a**b
            if isinstance(n,ast.Call) and isinstance(n.func,ast.Name) and len(n.args)==1 and not n.keywords:
                funcs={'sin':s.sin,'cos':s.cos,'exp':s.exp,'log':s.log,'sqrt':s.sqrt,'conj':s.conjugate}
                if n.func.id in funcs:
                    a=walk(n.args[0])
                    if n.func.id=='log':check(a.is_positive is True or 'local_expression_domain' in self.conditions,'log domain condition required')
                    if n.func.id=='sqrt':check(a.is_nonnegative is True or 'local_expression_domain' in self.conditions,'sqrt branch condition required')
                    return funcs[n.func.id](a)
            raise DomainError('unsupported expression syntax')
        v=walk(root.body);check(not v.has(s.zoo,s.nan,s.oo,-s.oo),'nonfinite input');return v
    def seq(self,x):
        check(isinstance(x,list) and 1<=len(x)<=8,'sequence size');return tuple(self.scalar(v) for v in x)
    def mat(self,x):
        check(isinstance(x,list) and 1<=len(x)<=8 and all(isinstance(r,list) and 1<=len(r)<=8 for r in x),'matrix dimensions')
        check(all(len(r)==len(x[0]) for r in x),'ragged matrix');return s.ImmutableMatrix([[self.scalar(a) for a in r] for r in x])

MATRICES={'metric','A','B','H','U','field_jets'}
SEQUENCES={'coords','vector','covector','velocity','acceleration','q','dq','ddq','fields','parameters','amplitudes'}
SCALARS={'lagrangian','field_lagrangian','time','hbar'}

def inputs(task):
    check(task.get('schema')==1,'task schema');check(task.get('conditions',[])==sorted(set(task.get('conditions',[]))),'conditions sorted and unique')
    cond=set(task.get('conditions',[]));check(cond<={'local_nondegenerate_chart','local_expression_domain','independent_complex_fields','fixed_endpoint_variation','no_explicit_operator_time_dependence'},'unknown condition')
    p=Parser(task.get('symbols',{}),cond);raw=task['inputs'];check(isinstance(raw,dict) and len(raw)<=24,'inputs')
    d={}
    for k,v in raw.items():
        if k in MATRICES:d[k]=p.mat(v)
        elif k in SEQUENCES:d[k]=p.seq(v)
        elif k in SCALARS:d[k]=p.scalar(v)
        elif k=='state':d[k]=s.ImmutableMatrix(p.seq(v))
        elif k=='field_hessians':
            check(isinstance(v,list) and 1<=len(v)<=4,'field Hessians');d[k]=tuple(p.mat(a) for a in v)
        else:raise DomainError('unsupported input role '+k)
    for name in ('coords','q','dq','ddq','velocity','acceleration','fields','parameters'):
        if name in d:check(all(v.is_Symbol for v in d[name]) and len(set(d[name]))==len(d[name]),name+' distinct symbols required')
    if 'coords' in d:check(all(x.is_real is True for x in d['coords']),'real coordinates required')
    if 'coords' in d and 'velocity' in d:check(not set(d['coords'])&set(d['velocity']),'independent coordinate/velocity symbols')
    for role in ('q','dq','ddq','velocity','acceleration'):
        if role in d:check(all(x.is_real is True for x in d[role]),'real mechanical variables')
    if 'time' in d:check(d['time'].is_Symbol and d['time'].is_real is True,'real time symbol')
    if 'fields' in d:
        jets=list(d['fields'])+list(d.get('field_jets',[]))+[v for a in d.get('field_hessians',[]) for v in a]
        check(all(v.is_real is True for v in jets) or 'independent_complex_fields' in cond,'formal complex fields require explicit independent variation condition')
    if 'metric' in d:
        g=d['metric'];n=len(d.get('coords',()))
        check(1<=n<=4 and g.shape==(n,n) and eq(g,g.T) and all(v.is_real is True or ('local_expression_domain' in cond and eq(v,s.conjugate(v))) for v in g),'real symmetric metric, 1-4 coordinates')
        det=sm(g.det());check(det!=0,'singular metric');check(det.is_zero is False or 'local_nondegenerate_chart' in cond,'nondegenerate chart condition required')
    for name in ('A','B','H','U'):
        if name in d:check(d[name].rows==d[name].cols,name+' must be square')
    if 'state' in d:check(eq((d['state'].H*d['state'])[0],s.Integer(1)),'normalized Hilbert state required')
    if 'hbar' in d:check(d['hbar'].is_positive is True,'positive hbar required')
    # Every expression is valid only where defined. Unproved domain restrictions
    # are explicit conditional assumptions, never silently accepted.
    def guard(x):
        if isinstance(x,(tuple,list,s.MatrixBase)):
            for v in x:guard(v)
            return
        for z in s.preorder_traversal(x):
            if z.is_Pow:
                a,b=z.args
                if b.is_negative and a.is_zero is not False:check('local_expression_domain' in cond,'unproved nonzero denominator')
                if b.is_Rational and b.q!=1 and a.is_nonnegative is not True:check('local_expression_domain' in cond,'fractional power branch condition required')
            if z.func==s.log and z.args[0].is_positive is not True:check('local_expression_domain' in cond,'log domain condition required')
    for v in d.values():guard(v)
    return d,cond

@dataclass(frozen=True)
class Rule:
    name:str; needs:tuple; out:str; cost:int; fn:object; domain:str; conditions:tuple=()
RULES=[]
def rule(name,needs,out,cost,domain,conditions=()):
    def dec(fn):RULES.append(Rule(name,tuple(needs),out,cost,fn,domain,tuple(conditions)));return fn
    return dec

def herm(a):check(eq(a,a.H),'Hermitian observable required');return a
def compatible(a,b):check(a.shape==b.shape,'incompatible operators')
def scalar_expect(a,p):check(a.rows==p.rows,'operator/state dimension');return (p.H*a*p)[0]

@rule('adjoint_A',['A'],'adjoint_A',1,'quantum')
def adj(a):return a.H
@rule('commutator_AB',['A','B'],'commutator',2,'quantum')
def comm(a,b):compatible(a,b);return a*b-b*a
@rule('anticommutator_AB',['A','B'],'anticommutator',2,'quantum')
def anti(a,b):compatible(a,b);return a*b+b*a
@rule('density_from_ket',['state'],'density',2,'quantum')
def density(p):return p*p.H
@rule('purity_trace',['density'],'purity',2,'quantum')
def purity(r):return s.trace(r*r)
@rule('expectation_ket_A',['A','state'],'expectation_A',2,'quantum')
def expa(a,p):return scalar_expect(herm(a),p)
@rule('expectation_trace_A',['A','density'],'expectation_A',2,'quantum')
def expat(a,r):herm(a);compatible(a,r);return s.trace(r*a)
@rule('expectation_ket_B',['B','state'],'expectation_B',2,'quantum')
def expb(b,p):return scalar_expect(herm(b),p)
@rule('variance_A',['A','state','expectation_A'],'variance_A',2,'quantum')
def var(a,p,e):return scalar_expect(herm(a)*a,p)-e**2
@rule('variance_B',['B','state','expectation_B'],'variance_B',2,'quantum')
def varb(b,p,e):return var(b,p,e)
@rule('commutator_mean',['commutator','state'],'commutator_mean',2,'quantum')
def commmean(a,p):return scalar_expect(a,p)
@rule('robertson_gap',['variance_A','variance_B','commutator_mean'],'robertson_gap',1,'quantum')
def robertson(a,b,c):return a*b-s.conjugate(c)*c/4
@rule('gram_gap',['A','B','state','expectation_A','expectation_B'],'schrodinger_gap',3,'quantum')
def gram(a,b,p,e,f):
    herm(a);herm(b);compatible(a,b);x=a*p-e*p;y=b*p-f*p
    return (x.H*x)[0]*(y.H*y)[0]-(x.H*y)[0]*(y.H*x)[0]
@rule('unitarity_defect',['U'],'unitarity_defect',2,'quantum')
def unit(u):return u.H*u-s.eye(u.rows)
@rule('heisenberg_commutator',['H','A'],'HA_commutator',2,'quantum')
def hcomm(h,a):return comm(herm(h),herm(a))
@rule('heisenberg_rate_no_explicit_time',['HA_commutator','hbar'],'heisenberg_rate',1,'quantum',('no_explicit_operator_time_dependence',))
def heis(c,hbar):return s.I*c/hbar
@rule('expectation_energy',['H','state'],'energy_expectation',2,'quantum')
def energy(h,p):return scalar_expect(herm(h),p)
@rule('variational_energy_gradient',['energy_expectation','parameters'],'energy_gradient',2,'bridge')
def energygrad(E,q):
    check(all(z.is_real is True for z in q),'real variational parameters');return tuple(s.diff(E,z) for z in q)
@rule('variational_energy_hessian',['energy_gradient','parameters'],'energy_hessian',2,'bridge')
def energyhess(v,q):return s.ImmutableMatrix(v).jacobian(q)
@rule('spectral_values_A',['A'],'spectrum_A',4,'quantum')
def spec(a):return tuple(sorted(herm(a).eigenvals(multiple=True),key=s.default_sort_key))

@rule('invert_metric',['metric'],'inverse_metric',2,'geometry')
def inv(g):return g.inv()
@rule('levi_civita',['metric','inverse_metric','coords'],'connection',4,'geometry')
def christoffel(g,gi,x):
    n=len(x);return tuple(tuple(tuple(sm(sum(gi[a,d]*(s.diff(g[d,c],x[b])+s.diff(g[d,b],x[c])-s.diff(g[b,c],x[d]))/2 for d in range(n))) for c in range(n)) for b in range(n)) for a in range(n))
@rule('riemann_from_connection',['connection','coords'],'riemann',8,'geometry')
def riemann(G,x):
    n=len(x)
    return tuple(tuple(tuple(tuple(sm(s.diff(G[a][b][d],x[c])-s.diff(G[a][b][c],x[d])+sum(G[a][e][c]*G[e][b][d]-G[a][e][d]*G[e][b][c] for e in range(n))) for d in range(n)) for c in range(n)) for b in range(n)) for a in range(n))
@rule('ricci_contraction',['riemann'],'ricci',2,'geometry')
def ricci(R):
    n=len(R);return s.ImmutableMatrix(n,n,lambda b,d:sum(R[a][b][a][d] for a in range(n)))
@rule('ricci_direct',['connection','coords'],'ricci',5,'geometry')
def directricci(G,x):
    n=len(x);return s.ImmutableMatrix(n,n,lambda b,d:sm(sum(s.diff(G[a][b][d],x[a])-s.diff(G[a][b][a],x[d])+sum(G[a][e][a]*G[e][b][d]-G[a][e][d]*G[e][b][a] for e in range(n)) for a in range(n))))
@rule('riemann_squared',['metric','inverse_metric','riemann'],'kretschmann',6,'geometry')
def kretschmann(g,gi,R):
    # R^a_bcd R^e_fhi g_ae g^bf g^ch g^di, sparse contraction.
    n=g.rows;nonzero=[(a,b,c,d,R[a][b][c][d]) for a,b,c,d in itertools.product(range(n),repeat=4) if R[a][b][c][d]!=0]
    result=s.Integer(0)
    for a,b,c,d,v in nonzero:
        for e,f,h,i,w in nonzero:
            if g[a,e]==0 or gi[b,f]==0 or gi[c,h]==0 or gi[d,i]==0:continue
            result+=g[a,e]*gi[b,f]*gi[c,h]*gi[d,i]*v*w
    return sm(result)
@rule('scalar_curvature',['inverse_metric','ricci'],'scalar_curvature',2,'geometry')
def scalarcurv(gi,r):return s.trace(gi*r)
@rule('einstein_tensor',['metric','ricci','scalar_curvature'],'einstein_tensor',2,'geometry')
def einstein(g,r,R):return r-g*R/2
@rule('covariant_vector',['connection','coords','vector'],'covariant_vector',3,'geometry')
def covectorup(G,x,v):
    n=len(x);check(len(v)==n,'vector size');return s.ImmutableMatrix(n,n,lambda a,b:s.diff(v[a],x[b])+sum(G[a][b][c]*v[c] for c in range(n)))
@rule('covariant_covector',['connection','coords','covector'],'covariant_covector',3,'geometry')
def covectordown(G,x,v):
    n=len(x);check(len(v)==n,'covector size');return s.ImmutableMatrix(n,n,lambda a,b:s.diff(v[a],x[b])-sum(G[c][b][a]*v[c] for c in range(n)))
@rule('covariant_metric',['metric','connection','coords'],'covariant_metric',4,'geometry')
def covmetric(g,G,x):
    n=len(x);return tuple(s.ImmutableMatrix(n,n,lambda a,b:s.diff(g[a,b],x[c])-sum(G[d][c][a]*g[d,b]+G[d][c][b]*g[a,d] for d in range(n))) for c in range(n))
@rule('divergence_trace',['covariant_vector'],'covariant_divergence',1,'geometry')
def divtrace(v):return s.trace(v)
@rule('geodesic_from_connection',['connection','velocity'],'geodesic_acceleration',3,'geometry')
def geodesic(G,v):
    n=len(G);check(len(v)==n,'velocity size');return tuple(-sum(G[a][b][c]*v[b]*v[c] for b in range(n) for c in range(n)) for a in range(n))

# Total derivatives on independent mechanical jet variables.
def el(L,q,v,a,t):
    n=len(q);check(len(v)==len(a)==n and len(set(q+v+a+(t,)))==3*n+1,'independent mechanical jets')
    check(t.is_Symbol,'time parameter');check(not set(a)&L.free_symbols,'first-order Lagrangian only')
    return tuple(sm(s.diff(L,q[i])-s.diff(s.diff(L,v[i]),t)-sum(s.diff(L,v[i],q[j])*v[j]+s.diff(L,v[i],v[j])*a[j] for j in range(n))) for i in range(n))
@rule('euler_lagrange_mechanics',['lagrangian','q','dq','ddq','time'],'euler_lagrange',4,'variation',('fixed_endpoint_variation',))
def elmech(L,q,v,a,t):return el(L,q,v,a,t)
@rule('geodesic_lagrangian',['metric','velocity'],'geodesic_lagrangian',2,'bridge')
def geoL(g,v):
    check(g.rows==len(v),'velocity size');V=s.Matrix(v);return (V.T*g*V)[0]/2
@rule('geodesic_variational_equations',['geodesic_lagrangian','coords','velocity','acceleration'],'geodesic_EL',4,'bridge',('fixed_endpoint_variation',))
def geoEL(L,x,v,a):
    check(not any(z.name=='__affine' for z in x+v+a),'reserved variable');return el(L,x,v,a,s.Symbol('__affine',real=True))
@rule('geodesic_EL_solve',['geodesic_EL','inverse_metric','acceleration'],'geodesic_acceleration',3,'bridge',('fixed_endpoint_variation',))
def geoELsolve(E,gi,a):
    check(len(a)==gi.rows,'acceleration size');J=s.Matrix(E).jacobian(a);check(eq(J,-gi.inv()),'non-geodesic Hessian');return tuple(gi*s.Matrix(E).subs({v:0 for v in a}))
@rule('canonical_momentum',['lagrangian','dq'],'canonical_momentum',2,'variation')
def momentum(L,v):return tuple(s.diff(L,u) for u in v)
@rule('lagrangian_energy',['lagrangian','canonical_momentum','dq'],'lagrangian_energy',2,'variation')
def lagenergy(L,p,v):return sum(a*b for a,b in zip(p,v))-L
@rule('field_euler_lagrange',['field_lagrangian','coords','fields','field_jets','field_hessians'],'field_EL',6,'variation',('fixed_endpoint_variation',))
def fieldEL(L,x,f,J,H):
    m,n=len(f),len(x);check(J.shape==(m,n) and len(H)==m and all(a.shape==(n,n) and eq(a,a.T) for a in H),'field jets/Hessians shape and symmetry')
    symbols=list(x)+list(f)+list(J); hs=list(set(v for a in H for v in a))
    check(all(v.is_Symbol for v in symbols+hs) and len(set(symbols+hs))==len(symbols+hs),'independent field jets')
    upper=[H[i][a,b] for i in range(m) for a in range(n) for b in range(a,n)]
    check(len(set(upper))==len(upper),'distinct second jets except mixed-partial symmetry')
    check(not set(hs)&L.free_symbols,'first-order field Lagrangian only')
    def D(e,a):return s.diff(e,x[a])+sum(s.diff(e,f[i])*J[i,a]+sum(s.diff(e,J[i,b])*H[i][a,b] for b in range(n)) for i in range(m))
    return tuple(sm(s.diff(L,f[i])-sum(D(s.diff(L,J[i,a]),a) for a in range(n))) for i in range(m))

# Bounded planning: only registered signatures, no domain-specific task scripts.
def catalog():return [{'id':r.name,'needs':list(r.needs),'out':r.out,'cost':r.cost,'domain':r.domain,'conditions':list(r.conditions)} for r in RULES]
def relevant(goal,rules):
    needed={goal}
    while True:
        new=needed|{p for r in rules if r.out in needed for p in r.needs}
        if new==needed:return [r for r in rules if r.out in needed]
        needed=new

def apply(r,d):
    out=sm(r.fn(*(d[k] for k in r.needs)))
    def valid(v):
        if isinstance(v,(tuple,list,s.MatrixBase)):return all(valid(a) for a in v)
        return not v.has(s.zoo,s.nan,s.oo,-s.oo) and s.count_ops(v)<=4000
    check(valid(out),'nonfinite or oversized result');return out

def solve(task,seconds=20,budget=1000,exclude=()):
    start=time.monotonic();check(0<seconds<=600 and 1<=budget<=100000,'budget')
    d,cond=inputs(task);goal=task['goal'];check(isinstance(goal,str),'goal')
    blocked=set(exclude)|set(task.get('exclude_rules',[]));check(blocked<={r.name for r in RULES},'unknown excluded rule')
    rules=relevant(goal,[r for r in RULES if r.name not in blocked and set(r.conditions)<=cond]);count=0;failures=[];serial=itertools.count();heap=[(0,next(serial),d,[])];seen=set();cache={}
    while heap and count<budget and time.monotonic()-start<seconds:
        cost,_,state,trace=heapq.heappop(heap)
        key=digest({k:canonical(v) for k,v in state.items()})
        if key in seen:continue
        seen.add(key)
        if goal in state and goal not in d:
            # Trim to the proof DAG required by the target.
            needed={goal};keep=[]
            for step in reversed(trace):
                if step['out'] in needed:keep.append(step);needed.update(step['needs'])
            cert={'version':VERSION,'task_sha256':digest(task),'catalog_sha256':digest(catalog()),'status':'DERIVED','goal':goal,'result':canonical(state[goal]),'trace':list(reversed(keep)),'attempts':count,'cost':cost,'failures':failures[:20],'elapsed_s':time.monotonic()-start,'excluded':sorted(blocked)}
            cert['audit']='VERIFIED' if audit(task,cert) else 'REJECTED'
            if cert['audit']!='VERIFIED':cert['status']='AUDIT_FAILED'
            return cert
        for r in rules:
            if count>=budget or time.monotonic()-start>=seconds:break
            if r.out in state or not all(k in state for k in r.needs):continue
            count+=1;ck=(r.name,digest([canonical(state[k]) for k in r.needs]))
            try:
                if ck not in cache:cache[ck]=apply(r,state)
                result=cache[ck]
            except (ValueError,TypeError,ArithmeticError,NotImplementedError) as exc:
                failures.append({'rule':r.name,'reason':str(exc)});continue
            new={**state,r.out:result};step={'rule':r.name,'needs':list(r.needs),'out':r.out,'value':canonical(result)}
            heapq.heappush(heap,(cost+r.cost,next(serial),new,trace+[step]))
    return {'version':VERSION,'status':'UNKNOWN','goal':goal,'attempts':count,'failures':failures[:20],'elapsed_s':time.monotonic()-start,'reason':'budget/deadline' if heap else 'no reachable proof'}

def audit(task,cert):
    try:
        check(cert['version']==VERSION and cert['task_sha256']==digest(task) and cert['catalog_sha256']==digest(catalog()),'certificate hash/version')
        d,cond=inputs(task);goal=task['goal'];check(goal==cert['goal'] and goal not in d,'goal')
        blocked=set(cert.get('excluded',[]));check(set(task.get('exclude_rules',[]))<=blocked,'excluded rule mismatch')
        mp={r.name:r for r in RULES};check(0<len(cert['trace'])<=len(RULES),'trace length')
        for st in cert['trace']:
            r=mp[st['rule']];check(r.name not in blocked and set(r.conditions)<=cond and st['out']==r.out and st['needs']==list(r.needs) and r.out not in d and all(k in d for k in r.needs),'invalid proof step')
            v=apply(r,d);check(canonical(v)==st['value'],'step result mismatch');d[r.out]=v
        return goal in d and canonical(d[goal])==cert['result']
    except (ValueError,KeyError,TypeError,ArithmeticError,NotImplementedError,SyntaxError):return False
