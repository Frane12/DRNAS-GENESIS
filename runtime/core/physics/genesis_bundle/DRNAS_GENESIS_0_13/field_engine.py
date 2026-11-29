"""GENESIS 0.5: conditional, typed Cartesian jet algebra and proof search.
No eval. Smooth fields, explicit dependencies and constant parameters. Not a PDE solver.
"""
import ast, hashlib, heapq, itertools, json, time
from pathlib import Path
import sympy as S
from catalog_engine import Catalog, ZERO, plus, scale, nonzero, isolated, read_json
VERSION='0.5.0'
ROOT=Path(__file__).resolve().parent
AXES=('x','y','z','t')
AXDIM={a:tuple(map(S.Integer,[0,1,0,0,0,0,0] if a!='t' else [0,0,1,0,0,0,0])) for a in AXES}

def digest(p):return hashlib.sha256(json.dumps(p,sort_keys=True,separators=(',',':'),ensure_ascii=True).encode()).hexdigest()
def shape(a):
    if not isinstance(a,tuple):return ()
    if not a or any(shape(x)!=shape(a[0]) for x in a):raise ValueError('ragged tensor')
    return (len(a),)+shape(a[0])
def flatten(a):return [a] if not isinstance(a,tuple) else [v for x in a for v in flatten(x)]
def add(a,b):
    if shape(a)!=shape(b):raise ValueError('shape mismatch')
    return tuple(add(x,y) for x,y in zip(a,b)) if isinstance(a,tuple) else a+b
def mul(a,b):
    if isinstance(a,tuple) and isinstance(b,tuple):raise ValueError('use explicit contraction')
    if isinstance(a,tuple):return tuple(mul(x,b) for x in a)
    if isinstance(b,tuple):return tuple(mul(a,x) for x in b)
    return a*b
def expand(e):return S.expand(e)
def equiv(a,b):return S.cancel(a-b)==0

def norm(e):
    # Only numeric sign/scaling; NEVER discard factors involving fields.
    e=S.expand(e)
    if e.could_extract_minus_sign():e=-e
    return e

class FieldCatalog:
    def __init__(self,path=None,legacy=None):
        self.legacy=Catalog(legacy); self.path=Path(path or ROOT/'field_catalog.json')
        obj,self.sha=read_json(self.path); self.symbols={};self.dims={};self.fields={};self.jetinfo={};self.jetcache={};self.values={};self.laws={}; self.source_meta={};self.preferred={}
        for a in AXES:
            x=S.Symbol(a,real=True);self.symbols[a]=x;self.values[a]=x;self.dims[x]=AXDIM[a]
        def newname(n):
            if not isinstance(n,str) or not n.isidentifier() or '__' in n or n in self.values or n=='pi':raise ValueError('invalid/duplicate name '+str(n))
        def dim(d):
            if not isinstance(d,list) or len(d)!=7 or any(type(k)!=int or abs(k)>20 for k in d):raise ValueError('dimension vector')
            return tuple(map(S.Integer,d))
        for n,p in obj['parameters'].items():
            newname(n);d=dim(p['dimension']);x=S.Symbol(n,positive=True) if p.get('positive') else S.Symbol(n,real=True)
            self.values[n]=x;self.symbols[n]=x;self.dims[x]=d
        for n,f in obj['fields'].items():
            newname(n);d=dim(f['dimension']);deps=tuple(f['depends']);sh=tuple(f.get('shape',[]))
            if len(sh)>2 or any(type(i)!=int or not 1<=i<=3 for i in sh) or len(set(deps))!=len(deps) or not set(deps)<=set(AXES):raise ValueError('field shape/dependencies')
            def build(prefix,rest):
                if rest:return tuple(build(prefix+str(i),rest[1:]) for i in range(rest[0]))
                if prefix in self.fields or prefix in self.values:raise ValueError('field collision')
                self.fields[prefix]=(d,deps,bool(f.get('positive',False)));return self.jet(prefix,())
            self.values[n]=build(n,sh)
        for law in obj['laws']:
            id=law['id']; domain=law['domain'];conds=law['conditions']
            if not isinstance(id,str) or id in self.source_meta or not isinstance(conds,list) or not all(isinstance(x,str) for x in conds):raise ValueError('law metadata')
            if 'legacy' in law:
                old,e,_=self.legacy.laws[law['legacy']];mp=law['bindings']
                if set(mp)!={str(x) for x in e.free_symbols}:raise ValueError('legacy bindings incomplete '+id)
                subs={}
                for x in e.free_symbols:
                    v=self.parse(mp[str(x)])
                    if shape(v) or self.dim(v)!=self.legacy.dims[x] or (x.is_positive and v.is_positive is not True):raise ValueError('legacy binding domain '+id)
                    subs[x]=v
                if not set(old['conditions'])<=set(conds):raise ValueError('legacy conditions missing')
                a=e.xreplace(subs);b=S.Integer(0);lhs=self.legacy.parse(old['lhs'])[0].xreplace(subs)
            else:a=self.parse(law['lhs']);b=self.parse(law['rhs']);lhs=a
            if shape(a)!=shape(b):raise ValueError('source shape '+id)
            ar,br=flatten(a),flatten(b)
            self.source_meta[id]=law
            for i,(u,v) in enumerate(zip(ar,br)):
                if u!=0 and v!=0 and self.dim(u)!=self.dim(v):raise ValueError('source dimension '+id)
                e=norm(u-v)
                if e!=0:
                    key=f'{id}:{i}';self.dim(e);self.laws[key]=(law,e)
                    lv=flatten(lhs)[i];js=lv.free_symbols & self.jetinfo.keys()
                    # A defined field/jet is preferred, or an explicit scalar
                    # LHS; this is a search heuristic, not a proof assumption.
                    pivot=lv if lv.is_Symbol else next(iter(js)) if len(js)==1 else None
                    if pivot is not None and pivot in e.free_symbols and isolated(e,pivot):self.preferred[key]=pivot
    def jet(self,n,axes):
        d,deps,pos=self.fields[n]; axes=tuple(sorted(axes,key=AXES.index))
        if len(axes)>4:raise ValueError('maximum jet order 4')
        if not set(axes)<=set(deps):return S.Integer(0)
        key=(n,axes)
        if key not in self.jetcache:
            name=n+('' if not axes else '__'+''.join(axes));x=S.Symbol(name,positive=True) if not axes and pos else S.Symbol(name,real=True)
            self.jetcache[key]=x;self.jetinfo[x]=key; self.symbols[name]=x
            for a in axes:d=plus(d,scale(AXDIM[a],-1))
            self.dims[x]=d
        return self.jetcache[key]
    def dim(self,e):
        if e.is_Number or e==S.pi:return ZERO
        if e.is_Symbol:return self.dims[e]
        if e.is_Add:
            ds={self.dim(x) for x in e.args if x!=0}
            if len(ds)>1:raise ValueError('incompatible sum')
            return next(iter(ds),ZERO)
        if e.is_Mul:return tuple(sum(v) for v in zip(*(self.dim(x) for x in e.args)))
        if e.is_Pow:
            a,b=e.args
            if b.is_Rational:return scale(self.dim(a),b)
        if e.func in (S.sin,S.cos,S.exp,S.log) and self.dim(e.args[0])==ZERO:return ZERO
        raise ValueError('unsupported dimension '+str(e))
    def guard(self,e,derivative=False):
        if e.has(S.zoo,S.nan,S.oo,-S.oo):raise ValueError('nonfinite expression')
        for z in S.preorder_traversal(e):
            if z.is_Pow:
                a,b=z.args
                if not b.is_Rational:raise ValueError('nonrational power')
                if b<0 and not nonzero(a):raise ValueError('unguarded denominator')
                if b.q!=1 and (a.is_positive is not True if derivative else a.is_nonnegative is not True):raise ValueError('fractional power domain')
            if z.func==S.log and z.args[0].is_positive is not True:raise ValueError('log domain')
        return e
    def derivative(self,e,axis):
        if axis not in AXES:raise ValueError('axis')
        if isinstance(e,tuple):return tuple(self.derivative(x,axis) for x in e)
        self.guard(e,derivative=True)
        r=S.diff(e,self.values[axis])
        for x in sorted(e.free_symbols,key=str):
            if x in self.jetinfo:
                n,aa=self.jetinfo[x];j=self.jet(n,aa+(axis,))
                if j!=0:r+=S.diff(e,x)*j
        r=self.guard(expand(r))
        if r!=0 and self.dim(r)!=plus(self.dim(e),scale(AXDIM[axis],-1)):raise ValueError('derivative dimension')
        return r
    def parse(self,txt):
        if not isinstance(txt,str) or len(txt)>3000:raise ValueError('expression size')
        tree=ast.parse(txt,mode='eval').body
        if len(list(ast.walk(tree)))>300:raise ValueError('expression complexity')
        def scalar(x):
            if shape(x):raise ValueError('scalar expected')
            return x
        def same(a,b):
            if shape(a)!=shape(b):raise ValueError('shape mismatch')
            for x,y in zip(flatten(a),flatten(b)):
                if x!=0 and y!=0 and self.dim(x)!=self.dim(y):raise ValueError('addition dimensions')
        def summ(xs):
            r=S.Integer(0)
            for x in xs:same(r,x);r=add(r,x)
            return r
        def visit(n):
            if isinstance(n,ast.Constant) and type(n.value)==int and abs(n.value)<=10**10:return S.Integer(n.value)
            if isinstance(n,ast.Name):
                if n.id=='pi':return S.pi
                if n.id not in self.values:raise ValueError('unknown name '+n.id)
                return self.values[n.id]
            if isinstance(n,(ast.List,ast.Tuple)):
                a=tuple(visit(x) for x in n.elts);shape(a);return a
            if isinstance(n,ast.Subscript):
                a=visit(n.value);i=n.slice
                if not isinstance(i,ast.Constant) or type(i.value)!=int or not isinstance(a,tuple) or not 0<=i.value<len(a):raise ValueError('index')
                return a[i.value]
            if isinstance(n,ast.UnaryOp) and isinstance(n.op,(ast.UAdd,ast.USub)):
                a=visit(n.operand);return mul(-1,a) if isinstance(n.op,ast.USub) else a
            if isinstance(n,ast.BinOp):
                a,b=visit(n.left),visit(n.right)
                if isinstance(n.op,(ast.Add,ast.Sub)):same(a,b);return add(a,mul(-1,b) if isinstance(n.op,ast.Sub) else b)
                if isinstance(n.op,ast.Mult):return mul(a,b)
                if isinstance(n.op,ast.Div):
                    scalar(b)
                    if not nonzero(b):raise ValueError('denominator not proved nonzero')
                    return mul(a,1/b)
                if isinstance(n.op,ast.Pow):
                    scalar(a);scalar(b)
                    if not b.is_Rational or abs(b)>8 or b.q>8:raise ValueError('power')
                    if b<0 and not nonzero(a):raise ValueError('negative power domain')
                    if b.q!=1 and a.is_nonnegative is not True:raise ValueError('fractional power domain')
                    return a**b
            if isinstance(n,ast.Call) and isinstance(n.func,ast.Name) and not n.keywords:
                op=n.func.id;aa=n.args
                if op=='d' and len(aa)==2 and isinstance(aa[1],ast.Name):return self.derivative(visit(aa[0]),aa[1].id)
                args=[visit(x) for x in aa]
                if op=='eye' and args==[3]:return tuple(tuple(S.Integer(i==j) for j in range(3)) for i in range(3))
                if op in ('grad','div','curl','lap','symgrad','trace','transpose','sin','cos','exp','log','sqrt') and len(args)==1:
                    a=args[0];sh=shape(a);xyz=AXES[:3];D=self.derivative
                    if op=='grad' and sh==():return tuple(D(a,x) for x in xyz)
                    if op=='div' and sh==(3,):return summ(D(a[i],x) for i,x in enumerate(xyz))
                    if op=='div' and sh==(3,3):return tuple(summ(D(a[i][j],x) for j,x in enumerate(xyz)) for i in range(3))
                    if op=='curl' and sh==(3,):return tuple(D(a[(i+2)%3],xyz[(i+1)%3])-D(a[(i+1)%3],xyz[(i+2)%3]) for i in range(3))
                    if op=='lap':return add(add(D(D(a,'x'),'x'),D(D(a,'y'),'y')),D(D(a,'z'),'z'))
                    if op=='symgrad' and sh==(3,):return tuple(tuple((D(a[i],xyz[j])+D(a[j],xyz[i]))/2 for j in range(3)) for i in range(3))
                    if op=='trace' and sh==(3,3):return summ(a[i][i] for i in range(3))
                    if op=='transpose' and sh==(3,3):return tuple(tuple(a[j][i] for j in range(3)) for i in range(3))
                    if op=='sqrt' and sh==() and a.is_nonnegative is True:return S.sqrt(a)
                    if op in ('sin','cos','exp','log') and sh==() and self.dim(a)==ZERO and (op!='log' or a.is_positive is True):return getattr(S,op)(a)
                if op in ('dot','cross','matmul','contract') and len(args)==2:
                    a,b=args;sa,sb=shape(a),shape(b)
                    if op=='dot' and sa==sb==(3,):return summ(a[i]*b[i] for i in range(3))
                    if op=='cross' and sa==sb==(3,):return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))
                    if op=='matmul' and sa==sb==(3,3):return tuple(tuple(summ(a[i][k]*b[k][j] for k in range(3)) for j in range(3)) for i in range(3))
                    if op=='contract' and sa==sb==(3,3):return summ(a[i][j]*b[i][j] for i in range(3) for j in range(3))
            raise ValueError('unsupported field syntax/operator: '+ast.dump(n)[:100])
        a=visit(tree)
        for v in flatten(a):self.dim(v);self.guard(v)
        return a
    def select(self,p):
        assumptions=set(p['assumptions']);domains=set(p.get('domains',[l['domain'] for l in self.source_meta.values()]))
        if not domains<={l['domain'] for l in self.source_meta.values()}:raise ValueError('unknown domain')
        ids=p.get('laws',[i for i,l in self.source_meta.items() if l['domain'] in domains]);banned=set(p.get('exclude_laws',[]))
        if len(ids)!=len(set(ids)) or not set(ids)<=set(self.source_meta) or not banned<=set(self.source_meta):raise ValueError('law selection')
        allowed={k for law in self.source_meta.values() for k in law['conditions']}
        if not assumptions<=allowed:raise ValueError('unknown assumption')
        return {k:e for k,(law,e) in self.laws.items() if law['id'] in ids and law['id'] not in banned and law['domain'] in domains and set(law['conditions'])<=assumptions}
    def goal(self,p):
        x=self.parse(p['target']);known=set()
        if not isinstance(x,S.Symbol):raise ValueError('target must be single scalar or jet')
        for expr in p['known']:
            z=self.parse(expr)
            if not isinstance(z,S.Symbol):raise ValueError('known must be scalar or jet')
            known.add(z)
        if x in known:raise ValueError('target in known')
        return x,known


def reduce_relation(a,b,pivot):
    # Substitute a provably unique linear/positive quadratic pivot. Otherwise
    # cross-multiply linear equations to obtain a necessary consequence.
    if pivot not in a.free_symbols or pivot not in b.free_symbols:raise ValueError('pivot absent')
    v=isolated(b,pivot)
    if v is not None:return norm(a.subs(pivot,v[0])), 'substitute'
    p,q=S.Poly(a,pivot),S.Poly(b,pivot)
    if p.degree()!=1 or q.degree()!=1:raise ValueError('not eliminable')
    return norm(q.nth(1)*a-p.nth(1)*b),'linear_eliminate'

class Search:
    def __init__(self,c,p,budget,seconds):
        if type(budget)!=int or not 1<=budget<=200000 or not 0<seconds<=3600:raise ValueError('limits')
        self.c=c;self.p=p;self.sources=c.select(p);self.x,self.known=c.goal(p);self.budget=budget;self.deadline=time.monotonic()+seconds;self.work=0;self.rows=[];self.keys={};self.stats={};self.pref={};self.axes=p.get('axes',[]);self.order=p.get('prolongation',1)
        if not set(self.axes)<=set(AXES) or len(set(self.axes))!=len(self.axes) or type(self.order)!=int or not 0<=self.order<=3:raise ValueError('prolongation')
    def tick(self,op):
        if self.work>=self.budget or time.monotonic()>=self.deadline:raise TimeoutError
        self.work+=1;self.stats[op]=self.stats.get(op,0)+1
    def push(self,e,step,depth):
        e=norm(e)
        if e==0 or not e.free_symbols or S.count_ops(e)>240 or depth>18 or len(self.rows)>=4000:return None
        self.c.dim(e);self.c.guard(e)
        k=S.srepr(e)
        if k in self.keys:return self.keys[k]
        i=len(self.rows);self.keys[k]=i;self.rows.append((e,step,depth));return i
    def run(self):
        # Prolong the selected source equations. No goal expression is supplied.
        base=[]
        for id,e in self.sources.items():
            self.tick('source');i=self.push(e,{'op':'law','id':id},0)
            if i is not None:
                base.append(i)
                if id in self.c.preferred:self.pref.setdefault(i,set()).add(self.c.preferred[id])
        seen=set(base);fr=base[:]
        for order in range(self.order):
            nxt=[]
            for i in fr:
                a,_,dep=self.rows[i]
                for axis in self.axes:
                    self.tick('differentiate')
                    try:e=self.c.derivative(a,axis);j=self.push(e,{'op':'differentiate','parents':[i],'axis':axis},dep+1)
                    except (ValueError,KeyError):continue
                    if j is not None:
                        for pivot in self.pref.get(i,()):
                            v=self.c.derivative(pivot,axis)
                            if v.is_Symbol and v in e.free_symbols and isolated(e,v):self.pref.setdefault(j,set()).add(v)
                        if j not in seen:nxt.append(j);seen.add(j)
            fr=nxt
        # Index all available equations by symbol. Explore target-preserving
        # rewrites, prioritising fewer unknowns and low expression complexity.
        index={};queue=[];queued=set()
        def enqueue(i):
            if i in queued:return
            a,_,dep=self.rows[i]
            if self.x not in a.free_symbols:return
            queued.add(i);heapq.heappush(queue,(len(a.free_symbols-{self.x}-self.known),S.count_ops(a),dep,i))
        for i,(e,_,_) in enumerate(self.rows):
            for x in e.free_symbols:index.setdefault(x,[]).append(i)
            enqueue(i)
        # First explore oriented definitions. Product-rule expansions can
        # temporarily increase the number of auxiliary variables, so a greedy
        # unknown-count priority alone can miss conservation identities.
        # Bounded phase shares the same ledger and budget, then general search.
        directed=[];direct_seen=set();
        def dqueue(i):
            if i in direct_seen:return
            a,_,dep=self.rows[i]
            if self.x not in a.free_symbols:return
            direct_seen.add(i);heapq.heappush(directed,(dep,len(a.free_symbols-{self.x}-self.known),S.count_ops(a),i))
        for _,_,_,i in queue:dqueue(i)
        rules={}
        for i,ps in self.pref.items():
            for pivot in ps:rules.setdefault(pivot,[]).append(i)
        for pivot in rules:rules[pivot].sort(key=lambda j:(S.count_ops(self.rows[j][0]),j))
        for turn in range(200):
            if not directed or self.work>=max(1,self.budget//3) or time.monotonic()>=self.deadline:break
            self.tick('directed_visit');*_,i=heapq.heappop(directed);a,_,dep=self.rows[i]
            v=isolated(a,self.x)
            if v and v[0].free_symbols<=self.known and (v[0]==0 or self.c.dim(v[0])==self.c.dims[self.x]):
                try:self.c.guard(v[0])
                except ValueError:pass
                else:return self.certificate(i,v)
            # Expand one pivot at a time, rather than every permutation.
            pivots=sorted(a.free_symbols-{self.x}-self.known,key=lambda x:(-len(self.c.jetinfo.get(x,('',()))[1]),str(x)))
            for pivot in pivots:
                choices=[j for j in rules.get(pivot,[]) if j!=i and self.x not in self.rows[j][0].free_symbols]
                if not choices:continue
                progressed=False
                for j in choices[:4]:
                    self.tick('directed_eliminate');b,_,bd=self.rows[j]
                    try:e,op=reduce_relation(a,b,pivot);k=self.push(e,{'op':op,'parents':[i,j],'pivot':str(pivot)},max(dep,bd)+1)
                    except (ValueError,KeyError,S.PolynomialError,NotImplementedError,ZeroDivisionError):continue
                    if k is not None and k!=i:
                        dqueue(k);enqueue(k);progressed=True
                if progressed:break
        while queue:
            self.tick('visit');*_,i=heapq.heappop(queue);a,_,dep=self.rows[i]
            v=isolated(a,self.x)
            if v and v[0].free_symbols<=self.known and (v[0]==0 or self.c.dim(v[0])==self.c.dims[self.x]):
                try:self.c.guard(v[0])
                except ValueError:pass
                else:return self.certificate(i,v)
            for pivot in sorted(a.free_symbols-{self.x}-self.known,key=str):
                choices=sorted(index.get(pivot,[]),key=lambda j:(len(self.rows[j][0].free_symbols-{pivot}-self.known),S.count_ops(self.rows[j][0]),j))
                for j in choices:
                    if j==i:continue
                    b,_,bd=self.rows[j]
                    if self.x in b.free_symbols:continue
                    self.tick('eliminate')
                    try:e,op=reduce_relation(a,b,pivot);k=self.push(e,{'op':op,'parents':[i,j],'pivot':str(pivot)},max(dep,bd)+1)
                    except (ValueError,KeyError,S.PolynomialError,NotImplementedError,ZeroDivisionError):continue
                    if k is not None:enqueue(k)
        return {'status':'UNKNOWN'}
    def certificate(self,i,v):
        needed=set()
        def walk(j):
            if j in needed:return
            needed.add(j)
            for k in self.rows[j][1].get('parents',[]):walk(k)
        walk(i);ids={j:k for k,j in enumerate(sorted(needed))};steps=[]
        for j in sorted(needed):
            e,st,_=self.rows[j];st=dict(st);st['equation']=str(e)
            if 'parents' in st:st['parents']=[ids[k] for k in st['parents']]
            steps.append(st)
        return dict(status='DERIVED',steps=steps,final=ids[i],isolation=v[1],expression=str(v[0]),latex=S.latex(S.Eq(self.x,v[0])),**observable(self.c,self.p,v[0],self.c.dims[self.x]))


def observable(c,p,v,d):
    # A requested observable is evaluated after derivation, in the same
    # certificate. Only scalar rational limits and polynomial integrals.
    q=p.get('observable')
    if q is None:return {}
    x=c.parse(q['variable'])
    if not isinstance(x,S.Symbol) or x in c.jetinfo:raise ValueError('observable variable must be coordinate/parameter')
    if any(x in c.jetinfo for x in v.free_symbols):raise ValueError('unresolved field dependence in observable')
    if q['op']=='limit':
        if not v.is_rational_function(x):raise ValueError('limit restricted to rational expressions')
        if q['point']=='infinity':point=S.oo
        else:
            point=c.parse(q['point'])
            if x in point.free_symbols or (point!=0 and c.dim(point)!=c.dims[x]):raise ValueError('limit point')
            if x.is_positive and point.is_negative is not False:raise ValueError('limit domain')
        direction=q.get('direction','+')
        if direction not in ('+','-') or (point==0 and x.is_positive and direction!='+'):raise ValueError('limit direction')
        r=S.limit(v,x,point,dir=direction);rd=d
    elif q['op']=='integral':
        a,b=[c.parse(q[k]) for k in ('lower','upper')]
        if any(x in k.free_symbols or (k!=0 and c.dim(k)!=c.dims[x]) for k in (a,b)):raise ValueError('integral bounds')
        if x.is_positive and any(k.is_positive is not True for k in (a,b)):raise ValueError('positive parameter bounds')
        poly=S.Poly(v,x);primitive=poly.integrate().as_expr();r=primitive.subs(x,b)-primitive.subs(x,a);rd=plus(d,c.dims[x])
    else:raise ValueError('observable op')
    r=S.factor(r)
    if r.has(S.oo,-S.oo,S.zoo,S.nan,S.Limit,S.Integral) or (r!=0 and c.dim(r)!=rd):raise ValueError('nonfinite or wrong dimension observable')
    return {'observable':{'op':q['op'],'expression':str(r),'latex':S.latex(r),'dimension':[str(i) for i in rd]}}


def audit(c,p,cert):
    """Reconstruct DAG independently of search order/queues. Shared SymPy.
    Verify exact source selection and all differential/algebraic steps.
    """
    try:
        if cert['status']!='DERIVED' or cert['field_catalog_sha256']!=c.sha or cert['legacy_catalog_sha256']!=c.legacy.sha or cert['task_sha256']!=digest(p):return False
        sources=c.select(p);x,known=c.goal(p);rows=[];orders=[]
        if not 1<=len(cert['steps'])<=4000:return False
        for st in cert['steps']:
            op=st['op'];pp=st.get('parents',[])
            if any(type(k)!=int or not 0<=k<len(rows) for k in pp):return False
            if op=='law':
                if pp:return False
                e=sources[st['id']];order=0
            elif op=='differentiate':
                if len(pp)!=1 or st['axis'] not in p.get('axes',[]):return False
                order=orders[pp[0]]+1
                if order>p.get('prolongation',1):return False
                # Direct symbolic total derivative, recomputed from parent.
                e=c.derivative(rows[pp[0]],st['axis'])
            elif op in ('substitute','linear_eliminate'):
                if len(pp)!=2:return False
                a,b=[rows[k] for k in pp];pivot=c.symbols[st['pivot']];order=max(orders[k] for k in pp)
                if pivot in known or pivot==x or pivot not in a.free_symbols or pivot not in b.free_symbols:return False
                if op=='substitute':
                    v=isolated(b,pivot)
                    if v is None or not equiv(b.subs(pivot,v[0]),0):return False
                    e=a.subs(pivot,v[0])
                else:
                    aa,bb=S.Poly(a,pivot),S.Poly(b,pivot)
                    if aa.degree()!=1 or bb.degree()!=1:return False
                    e=bb.nth(1)*a-aa.nth(1)*b
            else:return False
            e=norm(e)
            if e==0 or not e.free_symbols or str(e)!=st['equation']:return False
            c.dim(e);c.guard(e);rows.append(e);orders.append(order)
        i=cert['final']
        if type(i)!=int or not 0<=i<len(rows):return False
        v=isolated(rows[i],x)
        if v is None or v[1]!=cert['isolation'] or not equiv(rows[i].subs(x,v[0]),0):return False
        if str(v[0])!=cert['expression'] or not v[0].free_symbols<=known or (v[0]!=0 and c.dim(v[0])!=c.dims[x]):return False
        c.guard(v[0])
        if cert.get('latex')!=S.latex(S.Eq(x,v[0])):return False
        expected=observable(c,p,v[0],c.dims[x]);return cert.get('observable')==expected.get('observable')
    except (KeyError,ValueError,TypeError,IndexError,AttributeError,S.PolynomialError,NotImplementedError,ZeroDivisionError):return False

def derive(c,p,budget=10000,seconds=10):
    start=time.monotonic();se=Search(c,p,budget,seconds)
    try:r=se.run()
    except TimeoutError:r={'status':'UNKNOWN','reason':'budget_or_deadline'}
    r.update(version=VERSION,field_catalog_sha256=c.sha,legacy_catalog_sha256=c.legacy.sha,task_sha256=digest(p),work=se.work,relation_pool=len(se.rows),attempts=se.stats,solve_seconds=time.monotonic()-start,selected_sources=list(se.sources),scope='conditional smooth Cartesian differential/algebraic consequence; not empirical validation')
    if r['status']=='DERIVED':
        start=time.monotonic();r['audit']='VERIFIED' if audit(c,p,r) else 'REJECTED';r['audit_seconds']=time.monotonic()-start
        if r['audit']!='VERIFIED':r['status']='AUDIT_FAILED'
    return r
