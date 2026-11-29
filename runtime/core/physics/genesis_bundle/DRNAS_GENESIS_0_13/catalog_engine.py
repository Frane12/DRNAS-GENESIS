"""GENESIS 0.4: typed SI relations, bounded algebraic derivation and proof replay.
All identities are conditional on the explicitly selected laws and domains.
No Python eval, no untrusted SymPy strings. Scalar expressions only.
"""
import ast, hashlib, heapq, itertools, json, math, time
from pathlib import Path
import sympy as S
VERSION='0.4.0'
ZERO=(S.Integer(0),)*7

def read_json(path,limit=512000):
    b=Path(path).read_bytes()
    if len(b)>limit: raise ValueError('file size')
    return json.loads(b),hashlib.sha256(b).hexdigest()

def plus(a,b): return tuple(x+y for x,y in zip(a,b))
def scale(a,k): return tuple(k*x for x in a)
def nonzero(e): return e.is_nonzero is True

def canon(e):
    # Discard only factors proved nonzero on the declared domain. This is an
    # equivalence for e=0, not an unguarded cancellation of possible roots.
    f=S.factor_terms(S.expand(e))
    if f.is_Mul:
        f=S.Mul(*(a for a in f.args if not nonzero(a)))
    return S.expand(f)

def equal(a,b): return S.cancel(a-b)==0

class Catalog:
    def __init__(self,path=None):
        self.path=Path(path or Path(__file__).with_name('catalog.json'))
        obj,self.sha=read_json(self.path); self.info=obj['symbols']; self.symbols={};self.dims={}
        for name,d in self.info.items():
            if not name.isidentifier() or name=='pi' or len(d['dimension'])!=7 or any(type(i)!=int or abs(i)>20 for i in d['dimension']):raise ValueError('invalid symbol')
            sym=S.Symbol(name,positive=True) if d['positive'] else S.Symbol(name,real=True)
            self.symbols[name]=sym; self.dims[sym]=tuple(map(S.Integer,d['dimension']))
        self.laws={}
        for law in obj['laws']:
            if law['id'] in self.laws:raise ValueError('duplicate law')
            a,da=self.parse(law['lhs']);b,db=self.parse(law['rhs'])
            if a!=0 and b!=0 and da!=db:raise ValueError('dimension mismatch '+law['id'])
            self.laws[law['id']]=(law,a-b,da if a!=0 else db)

    def dim(self,e):
        if e.is_Number or e==S.pi: return ZERO
        if e.is_Symbol: return self.dims[e]
        if e.is_Add:
            ds={self.dim(x) for x in e.args if x!=0}
            if len(ds)>1:raise ValueError('incompatible sum')
            return next(iter(ds),ZERO)
        if e.is_Mul:
            return tuple(sum(v) for v in zip(*(self.dim(x) for x in e.args)))
        if e.is_Pow:
            a,b=e.args
            if b.is_Rational:return scale(self.dim(a),b)
            if self.dim(a)==ZERO and self.dim(b)==ZERO:return ZERO
            raise ValueError('dimensionful exponent')
        if e.func in (S.sin,S.cos,S.exp,S.log):
            if self.dim(e.args[0])!=ZERO:raise ValueError('transcendental dimension')
            return ZERO
        raise ValueError('unsupported expression: '+str(e.func))

    def parse(self,txt):
        if not isinstance(txt,str) or len(txt)>1500:raise ValueError('expression size')
        root=ast.parse(txt,mode='eval').body
        if len(list(ast.walk(root)))>180:raise ValueError('expression complexity')
        def visit(n):
            if isinstance(n,ast.Constant) and type(n.value)==int and abs(n.value)<=10**12:return S.Integer(n.value),ZERO
            if isinstance(n,ast.Name):
                if n.id=='pi':return S.pi,ZERO
                if n.id not in self.symbols:raise ValueError('unknown name '+n.id)
                x=self.symbols[n.id];return x,self.dims[x]
            if isinstance(n,ast.UnaryOp) and isinstance(n.op,(ast.UAdd,ast.USub)):
                x,d=visit(n.operand);return (-x if isinstance(n.op,ast.USub) else x),d
            if isinstance(n,ast.BinOp):
                a,da=visit(n.left);b,db=visit(n.right)
                if isinstance(n.op,(ast.Add,ast.Sub)):
                    if da!=db and a!=0 and b!=0:raise ValueError('incompatible sum')
                    return (a+b if isinstance(n.op,ast.Add) else a-b),db if a==0 else da
                if isinstance(n.op,ast.Mult):return a*b,plus(da,db)
                if isinstance(n.op,ast.Div):
                    if not nonzero(b):raise ValueError('denominator not proved nonzero')
                    return a/b,plus(da,scale(db,-1))
                if isinstance(n.op,ast.Pow):
                    if not b.is_Rational or abs(b)>8 or b.q>8:raise ValueError('unsupported power')
                    if b<0 and not nonzero(a):raise ValueError('negative power requires nonzero base')
                    if b.q!=1 and a.is_nonnegative is not True:raise ValueError('fractional power requires nonnegative base')
                    return a**b,scale(da,b)
            if isinstance(n,ast.Call) and isinstance(n.func,ast.Name) and len(n.args)==1 and not n.keywords:
                a,d=visit(n.args[0]);f=n.func.id
                if f=='sqrt':
                    if a.is_nonnegative is not True:raise ValueError('sqrt domain')
                    return S.sqrt(a),scale(d,S.Rational(1,2))
                if f in ('sin','cos','exp','log'):
                    if d!=ZERO:raise ValueError('transcendental dimension')
                    if f=='log' and a.is_positive is not True:raise ValueError('log domain')
                    return {'sin':S.sin,'cos':S.cos,'exp':S.exp,'log':S.log}[f](a),ZERO
            raise ValueError('unsupported syntax')
        return visit(root)

    def select(self,p):
        conditions=set(p['assumptions']);domains=set(p['domains']); banned=set(p.get('exclude_laws',[]))
        if not domains or not domains<={l[0]['domain'] for l in self.laws.values()}:raise ValueError('unknown domain')
        if banned-set(self.laws):raise ValueError('unknown excluded law')
        known_conditions={c for l in self.laws.values() for c in l[0]['conditions']}
        if not conditions<=known_conditions:raise ValueError('unknown condition')
        return {i:e for i,(l,e,d) in self.laws.items() if i not in banned and l['domain'] in domains and set(l['conditions'])<=conditions}

    def goal(self,p):
        target=self.symbols[p['target']]; known={self.symbols[x] for x in p['known']}
        if target in known:raise ValueError('target is known')
        return target,known

def isolated(expr,x):
    """Only globally sound, unique linear or positive quadratic inversion."""
    try: poly=S.Poly(expr,x)
    except S.PolynomialError:return None
    deg=poly.degree()
    if deg==1:
        a,b=poly.nth(1),poly.nth(0)
        if nonzero(a):return S.cancel(-b/a),'linear'
    if deg==2 and poly.nth(1)==0 and x.is_positive is True:
        a,b=poly.nth(2),poly.nth(0)
        if nonzero(a):
            r=S.cancel(-b/a)
            if r.is_positive is True:return S.sqrt(r),'positive_root'
    return None

def eliminate(a,b,x,op):
    if x not in a.free_symbols or x not in b.free_symbols:raise ValueError('absent pivot')
    if op=='substitute':
        v=isolated(b,x)
        if not v:raise ValueError('unguarded isolation')
        return canon(a.subs(x,v[0]))
    if op=='linear_eliminate':
        p,q=S.Poly(a,x),S.Poly(b,x)
        if p.degree()!=1 or q.degree()!=1:raise ValueError('not linear')
        return canon(q.nth(1)*a-p.nth(1)*b)
    if op=='resultant':
        # Polynomial in x with coefficient field of remaining symbols. All
        # denominators originate from guarded source/substitution expressions.
        p,q=S.Poly(a,x),S.Poly(b,x)
        if not 1<=p.degree()<=4 or not 1<=q.degree()<=4:raise ValueError('resultant degree')
        return canon(S.resultant(p.as_expr(),q.as_expr(),x))
    raise ValueError('unknown op')

class Search:
    def __init__(self,c,p,budget=3000,seconds=5):
        if not 1<=budget<=100000 or not 0<seconds<=3600:raise ValueError('limits')
        self.c=c;self.p=p;self.sources=c.select(p);self.target,self.known=c.goal(p)
        self.deadline=time.monotonic()+seconds;self.budget=budget;self.work=0;self.pool=[];self.seen=set();self.queue=[];self.ops={}; self.rejected=0
    def tick(self):
        if self.work>=self.budget or time.monotonic()>=self.deadline:raise TimeoutError
        self.work+=1
    def push(self,e,step,depth):
        if e==0 or not e.free_symbols or S.count_ops(e)>150 or depth>6 or len(self.pool)>=220:return
        try:self.c.dim(e)
        except ValueError:self.rejected+=1;return
        k=S.srepr(e)
        if k in self.seen or S.srepr(-e) in self.seen:return
        self.seen.add(k);idx=len(self.pool);self.pool.append((e,step,depth));
        aux=len(e.free_symbols-{self.target}-self.known)
        heapq.heappush(self.queue,(depth!=0,aux,self.target not in e.free_symbols,depth,S.count_ops(e),idx))
    def run(self):
        for i,e in self.sources.items():self.push(canon(e),{'op':'law','id':i},0)
        done=[]
        try:
            while self.queue:
                self.tick();*_,i=heapq.heappop(self.queue);a,_,dep=self.pool[i]
                if self.target in a.free_symbols:
                    v=isolated(a,self.target)
                    if v and v[0].free_symbols<=self.known and self.c.dim(v[0])==self.c.dims[self.target]:
                        # Prune to ancestors, and remap indices.
                        required=set()
                        def walk(j):
                            if j in required:return
                            required.add(j);st=self.pool[j][1]
                            for parent in st.get('parents',[]):walk(parent)
                        walk(i); ids={j:k for k,j in enumerate(sorted(required))};steps=[]
                        for j in sorted(required):
                            e,st,_=self.pool[j];st=dict(st)
                            if 'parents' in st:st['parents']=[ids[k] for k in st['parents']]
                            steps.append(st)
                        return dict(status='DERIVED',steps=steps,final=ids[i],isolation=v[1],expression=str(v[0]),latex=S.latex(S.Eq(self.target,v[0])))
                for j in done:
                    b,_,bd=self.pool[j]
                    for x in sorted((a.free_symbols&b.free_symbols)-{self.target}-self.known,key=str):
                        for op,parents in [('substitute',(i,j)),('substitute',(j,i)),('linear_eliminate',(i,j)),('resultant',(i,j))]:
                            self.tick();self.ops[op]=self.ops.get(op,0)+1
                            try:e=eliminate(self.pool[parents[0]][0],self.pool[parents[1]][0],x,op)
                            except (ValueError,S.PolynomialError,NotImplementedError,ZeroDivisionError):continue
                            self.push(e,dict(op=op,parents=list(parents),pivot=str(x)),max(dep,bd)+1)
                done.append(i)
        except TimeoutError:pass
        return dict(status='UNKNOWN')

def audit(c,p,cert):
    """Independent traversal of certificate; never trust recorded expression as proof.
    Shared SymPy algebra and primitive semantics, not a formal proof assistant.
    """
    try:
        if cert['catalog_sha256']!=c.sha or cert['status']!='DERIVED':return False
        sources=c.select(p);x,known=c.goal(p);steps=cert['steps'];rows=[]
        if not 1<=len(steps)<=220:return False
        for st in steps:
            op=st['op']
            if op=='law':e=canon(sources[st['id']])
            else:
                a,b=st['parents']
                if any(type(j)!=int or not 0<=j<len(rows) for j in (a,b)):return False
                pivot=c.symbols[st['pivot']]
                if pivot in known or pivot==x:return False
                e=eliminate(rows[a],rows[b],pivot,op)
            if e==0 or not e.free_symbols:return False
            c.dim(e);rows.append(e)
        if type(cert['final'])!=int or not 0<=cert['final']<len(rows):return False
        got=isolated(rows[cert['final']],x)
        if not got or got[1]!=cert['isolation']:return False
        v=got[0]
        # String is not parsed/evaluated: require the exact recomputed output.
        return v.free_symbols<=known and c.dim(v)==c.dims[x] and str(v)==cert['expression']
    except (KeyError,ValueError,TypeError,IndexError,S.PolynomialError,NotImplementedError,ZeroDivisionError):return False

def derive(c,p,budget=3000,seconds=5):
    se=Search(c,p,budget,seconds); start=time.monotonic();r=se.run();r.update(version=VERSION,catalog_sha256=c.sha,work=se.work,pool=len(se.pool),operator_attempts=se.ops,seconds=time.monotonic()-start,selected_laws=list(se.sources),scope='conditional algebraic consequence')
    if r['status']=='DERIVED':
        r['audit']='VERIFIED' if audit(c,p,r) else 'REJECTED'
        if r['audit']!='VERIFIED':r['status']='AUDIT_FAILED'
    return r
