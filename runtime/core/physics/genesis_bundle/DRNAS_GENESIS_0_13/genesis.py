"""GENESIS 0.1: bounded exact differential-relation discovery, not a general physics solver.
Coefficients are exact rational functions of constant symbols; commuting derivatives.
Input rows mean sum(coeff * derivative(field)) = 0. Nonzero parameter denominators
must be declared as physical assumptions. No target expression is used by search.
"""
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path
from collections import deque
import json, time, argparse, hashlib
import sympy as s

VERSION='0.1.1'

def clean(d, mod=0):
    out={}
    for k,v in d.items():
        v=s.cancel(v)
        if mod:
            if not v.is_Integer: raise ValueError('GF(2) requires integer coefficients')
            v=s.Integer(int(v)%2)
        if v!=0: out[k]=v
    return out

def add(a,b,ca=1,cb=1,mod=0):
    d={k:ca*v for k,v in a.items()}
    for k,v in b.items(): d[k]=d.get(k,0)+cb*v
    return clean(d,mod)

def shift(row,axis,mod=0):
    d={}
    for (f,t,x),v in row.items():
        if f!='1': d[(f,t+(axis==0),x+(axis==1))]=v
    return clean(d,mod)

@dataclass
class Relation:
    row: dict
    trace: tuple

# A recipe stores only source-slot and operation topology, never the equation,
# coefficient, field names, parameter values, or the correct answer.
def shape(trace):
    if trace[0]=='source': return ('source',)
    if trace[0]=='D': return ('D',shape(trace[2]))
    return ('cancel',shape(trace[2]),shape(trace[3]))

def key(row):
    # Projective deduplication; division is only for fingerprinting, not evidence.
    if not row: return ()
    items=sorted(row.items()); lead=items[0][1]
    return tuple((k,s.cancel(s.sympify(v)/s.sympify(lead))) for k,v in items)

def verify(sources, result, mod=0):
    """Separate replay using formal polynomial expressions, not the search row operators."""
    jets={}
    def sym(k):
        if k[0]=='1': return s.Integer(1)
        if k not in jets: jets[k]=s.Dummy('jet_'+str(len(jets)))
        return jets[k]
    def expr(row): return s.Add(*(v*sym(k) for k,v in row.items()))
    def deriv(e,axis):
        terms=[]
        for k,z in list(jets.items()):
            f,t,x=k; terms.append(s.diff(e,z)*sym((f,t+(axis==0),x+(axis==1))))
        return s.expand(sum(terms))
    def zero(e):
        e=s.cancel(e)
        if mod:
            if not jets: return e.is_Integer and int(e)%2==0
            return all(c.is_Integer and int(c)%2==0 for c in s.Poly(e,*jets.values()).coeffs())
        return e==0
    def replay(t):
        if t[0]=='source':
            if type(t[1]) is not int or not 0<=t[1]<len(sources): raise ValueError('source index')
            return expr(sources[t[1]])
        if t[0]=='D':
            if mod or t[1] not in (0,1): raise ValueError('derivative axis')
            return deriv(replay(t[2]),t[1])
        if t[0]!='cancel': raise ValueError('invalid trace')
        pivot,aa,bb=t[1:]; a,b=replay(aa),replay(bb); z=sym(pivot)
        ca,cb=s.expand(a).coeff(z),s.expand(b).coeff(z)
        if zero(ca) or zero(cb): raise ValueError('invalid pivot')
        return s.expand(cb*a-ca*b)
    try: return bool(result.row) and zero(replay(result.trace)-expr(result.row))
    except (ValueError,IndexError,TypeError): return False

class Engine:
    def __init__(self,sources,target,*,mod=0,axes=(0,1),max_order=2,budget=5000,seconds=10):
        if mod not in (0,2) or any(a not in (0,1) for a in axes) or (mod and axes):
            raise ValueError('domain/axes')
        if max_order<0 or budget<1 or not 0<seconds<=3600: raise ValueError('limits')
        for row in sources:
            for (f,t,x),v in row.items():
                if not isinstance(f,str) or not f or not isinstance(t,int) or not isinstance(x,int) or min(t,x)<0 or t+x>max_order or (f=='1' and t+x):
                    raise ValueError('invalid field/derivative')
                v=s.sympify(v)
                if v.has(s.Float) or not v.is_rational_function(*v.free_symbols):
                    raise ValueError('coefficients must be exact rational functions')
        self.sources=[clean(r,mod) for r in sources]; self.target=set(target)|{'1'}
        self.mod=mod; self.axes=axes; self.max_order=max_order; self.budget=budget
        self.deadline=time.monotonic()+seconds; self.work=0
    def tick(self):
        if self.work>=self.budget or time.monotonic()>=self.deadline: raise TimeoutError
        self.work+=1
    def goal(self,r):
        return bool(r.row) and all(k[0] in self.target for k in r.row) and any(k[0]!='1' for k in r.row)
    def lift(self,r,axis):
        self.tick(); row=shift(r.row,axis,self.mod)
        if row and max(t+x for _,t,x in row)<=self.max_order:
            return Relation(row,('D',axis,r.trace))
    def cancel(self,a,b):
        for p in sorted(a.row.keys() & b.row.keys()):
            if p[0] in self.target: continue
            self.tick(); row=add(a.row,b.row,b.row[p],-a.row[p],self.mod)
            if row: yield Relation(row,('cancel',p,a.trace,b.trace))
    def replay_recipe(self,recipe):
        op=recipe[0]
        if op=='source':
            for i,row in enumerate(self.sources):
                self.tick(); yield Relation(row,('source',i))
        elif op=='D':
            for a in self.replay_recipe(recipe[1]):
                for axis in self.axes:
                    r=self.lift(a,axis)
                    if r: yield r
        elif op=='cancel':
            for a in self.replay_recipe(recipe[1]):
                for b in self.replay_recipe(recipe[2]):
                    if a.trace!=b.trace: yield from self.cancel(a,b)
        else: raise ValueError('invalid recipe')
    def aligned_candidates(self,a,b):
        # Generalization of a learned differentiation/cancellation recipe:
        # match derivative orders by raising BOTH rows to a common jet.
        for pa in sorted(a.row):
            if pa[0] in self.target: continue
            for pb in sorted(b.row):
                self.tick()
                if pa[0]!=pb[0]: continue
                ta,xa=max(pa[1],pb[1]),max(pa[2],pb[2]); aa,bb=a,b
                if ta+xa>self.max_order: continue
                for side,p in ((0,pa),(1,pb)):
                    obj=aa if side==0 else bb
                    for axis,count in ((0,ta-p[1]),(1,xa-p[2])):
                        for _ in range(count):
                            obj=self.lift(obj,axis) if obj and axis in self.axes else None
                    if side==0: aa=obj
                    else: bb=obj
                if aa and bb and aa.trace!=bb.trace:
                    yield from self.cancel(aa,bb)
    def generalized(self):
        # Iterative reuse of the abstract cancellation/lifting motif.
        # A beam accepts only strict reductions in the number of auxiliary terms
        # of at least one parent. This is a heuristic, not completeness.
        pool=[Relation(row,('source',i)) for i,row in enumerate(self.sources)]
        seen={key(r.row) for r in pool}
        def complexity(r):return sum(p[0] not in self.target for p in r.row)
        for _ in range(4):
            new=[]
            for a,b in combinations(pool,2):
                for r in self.aligned_candidates(a,b):
                    if self.goal(r): yield r
                    if complexity(r)<max(complexity(a),complexity(b)) and key(r.row) not in seen:
                        seen.add(key(r.row));new.append(r)
            if not new:return
            pool+=sorted(new,key=complexity)[:16]
    def discover(self,recipes=(),generalize=False):
        def accepted(r): return self.goal(r) and verify(self.sources,r,self.mod)
        try:
            # Limit speculative replay to one third of the work budget. The remaining
            # search still uses the same monotonic deadline and counts all work.
            old=self.budget; self.budget=max(1,old//3)
            try:
                if generalize and any('D' in repr(p) and 'cancel' in repr(p) for p in recipes):
                    for r in self.generalized():
                        if accepted(r): return r,'generalized_memory'
                for recipe in recipes:
                    for r in self.replay_recipe(recipe):
                        if accepted(r): return r,'memory'
            except TimeoutError: pass
            finally: self.budget=old
            pool=[]; seen=set(); queue=deque()
            def push(r):
                if r and r.row:
                    k=key(r.row)
                    if k not in seen: seen.add(k);queue.append(r)
            for i,row in enumerate(self.sources): push(Relation(row,('source',i)))
            while queue:
                self.tick(); a=queue.popleft()
                if accepted(a): return a,'search'
                for b in pool:
                    for r in self.cancel(a,b): push(r)
                for axis in self.axes: push(self.lift(a,axis))
                pool.append(a)
        except TimeoutError: pass
        return None,'UNKNOWN'


def save_memory(path,recipes):
    p=Path(path); tmp=p.with_suffix(p.suffix+'.tmp')
    tmp.write_text(json.dumps({'version':1,'recipes':recipes},indent=2)+'\n');tmp.replace(p)

def load_memory(path):
    p=Path(path)
    if p.stat().st_size>65536: raise ValueError('memory size')
    data=json.loads(p.read_text())
    if data.get('version')!=1: raise ValueError('memory version')
    def validate(x,d=0):
        if d>8 or not isinstance(x,list) or not x: raise ValueError('recipe depth')
        if x==['source']: return ('source',)
        if x[0]=='D' and len(x)==2: return ('D',validate(x[1],d+1))
        if x[0]=='cancel' and len(x)==3: return ('cancel',validate(x[1],d+1),validate(x[2],d+1))
        raise ValueError('recipe')
    if len(data['recipes'])>64: raise ValueError('too many recipes')
    return [validate(x) for x in data['recipes']]

def field(f,t=0,x=0): return (f,t,x)

def display(r):
    return ' + '.join(f'({v})*{f}[t^{t},x^{x}]' for (f,t,x),v in sorted(r.row.items()))+' = 0'

if __name__=='__main__':
    # Structured JSON interface; symbolic constants are supported through the Python API.
    p=argparse.ArgumentParser();p.add_argument('input');p.add_argument('--memory');p.add_argument('--budget',type=int,default=5000);p.add_argument('--seconds',type=float,default=10);p.add_argument('--generalize',action='store_true');p.add_argument('--learn',action='store_true');a=p.parse_args()
    raw=Path(a.input).read_bytes(); data=json.loads(raw)
    if a.memory and Path(a.memory).resolve()==Path(a.input).resolve(): p.error('memory aliases input')
    rows=[{(f,int(t),int(x)):s.Rational(v) for f,t,x,v in row} for row in data['rows']]
    e=Engine(rows,data['target'],mod=data.get('mod',0),axes=tuple(data.get('axes',[0,1])),budget=a.budget,seconds=a.seconds)
    recipes=load_memory(a.memory) if a.memory and Path(a.memory).exists() else []
    r,mode=e.discover(recipes,generalize=a.generalize)
    if a.learn and not a.memory: p.error('--learn requires --memory')
    if r and a.learn and shape(r.trace) not in recipes:
        save_memory(a.memory,(recipes+[shape(r.trace)])[-64:])
    print(json.dumps({'version':VERSION,'status':'PROVED_RELATION' if r else 'UNKNOWN','mode':mode,'work':e.work,'relation':display(r) if r else None,'row':[[f,t,x,str(v)] for (f,t,x),v in sorted(r.row.items())] if r else None,'source_sha256':hashlib.sha256(raw).hexdigest(),'trace':r.trace if r else None},indent=2))
