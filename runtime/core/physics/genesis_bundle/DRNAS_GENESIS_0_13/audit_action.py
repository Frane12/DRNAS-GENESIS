"""Independent Fraction-only verifier of the exact enumerated grid and counterexamples.
No SymPy, NumPy, or imports of the searcher. Numerical panel not certified.
"""
import hashlib,itertools,json,sys
from fractions import Fraction as F
from pathlib import Path
ZERO=(0,0,0,0)
class J:
    def __init__(self,a):self.a=a if isinstance(a,dict) else {ZERO:F(a)}
    def __add__(self,b):
        if not isinstance(b,J):b=J(b)
        d=dict(self.a)
        for k,v in b.a.items():d[k]=d.get(k,F(0))+v
        return J(d)
    __radd__=__add__
    def __neg__(self):return J({k:-v for k,v in self.a.items()})
    def __sub__(self,b):return self+-J(b) if not isinstance(b,J) else self+-b
    def __mul__(self,b):
        if not isinstance(b,J):b=J(b)
        d={}
        for k,v in self.a.items():
            for l,w in b.a.items():
                m=tuple(x+y for x,y in zip(k,l))
                if sum(m)<=2:d[m]=d.get(m,F(0))+v*w
        return J(d)
    __rmul__=__mul__
    def __pow__(self,n):
        a=J(1)
        for _ in range(n):a=a*self
        return a
    def hess(self,i,j):
        e=[0]*4;e[i]+=1;e[j]+=1
        return self.a.get(tuple(e),F(0))*(2 if i==j else 1)
def jet(v,i):
    e=[0]*4;e[i]=1;return J({ZERO:F(v),tuple(e):F(1)})
def det(m):return m[0][0]*m[1][1]-m[0][1]*m[1][0]
def pd(m):return m[0][0]>0 and det(m)>0

def hessian(c,bg):
    u,v,p,q=[jet(x,i) for i,x in enumerate(bg)]
    X=u*u-p*p;Y=v*v-q*q;Z=u*v-p*q;S=X+Y;D=X*Y-Z*Z
    a,b,h=map(F,c['f']);d=F(c['d'])
    L=S*F(1,2)+(J(a)+S*b+S*S*h)*D+D*D*d
    H=[[L.hess(i,j) for j in range(4)] for i in range(4)]
    K=[r[:2] for r in H[:2]];G=[[-v for v in r[2:]] for r in H[2:]]
    B=[[H[i][j+2]+H[i+2][j] for j in range(2)] for i in range(2)]
    return K,B,G

def check(task,result,task_hash,source_hash):
    assert result['task_sha256']==task_hash and result['source_sha256']==source_hash
    assert result['complete']
    r=task['coefficient_radius'];den=task['coefficient_denominator'];lim=F(task['background_max']);floor=F(task['min_speed_squared'])
    assert task['max_weight']==4 and task['goal']=='background_invisible_reentrant_luminality'
    counts=dict(grid_nonzero=0,nontrivial_linear_response=0,interior_double_root=0,stable_homogeneous=0)
    expected=[]
    for raw in itertools.product(range(-r,r+1),repeat=4):
        if raw==(0,0,0,0):continue
        counts['grid_nonzero']+=1;a,b,h,d=[F(x,den) for x in raw]
        if (a,b,h)==(0,0,0):continue
        counts['nontrivial_linear_response']+=1
        if not h<0 or b*b-4*a*h:continue
        root=-b/(2*h)
        if not 0<root<lim:continue
        counts['interior_double_root']+=1
        def c2(s):return 1+2*s*h*(s-root)**2
        low=min(c2(s) for s in (F(0),lim,root,root/3))
        if low<floor:continue
        counts['stable_homogeneous']+=1
        expected.append(dict(raw=list(raw),f=list(map(str,(a,b,h))),d=str(d),root=str(root),min_c2=str(low),before_root_min_c2=str(c2(root/3))))
    expected.sort(key=lambda c:(sum(abs(z) for z in c['raw']),tuple(c['raw'])))
    assert result['counts']==counts and result['candidates']==expected and result['selected']==expected[0]
    assert len(result['counterexamples'])==len(expected)
    for c,item in zip(expected,result['counterexamples']):
        assert c==item['coefficients'];w=item['witness'];assert w['status']=='EXACT_SUPERLUMINAL_COUNTEREXAMPLE'
        bg=list(map(F,w['background']));assert len(bg)==4 and sum(x*x for x in bg)<=lim
        K,B,G=hessian(c,bg);assert pd(K) and pd(G)
        N=[[K[i][j]-B[i][j]-G[i][j] for j in range(2)] for i in range(2)]
        assert det(N)<0 and det(N)==F(w['det_at_c'])
    assert result['status']=='HOMOGENEOUS_CANDIDATE_REFUTED_AS_GLOBAL_SUBLUMINAL'
    # Exact quadratic response at distinct homogeneous backgrounds; not a substitute for symbolic identity.
    c=expected[0]
    for u,v in [(F(0),F(0)),(F(1,2),F(0)),(F(1,4),F(1,2)),(F(1,2),F(1,2))]:
        K,B,G=hessian(c,[u,v,0,0]);S=u*u+v*v;a,b,h=map(F,c['f']);f=a+b*S+h*S*S
        assert K==[[1,0],[0,1]] and B==[[0,0],[0,0]]
        assert G==[[1+2*f*v*v,-2*f*u*v],[-2*f*u*v,1+2*f*u*u]]
    return {'status':'VERIFIED_EXACT_GRID_AND_WITNESSES','grid':counts['grid_nonzero'],'counterexamples':len(expected),'homogeneous_rational_controls':4,'numerical_panel_certified':False}

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
if __name__=='__main__':
    task,res=sys.argv[1:];print(json.dumps(check(json.loads(Path(task).read_text()),json.loads(Path(res).read_text()),sha(task),sha(Path(__file__).with_name('action_search.py')))))
