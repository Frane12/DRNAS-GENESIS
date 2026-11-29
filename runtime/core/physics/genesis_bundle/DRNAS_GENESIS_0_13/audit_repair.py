"""Independent Fraction audit: grid optimality, certificate inequalities,
8-variable jet Hessians and exact rational controls. No SymPy/NumPy/search imports.
Analytic bounds in README_0_8 are mathematical arguments, not formally checked.
"""
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,random,sys,copy
ROOT=Path(__file__).resolve().parent
ZERO=(0,)*8

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
class Jet:
    def __init__(self,v):self.v=v if isinstance(v,dict) else {ZERO:Q(v)}
    def __add__(self,o):
        o=o if isinstance(o,Jet) else Jet(o);d=dict(self.v)
        for k,v in o.v.items():d[k]=d.get(k,Q(0))+v
        return Jet({k:v for k,v in d.items() if v})
    __radd__=__add__
    def __neg__(self):return Jet({k:-v for k,v in self.v.items()})
    def __sub__(self,o):return self+(-o)
    def __rsub__(self,o):return -self+o
    def __mul__(self,o):
        o=o if isinstance(o,Jet) else Jet(o);d={}
        for k,v in self.v.items():
            for l,w in o.v.items():
                m=tuple(a+b for a,b in zip(k,l))
                if sum(m)<=2:d[m]=d.get(m,Q(0))+v*w
        return Jet({k:v for k,v in d.items() if v})
    __rmul__=__mul__
    def __pow__(self,n):
        v=Jet(1)
        for _ in range(n):v=v*self
        return v
    def h(self,i,j):
        k=list(ZERO);k[i]+=1;k[j]+=1
        return self.v.get(tuple(k),Q(0))*(2 if i==j else 1)

def variable(v,i):
    k=list(ZERO);k[i]=1;return Jet({ZERO:v,tuple(k):Q(1)})
def Hjet(bg,a,e,r):
    j=[variable(v,i) for i,v in enumerate(bg)];u=j[:4];v=j[4:];sg=[1,-1,-1,-1]
    X=sum(s*x*x for s,x in zip(sg,u));Y=sum(s*x*x for s,x in zip(sg,v));Z=sum(s*x*y for s,x,y in zip(sg,u,v));S=X+Y;D=X*Y-Z**2
    L=S*Q(1,2)+e*S**2-a*D*(S-r)**2
    return [[L.h(i,k) for k in range(8)] for i in range(8)]
def quadratic(H,vs):
    return [[sum(x*H[i][j]*y for i,x in enumerate(v) for j,y in enumerate(w) if x and y) for w in vs] for v in vs]
def diagshift(M,s):return [[v-(s if i==j else 0) for j,v in enumerate(row)] for i,row in enumerate(M)]
def pd(M):
    M=[list(row) for row in M]
    # exact Schur complement elimination, no float
    for k in range(len(M)):
        pivot=M[k][k]
        if pivot<=0:return False
        for i in range(k+1,len(M)):
            for j in range(k+1,len(M)):M[i][j]-=M[i][k]*M[k][j]/pivot
    return True
def psd2(M):return M[0][0]>=0 and M[1][1]>=0 and M[0][0]*M[1][1]>=M[0][1]*M[1][0]
def block(H,ids,sign=1):return [[sign*H[i][j] for j in ids] for i in ids]
def null_vectors(n,sign):
    return [[Q(1),*(sign*x for x in n),Q(0),Q(0),Q(0),Q(0)],[Q(0),Q(0),Q(0),Q(0),Q(1),*(sign*x for x in n)]]
def dot(v,w):return sum(a*b for a,b in zip(v,w))
def lorentz(v,w):return v[0]*w[0]-dot(v[1:],w[1:])

def null_formula(bg,n,a,e,r,sign):
    # independently evaluate the chain rule with delta Gram entries
    u,v=bg[:4],bg[4:];X,Y,Z=lorentz(u,u),lorentz(v,v),lorentz(u,v);S=X+Y;D=X*Y-Z*Z
    p=lorentz(u,[Q(1),*(sign*x for x in n)]);q=lorentz(v,[Q(1),*(sign*x for x in n)])
    # derivative along the two null field amplitudes
    ds=[2*p,2*q];dd=[2*(Y*p-Z*q),2*(X*q-Z*p)];w=[-q,p]
    f=-a*(S-r)**2;fp=-2*a*(S-r);fpp=-2*a
    return [[(2*e+D*fpp)*ds[i]*ds[j]+fp*(ds[i]*dd[j]+dd[i]*ds[j])-2*f*w[i]*w[j] for j in range(2)] for i in range(2)]

def verify(t,res,taskhash,sourcehash,controls=True):
    assert res['task_sha256']==taskhash and res['source_sha256']==sourcehash
    prev=ROOT/'results_0_7.json';assert res['previous_sha256']==sha(prev)
    old=json.loads(prev.read_text());assert old['status']=='HOMOGENEOUS_CANDIDATE_REFUTED_AS_GLOBAL_SUBLUMINAL'
    r=Q(old['selected']['root']);assert Q(res['root'])==r and 0<r<1
    assert res['complete'] and res['status']=='BOUNDED_CLASSICAL_PRINCIPAL_SYMBOL_CERTIFICATE'
    # equivalent rational inequalities in different form
    bound=(3+r)**2/4;factor=3*r*r+15*r+14;assert Q(res['null_ratio_bound'])==bound and Q(res['hessian_interaction_factor'])==factor
    # Factor expansion: 3(1+r)^2+2+9(1+r)=14+15r+3r^2 (correct)
    counts=dict(grid=0,null_bound=0,energy_bound=0);opts=[];den=t['denominator'];margin=Q(t['energy_margin'])
    for i in range(1,t['max_a_numerator']+1):
        for j in range(t['max_e_numerator']+1):
            counts['grid']+=1;a=Q(i,den);e=Q(j,den)
            if 4*e<a*(3+r)**2:continue
            counts['null_bound']+=1;lower=1-12*e-factor*a
            if lower<margin:continue
            counts['energy_bound']+=1
            dip=8*a*r**3/(27+36*e*r)
            opts.append((dip,-e,a,lower))
    assert counts==res['counts'];dip,ne,a,lower=max(opts);e=-ne;c=res['selected']
    assert (Q(c['a']),Q(c['e']),Q(c['r']))==(a,e,r)
    assert Q(c['dip_at_r_over_3_c2'])==dip and Q(c['energy_lower'])==lower and Q(c['hessian_norm_upper'])==1-lower
    assert Q(c['null_margin'])==e-bound*a>=0
    assert res['panel']['complete'] and res['panel']['directions']==res['panel']['real_causal_directions'] # consistency, not numerical verification
    assert res['panel']['backgrounds']==res['panel']['positive_full_energy']==t['background_count']+4
    assert res['panel']['directions']==(t['background_count']+4)*t['directions_per_background']
    if not controls:return
    rng=random.Random(820071);points=[[Q(1,2),0,0,0,0,Q(1,16),0,0],[0,Q(1,2),0,0,0,0,Q(1,2),0],[Q(1,2),0,0,0,Q(1,2),0,0,0],[0]*8]
    # independent held-out rational backgrounds bounded by unit ball
    while len(points)<132:
        q=[Q(rng.randint(-8,8),16) for _ in range(8)]
        if sum(x*x for x in q)<=1:points.append(q)
    ncontrols=0;strict=0
    for bg in points:
        H=Hjet(bg,a,e,r);K=block(H,[0,4]);G=block(H,[1,2,3,5,6,7],-1)
        # proven bound gives >=lower; use slightly weaker strict lower for exact LDL
        assert pd(diagshift(K,lower-Q(1,10**8))) and pd(diagshift(G,lower-Q(1,10**8)))
        for _ in range(3):
            p,q=[Q(rng.randint(-5,5),5) for _ in range(2)];n=[(1-p*p-q*q)/(1+p*p+q*q),2*p/(1+p*p+q*q),2*q/(1+p*p+q*q)];assert dot(n,n)==1
            for sign in [-1,1]:
                N=quadratic(H,null_vectors(n,sign));assert N==null_formula(bg,n,a,e,r,sign);assert psd2(N);ncontrols+=1
                strict+=int(pd(N))
    # Exact homogeneous reentry S=r=1/2, two equal time derivatives 1/2.
    H=Hjet([Q(1,2),0,0,0,Q(1,2),0,0,0],a,e,r);K=block(H,[0,4]);G=block(H,[1,5],-1)
    v=[Q(1),Q(-1)];assert quadratic(K,[v])==quadratic(G,[v])
    # Old action on same old witness must fail null PSD.
    oldbg=[Q(1,2),0,0,0,0,Q(1,16),0,0]
    H=Hjet(oldbg,Q(1),Q(0),r);assert not psd2(quadratic(H,null_vectors([Q(1),0,0],-1)))
    return {'status':'VERIFIED_EXACT_GRID_BOUND_AND_RATIONAL_CONTROLS','grid':counts['grid'],'accepted':counts['energy_bound'],'exact_backgrounds':len(points),'exact_null_checks':ncontrols,'strict_positive_null_checks':strict,'homogeneous_return_exact':True,'old_counterexample_reproduced':True,'numerical_panel_independently_certified':False}

def main():
    task,res=map(Path,sys.argv[1:3]);t=json.loads(task.read_text());r=json.loads(res.read_text());h1=sha(task);h2=sha(ROOT/'repair_search.py')
    out=verify(t,r,h1,h2);rejected=0
    for path,val in [(('selected','a'),'1'),(('selected','e'),'0'),(('selected','energy_lower'),'1'),(('counts','energy_bound'),528),(('source_sha256',),'forged'),(('status',),'DISCOVERY')]:
        bad=copy.deepcopy(r);x=bad
        for k in path[:-1]:x=x[k]
        x[path[-1]]=val
        try:verify(t,bad,h1,h2,controls=False)
        except (AssertionError,ValueError,KeyError):rejected+=1
        else:raise AssertionError('forged certificate accepted')
    out['forgeries_rejected']=rejected;print(json.dumps(out,indent=2))
if __name__=='__main__':main()
