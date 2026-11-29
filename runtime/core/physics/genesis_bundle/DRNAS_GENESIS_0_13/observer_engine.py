"""GENESIS: observer-aware, exact tensor diagnostics in local rational charts."""
import itertools as it,json,hashlib,argparse
from pathlib import Path
import sympy as s
from advanced import Parser,christoffel,riemann,check

def digest(t):return hashlib.sha256(json.dumps(t,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def tensors(t, independent=False):
    n=range(4);names=t['coords'];check(len(names)==4 and len(set(names))==4,'coordinates')
    p=Parser({x:'real' for x in names},['local_expression_domain']);xs=tuple(p.env[x] for x in names)
    g=p.mat(t['metric']);check(g.shape==(4,4) and g==g.T,'metric')
    point=p.seq(t['point']);check(len(point)==4 and all(x.is_Rational for x in point),'point')
    sub=dict(zip(xs,point));gp=g.subs(sub).applyfunc(s.simplify);frame=p.mat(t['frame'])
    check(frame.shape==(4,4) and all(x.is_Rational for x in frame) and frame.T*gp*frame==s.diag(-1,1,1,1),'orthonormal frame required')
    if t['kind']=='two_form':
        A=p.mat(t['tensor']).subs(sub).applyfunc(s.simplify);check(A.shape==(4,4) and A==-A.T,'two form')
        return 2,{k:A[k] for k in it.product(n,repeat=2) if A[k]!=0},frame,gp
    check(t['kind']=='metric','kind')
    if not independent:
        R=riemann(christoffel(g,g.inv(),xs),xs)
        R={k:s.simplify(sum(gp[k[0],a]*R[a][k[1]][k[2]][k[3]].subs(sub) for a in n)) for k in it.product(n,repeat=4)}
    else:
        # Direct metric-jet curvature formula, separate from advanced.riemann.
        d={(a,b,c):s.diff(g[a,b],xs[c]).subs(sub) for a,b,c in it.product(n,repeat=3)}
        dd={(a,b,c,e):s.diff(g[a,b],xs[c],xs[e]).subs(sub) for a,b,c,e in it.product(n,repeat=4)}
        C={(a,b,c):(d[a,c,b]+d[a,b,c]-d[b,c,a])/2 for a,b,c in it.product(n,repeat=3)};gi=gp.inv()
        R={}
        for a,b,c,e in it.product(n,repeat=4):
            R[a,b,c,e]=s.simplify((dd[a,e,b,c]+dd[b,c,a,e]-dd[a,c,b,e]-dd[b,e,a,c])/2+sum(gi[i,j]*(C[i,a,e]*C[j,b,c]-C[i,a,c]*C[j,b,e]) for i,j in it.product(n,repeat=2)))
    return 4,{k:v for k,v in R.items() if v!=0},frame,gp

def bins_for(rank,T,frame):
    for axis in range(rank):
        dst={}
        for k,v in T.items():
            for j in range(4):
                if frame[k[axis],j]:
                    out=k[:axis]+(j,)+k[axis+1:];dst[out]=dst.get(out,0)+frame[k[axis],j]*v
        T={k:s.simplify(v) for k,v in dst.items() if v!=0}
    bins=[s.Integer(0)]*(rank+1)
    for k,v in T.items():
        check(v.is_Rational,'rational tensor required');bins[k.count(0)]+=v*v
    return bins

def synthesize(records):
    choices=[]
    for even,odd in it.product((-1,0,1),repeat=2):
        misses=sum(bool((sum(s.Rational(b)*(even if i%2==0 else odd) for i,b in enumerate(r['bins']))>0)!=r['nonzero']) for r in records)
        choices.append({'even':even,'odd':odd,'training_misses':misses,'positive_basis':even>0 and odd>0})
    selected=[x for x in choices if x['positive_basis'] and x['training_misses']==0]
    return {'candidates':choices,'selected':selected[0] if selected else None,'rule':'contract with inverse metric plus 2*u*u^T'}

def solve(t,policy=None):
    rank,T,frame,g=tensors(t);b=bins_for(rank,T,frame);w=policy['selected'] if policy else {'even':1,'odd':1}
    check(w['even']==w['odd']==1,'uncertified policy')
    signed=sum((-1)**i*v for i,v in enumerate(b));pos=sum(v*w['even' if i%2==0 else 'odd'] for i,v in enumerate(b))
    return dict(schema=1,status='DERIVED',task_sha256=digest(t),rank=rank,lorentz_norm=str(signed),observer_norm=str(pos),bins=list(map(str,b)),nonzero=bool(T),collision=signed==0 and bool(T))

def audit(t,c):
    try:
        rank,T,frame,g=tensors(t,True);u=frame[:,0];gi=g.inv();h=gi+2*u*u.T
        # Alternative contraction directly in the original chart, without the frame transform.
        def contract(M):return s.simplify(sum(v*w*s.prod(M[i,j] for i,j in zip(k,l)) for k,v in T.items() for l,w in T.items()))
        b=bins_for(rank,T,frame);pos=contract(h);signed=contract(gi)
        if sum(b)!=pos or sum((-1)**i*v for i,v in enumerate(b))!=signed:return False
        return c==dict(schema=1,status='DERIVED',task_sha256=digest(t),rank=rank,lorentz_norm=str(signed),observer_norm=str(pos),bins=list(map(str,b)),nonzero=bool(T),collision=signed==0 and bool(T))
    except (ValueError,TypeError,KeyError,ArithmeticError,AssertionError):return False

def main():
    p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--audit');p.add_argument('--seconds',type=float,default=20);p.add_argument('--budget',type=int,default=2000);a=p.parse_args();t=json.loads(Path(a.task).read_text())
    r={'audit':'VERIFIED' if audit(t,json.loads(Path(a.audit).read_text())) else 'REJECTED'} if a.audit else solve(t)
    print(json.dumps(r,indent=2));return int(r.get('audit')=='REJECTED')
if __name__=='__main__':raise SystemExit(main())
