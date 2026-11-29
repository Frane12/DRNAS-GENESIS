"""Two-point parallel transport and bounded scalar vacuum correlation."""
import argparse,hashlib,itertools,json
from pathlib import Path
import numpy as np
import sympy as s
from scipy.integrate import solve_ivp
from advanced import Parser

def need(x,msg):
    if not x: raise ValueError(msg)

def transport(t,dual=False):
    names=t['coords'];n=len(names);need(2<=n<=4 and len(set(names))==n,'coordinates')
    p=Parser({x:'real' for x in names},['local_expression_domain']);xs=[p.env[x] for x in names]
    g=p.mat(t['metric']);need(g.shape==(n,n) and g==g.T,'metric')
    inv=g.inv();dg=[g.diff(x) for x in xs]
    gam=[(inv*s.Matrix(n,n,lambda k,j:(dg[l][k,j]+dg[j][k,l]-dg[k][l,j])/2)).applyfunc(s.simplify) for l in range(n)]
    gm=s.lambdify(xs,g,'numpy');gs=[s.lambdify(xs,a,'numpy') for a in gam]
    def metric(q):
        m=np.asarray(gm(*q),float);need(np.isfinite(m).all(),'domain');ev=np.linalg.eigvalsh(m);need(np.min(np.abs(ev))>1e-12 and sum(ev<0)==t.get('negative_directions',0),'signature');return m
    def point(a):
        q=np.array([float(v) for v in p.seq(a)]);need(q.shape==(n,) and np.isfinite(q).all(),'point');return q
    A,B=point(t['A']),point(t['B']);ga,gb=metric(A),metric(B)
    active=[i for i in range(n) if A[i]!=B[i]];paths=[('straight',[A,B])]
    for order in itertools.permutations(active):
        q=A.copy();pts=[q.copy()]
        for i in order:q[i]=B[i];pts.append(q.copy())
        if len(active)>1:paths.append(('axis:'+','.join(names[i] for i in order),pts))
    if 'waypoints' in t:
        need(len(t['waypoints'])<=8,'waypoint budget');paths.append(('supplied',[A]+[point(a) for a in t['waypoints']]+[B]))
    rows=[]
    for name,pts in paths:
        P=np.eye(n)
        for start,end in zip(pts,pts[1:]):
            d=end-start
            def rhs(z,v):
                q=start+z*d;metric(q);M=sum((d[k]*np.asarray(gs[k](*q),float) for k in range(n)),np.zeros((n,n)))
                return ((M.T if dual else -M)@v.reshape(n,n)).ravel()
            sol=solve_ivp(rhs,(0,1),P.ravel(),method='RK45' if dual else 'DOP853',rtol=2e-11,atol=2e-13,max_step=.05);need(sol.success,'integration');P=sol.y[:,-1].reshape(n,n)
        if dual:P=np.linalg.inv(P).T
        err=np.max(np.abs(P.T@gb@P-ga))/max(1,np.max(np.abs(ga)));need(err<1e-7,'metric transport check')
        row=dict(path=name,matrix=P.tolist(),metric_residual=float(err))
        if 'vector' in t:row['vector']=(P@point(t['vector'])).tolist()
        if 'tensor' in t:
            T=np.asarray(p.mat(t['tensor']),float);need(T.shape==(n,n),'tensor shape');row['tensor']=(P@T@P.T).tolist()
        rows.append(row)
    P0=np.array(rows[0]['matrix']);gap=max(float(np.max(np.abs(np.linalg.solve(P0,np.array(r['matrix']))-np.eye(n)))) for r in rows)
    return dict(rows=rows,max_loop_component=gap,path_dependence_detected=gap>1e-7)

def correlation(t):
    d,L=s.Rational(t['d']),s.Rational(t['L']);N=t['terms'];need(d>0 and L>0 and type(N)==int and 1<=N<=1024,'correlation domain')
    a=d/L;lo=1+2*sum(a*a/(a*a+n*n) for n in range(1,N+1));hi=lo+2*a*a/N
    return dict(lower_exact=str(lo),upper_exact=str(hi),lower=float(lo),upper=float(hi),terms=N)

def solve(t,dual=False):
    k=t['kind'];need(k in ('transport','correlation'),'kind');return dict(schema=1,task_sha256=hashlib.sha256(json.dumps(t,sort_keys=True).encode()).hexdigest(),kind=k,status='NUMERICAL' if k=='transport' else 'BOUNDED',**(transport(t,dual) if k=='transport' else correlation(t)))

def audit(t,c):
    try:
        a=solve(t,True)
        if t['kind']=='correlation':return a==c
        if set(a)!=set(c) or any(a[k]!=c[k] for k in ('schema','task_sha256','kind','status','path_dependence_detected')):return False
        if len(a['rows'])!=len(c['rows']) or not abs(a['max_loop_component']-c['max_loop_component'])<1e-7:return False
        for r,q in zip(a['rows'],c['rows']):
            if set(r)!=set(q) or r['path']!=q['path'] or not 0<=q['metric_residual']<1e-7:return False
            for k in set(r)-{'path','metric_residual'}:
                if np.shape(r[k])!=np.shape(q[k]) or not np.allclose(r[k],q[k],rtol=1e-7,atol=1e-8):return False
        return True
    except (ValueError,TypeError,KeyError,ArithmeticError,AssertionError):return False

def main():
    p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--audit');p.add_argument('--seconds',type=float,default=20);p.add_argument('--budget',type=int,default=2000);a=p.parse_args();t=json.loads(Path(a.task).read_text());r={'audit':'VERIFIED' if audit(t,json.loads(Path(a.audit).read_text())) else 'REJECTED'} if a.audit else solve(t);print(json.dumps(r,indent=2));return int(r.get('audit')=='REJECTED')
if __name__=='__main__':raise SystemExit(main())
