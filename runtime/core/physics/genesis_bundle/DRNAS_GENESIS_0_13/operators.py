"""Typed symbolic operator library, explicit structured tasks. Shared SymPy backend.
Only real finite inputs except explicitly one-sided limits at infinity.
No automatic composition of these operators by the catalogue search yet.
"""
import sympy as S
from catalog_engine import ZERO,plus,scale

def run_operator(c,p):
    op=p['op']; parse=c.parse; sym=lambda n:c.symbols[n]
    def read(e):return parse(e)
    def coords():
        xs=[sym(x) for x in p['variables']]
        if not 1<=len(xs)<=4 or len(set(xs))!=len(xs):raise ValueError('coordinates')
        return xs
    def checked(e,d):
        if e.has(S.zoo,S.nan,S.oo,-S.oo,S.Integral,S.Limit,S.Derivative,S.Piecewise):raise ValueError('unsupported/nonfinite output')
        if e!=0 and c.dim(e)!=d:raise ValueError('output dimension')
        return dict(expression=str(e),latex=S.latex(e),dimension=[str(i) for i in d])
    if op in ('dimensionless_basis','dimension_match'):
        xs=coords() if len(p['variables'])<=4 else [sym(n) for n in p['variables']]
        if not 1<=len(xs)<=16 or len(set(xs))!=len(xs):raise ValueError('dimension basis variables')
        D=S.Matrix(7,len(xs),lambda i,j:c.dims[xs[j]][i])
        def record(v):return {str(x):str(k) for x,k in zip(xs,v) if k!=0}
        basis=[]
        for v in D.nullspace():
            # exact integer scaling of each rational basis vector
            v=v*S.ilcm(*[int(k.q) for k in v]) if len(v)>1 else v
            if D*v!=S.zeros(7,1):raise ValueError('nullspace verification')
            basis.append(record(v))
        out={'basis':basis,'rank':D.rank(),'scope':'dimensional candidates only; no dynamical or empirical claim'}
        if op=='dimension_match':
            x=sym(p['target'])
            if x in xs:raise ValueError('target in variables')
            try:solution,parameters=D.gauss_jordan_solve(S.Matrix(c.dims[x]))
            except ValueError:return {**out,'status':'NO_DIMENSIONAL_MATCH'}
            v=solution.subs({a:0 for a in parameters});
            if D*v!=S.Matrix(c.dims[x]):raise ValueError('dimension match verification')
            out.update(status='DIMENSIONAL_CANDIDATE',particular=record(v),formula='target monomial times an arbitrary dimensionless function of basis monomials; domains of powers must be checked')
        return out
    if op in ('diff','integrate','limit','series','expand','factor','substitute'):
        e,d=read(p['expression'])
        if op in ('expand','factor'):
            r=S.expand(e) if op=='expand' else S.factor(e);rd=d
            if S.cancel(r-e)!=0:raise ValueError('identity verification')
        elif op=='substitute':
            x=sym(p['variable']);v,vd=read(p['value']);
            if vd!=c.dims[x] and v!=0:raise ValueError('substitution dimension')
            if x.is_positive and v.is_positive is not True:raise ValueError('substitution violates positivity')
            r=e.subs(x,v);rd=d
        else:
            x=sym(p['variable']);dx=c.dims[x];n=p.get('order',1)
            if type(n)!=int or not 1<=n<=6:raise ValueError('order')
            if op=='diff':r=S.diff(e,x,n);rd=plus(d,scale(dx,-n))
            elif op=='integrate':
                # Finite definite integrals of polynomials in x only. No hidden singularities.
                poly=S.Poly(e,x);a,ad=read(p['lower']);b,bd=read(p['upper']);
                if (a!=0 and ad!=dx) or (b!=0 and bd!=dx) or x in (a.free_symbols|b.free_symbols):raise ValueError('bound dimension')
                if x.is_positive and (a.is_nonnegative is not True or b.is_nonnegative is not True):raise ValueError('bounds outside domain')
                prim=S.integrate(poly.as_expr(),x)
                if S.expand(S.diff(prim,x)-e)!=0:raise ValueError('antiderivative verification')
                r=S.expand(prim.subs(x,b)-prim.subs(x,a));rd=plus(d,dx)
            elif op=='limit':
                point=p['point']; direction=p.get('direction','+')
                if direction not in ('+','-'):raise ValueError('direction')
                if point=='inf':a=S.oo
                else:
                    a,ad=read(point)
                    if (a!=0 and ad!=dx) or x in a.free_symbols:raise ValueError('point dimension')
                    if x.is_positive and not (a.is_positive is True or (a==0 and direction=='+')):raise ValueError('limit outside domain')
                r=S.limit(e,x,a,dir=direction);rd=d
            elif op=='series':
                # Taylor polynomial about a finite point; exact derivative checks of coefficients.
                a,ad=read(p['point'])
                if (a!=0 and ad!=dx) or x in a.free_symbols:raise ValueError('point dimension')
                if x.is_positive and a.is_positive is not True:raise ValueError('expansion outside domain')
                r=S.series(e,x,a,n+1).removeO();rd=d
                for j in range(n+1):
                    if S.simplify(S.diff(e-r,x,j).subs(x,a))!=0:raise ValueError('Taylor check')
        result=checked(r,rd)
        if op=='series':result.update(order=n,scope='local Taylor polynomial, not exact equality')
        return result
    if op in ('gradient','laplacian','divergence','curl','jacobian','hessian'):
        xs=coords();ds=[c.dims[x] for x in xs]
        if op in ('gradient','laplacian','hessian'):
            e,d=read(p['expression'])
            if op=='hessian':return [[checked(S.diff(e,x,y),plus(d,scale(plus(dx,dy),-1))) for y,dy in zip(xs,ds)] for x,dx in zip(xs,ds)]
            if op=='gradient':return [checked(S.diff(e,x),plus(d,scale(dx,-1))) for x,dx in zip(xs,ds)]
            if len(set(ds))!=1:raise ValueError('incompatible coordinate dimensions')
            return checked(sum(S.diff(e,x,2) for x in xs),plus(d,scale(ds[0],-2)))
        vals=[read(v) for v in p['vector']]
        if not 1<=len(vals)<=4:raise ValueError('vector length')
        if op=='jacobian':return [[checked(S.diff(e,x),plus(d,scale(dx,-1))) for x,dx in zip(xs,ds)] for e,d in vals]
        if len(vals)!=len(xs):raise ValueError('vector size')
        if op=='divergence':
            dims=[plus(d,scale(dx,-1)) for (_,d),dx in zip(vals,ds)]
            if len(set(dims))!=1:raise ValueError('divergence dimensions')
            return checked(sum(S.diff(e,x) for (e,_),x in zip(vals,xs)),dims[0])
        if len(xs)!=3 or len(set(ds))!=1 or len({d for _,d in vals})!=1:raise ValueError('curl dimensions')
        f=[e for e,_ in vals];d=plus(vals[0][1],scale(ds[0],-1));return [checked(S.diff(f[k],xs[j])-S.diff(f[j],xs[k]),d) for j,k in ((1,2),(2,0),(0,1))]
    if op in ('dot','cross','matmul','det','trace'):
        def vec(v):
            if not 1<=len(v)<=4:raise ValueError('vector size')
            return [read(x) for x in v]
        def matrix(m):
            if not 1<=len(m)<=4 or len({len(r) for r in m})!=1:raise ValueError('matrix shape')
            v=[vec(r) for r in m];ds={d for r in v for e,d in r if e!=0}
            if len(ds)>1:raise ValueError('heterogeneous matrix dimensions')
            return S.Matrix([[e for e,d in r] for r in v]),next(iter(ds),ZERO)
        if op in ('dot','cross'):
            a,b=vec(p['a']),vec(p['b']);ad={d for e,d in a if e!=0};bd={d for e,d in b if e!=0}
            if len(a)!=len(b) or len(ad)>1 or len(bd)>1:raise ValueError('vector dimensions')
            d=plus(next(iter(ad),ZERO),next(iter(bd),ZERO));aa=S.Matrix([e for e,_ in a]);bb=S.Matrix([e for e,_ in b]);
            if op=='dot':return checked(aa.dot(bb),d)
            if len(a)!=3:raise ValueError('cross product size')
            return [checked(v,d) for v in aa.cross(bb)]
        a,ad=matrix(p['a'])
        if op=='matmul':
            b,bd=matrix(p['b']);
            if a.cols!=b.rows:raise ValueError('matrix shape')
            r=a*b;return [[checked(r[i,j],plus(ad,bd)) for j in range(r.cols)] for i in range(r.rows)]
        if a.rows!=a.cols:raise ValueError('square matrix required')
        return checked(a.det() if op=='det' else a.trace(),scale(ad,a.rows) if op=='det' else ad)
    raise ValueError('unknown operator')
