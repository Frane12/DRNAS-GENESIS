"""Bounded exact search over shift- and O(2)-invariant two-scalar actions.
No target polynomial supplied. Natural units, dimensionless derivatives / Lambda^2.
Physical acceptance is deliberately limited to quadratic principal-symbol tests.
"""
import argparse, hashlib, itertools, json, time
from fractions import Fraction as Q
from pathlib import Path
import sympy as sp
import numpy as np
S,D=sp.symbols('S D',real=True)
u,v,p,q=sp.symbols('u v p q',real=True)
X=u*u-p*p; Y=v*v-q*q; Z=u*v-p*q
s_bg=X+Y; d_bg=X*Y-Z*Z

def digest(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def rational(x):return sp.Rational(x.numerator,x.denominator) if isinstance(x,Q) else sp.Rational(x)
def validate(t):
    keys={'schema','goal','max_weight','coefficient_radius','coefficient_denominator','min_speed_squared','background_max','seed','sample_count'}
    if set(t)!=keys or t['schema']!=1 or t['goal']!='background_invisible_reentrant_luminality':raise ValueError('unsupported task')
    if t['max_weight']!=4 or any(type(t[k]) is not int for k in ('coefficient_radius','coefficient_denominator','seed','sample_count')):raise ValueError('invalid task')
    if not (1<=t['coefficient_radius']<=6 and 1<=t['coefficient_denominator']<=16 and 0<=t['seed']<2**32 and 0<=t['sample_count']<=2048):raise ValueError('bounds')
    floor,limit=Q(t['min_speed_squared']),Q(t['background_max'])
    if not 0<floor<1 or not 0<limit<=2:raise ValueError('domain')
    return floor,limit

def search(t, budget=10000, seconds=30):
    floor,limit=validate(t); start=time.monotonic()
    # Generate the monomial catalogue by derivative weight, not by a target action.
    basis=[S**i*D**j for w in range(2,t['max_weight']+1) for j in range(w//2+1) for i in [w-2*j]]
    # Restriction to homogeneous backgrounds: D=0. Find its exact nullspace.
    restriction=sp.Matrix([[sp.expand(m.subs(D,0)).coeff(S,w) for m in basis] for w in range(2,t['max_weight']+1)])
    null=restriction.nullspace(); free=[sp.expand(sum(c*m for c,m in zip(col,basis))) for col in null]
    # Linear response: L_D(S,0) is the only surviving interaction contribution.
    # For this generated basis its coefficients are linear maps of the grid coordinates.
    fmap=[[Q(str(sp.diff(m,D).subs(D,0).expand().coeff(S,k))) for m in free] for k in range(3)]
    dmap=[Q(str(sp.expand(m).coeff(D,2).coeff(S,0))) for m in free]
    r=t['coefficient_radius'];den=t['coefficient_denominator']
    counts={'grid_nonzero':0,'nontrivial_linear_response':0,'interior_double_root':0,'stable_homogeneous':0}
    passed=[];complete=True
    for raw in itertools.product(range(-r,r+1),repeat=len(free)):
        if not any(raw):continue
        if counts['grid_nonzero']>=budget or time.monotonic()-start>seconds:complete=False;break
        counts['grid_nonzero']+=1
        c=tuple(Q(z,den) for z in raw)
        a,b,h=(sum(x*y for x,y in zip(row,c)) for row in fmap)
        if not any((a,b,h)):continue
        counts['nontrivial_linear_response']+=1
        # A nonconstant quadratic with f<=0 on both sides of an interior zero
        # must have a double root and negative leading coefficient.
        if h>=0 or b*b!=4*a*h:continue
        root=-b/(2*h)
        if not 0<root<limit:continue
        counts['interior_double_root']+=1
        def speed2(s):return 1+2*s*(a+b*s+h*s*s)
        points=[Q(0),limit,root,root/3]
        low=min(speed2(x) for x in points)
        if low<floor or max(speed2(x) for x in points)>1:continue
        counts['stable_homogeneous']+=1
        d=sum(x*y for x,y in zip(dmap,c))
        passed.append(dict(raw=list(raw),f=[str(a),str(b),str(h)],d=str(d),root=str(root),min_c2=str(low),before_root_min_c2=str(speed2(root/3))))
    passed.sort(key=lambda x:(sum(abs(z) for z in x['raw']),tuple(x['raw'])))
    return dict(complete=complete,counts=counts,basis=list(map(str,basis)),nullspace_basis=list(map(str,free)),candidates=passed,elapsed_s=time.monotonic()-start)

def expression(c):
    a,b,h=map(sp.Rational,c['f']);d=sp.Rational(c['d'])
    return S/2+(a+b*S+h*S**2)*D+d*D**2

def exact_hessian(c):return sp.hessian(expression(c).subs({S:s_bg,D:d_bg},simultaneous=True),[u,v,p,q]).applyfunc(sp.expand)

def blocks(H):return H[:2,:2],H[:2,2:]+H[2:,:2],-H[2:,2:]
def positive(M):return bool(M[0,0]>0 and M.det()>0)

def verify_homogeneous(c):
    # Separate symbolic calculation from the coefficient filter. Differentiates full action.
    H=exact_hessian(c).subs({p:0,q:0});K,B,G=blocks(H)
    w=u*u+v*v; f=sum(sp.Rational(a)*w**k for k,a in enumerate(c['f']))
    expected=sp.eye(2)+2*f*sp.Matrix([[v*v,-u*v],[-u*v,u*u]])
    assert (K-sp.eye(2)).applyfunc(sp.simplify)==sp.zeros(2)
    assert B.applyfunc(sp.simplify)==sp.zeros(2)
    assert (G-expected).applyfunc(sp.simplify)==sp.zeros(2)
    Hbg=expression(c).subs({S:w,D:0},simultaneous=True)
    assert sp.simplify(Hbg-w/2)==0
    return {'K':str(K),'G':str(expected),'c2_parallel':'1','c2_transverse':str(sp.factor(1+2*S*sum(sp.Rational(a)*S**k for k,a in enumerate(c['f']))))}

def eom(c):
    L=expression(c).subs({S:s_bg,D:d_bg},simultaneous=True)
    coords=[u,v,p,q];J=[sp.expand(sp.diff(L,x)) for x in coords]
    # Formal second derivatives for two real fields. Mixed partials commute.
    utt,vtt,utx,vtx,uxx,vxx=sp.symbols('phi_tt chi_tt phi_tx chi_tx phi_xx chi_xx',real=True)
    dt=[utt,vtt,utx,vtx];dx=[utx,vtx,uxx,vxx]
    equations=[sp.expand(sum(sp.diff(J[i],x)*z+sp.diff(J[i+2],x)*w for x,z,w in zip(coords,dt,dx))) for i in range(2)]
    K,B,G=blocks(exact_hessian(c));expected=K*sp.Matrix(dt[:2])+B*sp.Matrix(dt[2:])-G*sp.Matrix(dx[2:])
    assert (sp.Matrix(equations)-expected).applyfunc(sp.expand)==sp.zeros(2,1)
    return {'variables':'u=phi_t,v=chi_t,p=phi_x,q=chi_x','currents_t':[str(sp.factor(x)) for x in J[:2]],'currents_x':[str(sp.factor(x)) for x in J[2:]],'eom':[str(sp.factor(x))+' = 0' for x in equations],'principal_symbol_identity':'verified'}

def find_witness(c,t):
    H=exact_hessian(c)
    # Exact rational adversarial sweep. Test crossed derivatives near homogeneous configurations.
    for a in (sp.Rational(1,2),sp.Rational(1,4),sp.Rational(3,4)):
        for e in (sp.Rational(1,16),sp.Rational(1,32),sp.Rational(1,64),sp.Rational(1,128)):
            if a*a+e*e>sp.Rational(t['background_max']):continue
            point={u:a,v:0,p:0,q:e}; K,B,G=blocks(H.subs(point))
            if not (positive(K) and positive(G)):continue
            determinant=sp.factor((K-B-G).det())
            if determinant<0:
                # With K positive, det(K*l^2-B*l-G) -> +infinity; IVT proves a real l>1.
                lam=sp.Symbol('lambda'); poly=sp.factor((K*lam**2-B*lam-G).det())
                roots=sp.nroots(poly,maxsteps=100)
                return {'background':[str(point[x]) for x in (u,v,p,q)],'K':str(K),'B':str(B),'G':str(G),'det_at_c':str(determinant),'polynomial':str(poly),'real_roots':[float(sp.re(z)) for z in roots if abs(float(sp.im(z)))<1e-9],'status':'EXACT_SUPERLUMINAL_COUNTEREXAMPLE'}
    return {'status':'NO_WITNESS_FOUND_NOT_PROOF'}

def sample(c,t):
    rng=np.random.default_rng(t['seed']); n=t['sample_count'];A=rng.normal(size=(n,4));A=A/np.linalg.norm(A,axis=1)[:,None]*rng.uniform(0,1,size=(n,1))**.25
    A*=float(Q(t['background_max']))**.5
    fun=sp.lambdify((u,v,p,q),exact_hessian(c),'numpy')
    stable=causal=real=0;worst=0.; rows=[]
    for x in A:
        h=fun(*x);K=h[:2,:2];B=h[:2,2:]+h[2:,:2];G=-h[2:,2:]; k=float(np.linalg.eigvalsh(K)[0]);g=float(np.linalg.eigvalsh(G)[0]);st=k>1e-10 and g>1e-10
        row=dict(background=x.tolist(),min_K=k,min_G=g,positive_energy=st)
        if st:
            stable+=1
            ev=np.linalg.eigvals(np.block([[np.zeros((2,2)),np.eye(2)],[np.linalg.solve(K,G),np.linalg.solve(K,B)]]))
            if max(abs(ev.imag))<1e-8:
                real+=1;speed=float(max(abs(ev.real)));worst=max(worst,speed);causal+=speed<=1+1e-8;row['max_abs_speed']=speed
        rows.append(row)
    return dict(n=n,positive_quadratic_energy=stable,real_characteristics_among_positive=real,luminal_or_subluminal_among_positive=int(causal),max_abs_characteristic_speed=worst,rows=rows)

def general_obstruction():
    # Independent symbolic null-direction Hessian for the whole surviving family.
    A,T,b,c,r,d=sp.symbols('A T b c r d',real=True)
    # Null coordinates alpha = U+P, beta=U-P; rotate beta=(b,0).
    # S=b*A; D=-b^2*T^2/4. f(S)=-c*(S-r)^2, c>0.
    s0=b*A;d0=-b*b*T*T/4
    L=s0/2-c*(s0-r)**2*d0+d*d0*d0
    H=sp.hessian(L,[A,T]);det=sp.factor(H.det())
    expected=3*c*b**6*T**2*(d*b*b*T*T-2*c*(b*A-r)**2)/8
    assert sp.simplify(det-expected)==0
    return {'null_hessian_det':str(det),'condition':'c>0, b!=0, b*A!=r; any finite d, sufficiently small nonzero T => determinant<0','scope':'1+1 constant-gradient backgrounds near homogeneous, provided kinetic and spatial quadratic forms remain positive by continuity; no statement about other actions'}

def run(t,budget,seconds):
    started=time.monotonic()
    result=search(t,budget,seconds)
    if not result['complete'] or not result['candidates']:
        result['status']='UNKNOWN_OR_NO_GRID_CANDIDATE';return result
    selected=result['candidates'][0];result['selected']=selected;result['action']=str(sp.factor(expression(selected)))
    result['homogeneous_certificate']=verify_homogeneous(selected)
    result['euler_lagrange']=eom(selected)
    checked=[]
    for c in result['candidates']:
        if time.monotonic()-started>seconds:break
        checked.append({'coefficients':c,'witness':find_witness(c,t)})
    result['counterexamples']=checked
    result['general_obstruction']=general_obstruction()
    if time.monotonic()-started<seconds:result['numerical_panel']=sample(selected,t)
    if time.monotonic()-started<seconds:result['nonreentrant_control']={k:v for k,v in sample({'f':['-1/4','0','0'],'d':'0'},t).items() if k!='rows'}
    result['status']='HOMOGENEOUS_CANDIDATE_REFUTED_AS_GLOBAL_SUBLUMINAL' if checked and checked[0]['witness']['status']=='EXACT_SUPERLUMINAL_COUNTEREXAMPLE' else 'CANDIDATE_UNRESOLVED'
    return result

def main():
    ap=argparse.ArgumentParser();ap.add_argument('task');ap.add_argument('--seconds',type=float,default=40);ap.add_argument('--budget',type=int,default=10000);ap.add_argument('--audit');args=ap.parse_args()
    try:
        t=json.loads(Path(args.task).read_text());validate(t)
        if not 0<args.seconds<=600 or not 1<=args.budget<=100000:raise ValueError('budget')
        out=run(t,args.budget,args.seconds);out['task_sha256']=digest(args.task);out['source_sha256']=digest(__file__)
        if args.audit:
            old=json.loads(Path(args.audit).read_text());out.pop('elapsed_s',None);old.pop('elapsed_s',None)
            # Deterministic exact replay; same source, same SymPy, not independent formal proof.
            ok=out==old;print(json.dumps({'status':'VERIFIED_REPLAY' if ok else 'REJECTED_REPLAY'}));return 0 if ok else 1
        print(json.dumps(out,indent=2));return 0
    except (ValueError,KeyError,TypeError,OSError,ZeroDivisionError) as e:ap.error(str(e))
if __name__=='__main__':raise SystemExit(main())
