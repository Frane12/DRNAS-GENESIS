"""DRNAS-LYAP06: bounded functional DSL and adaptive counterexample search.
Research only: finite initial-time tests are not a global regularity proof.
"""
from fractions import Fraction as Q
from itertools import product
from random import Random
import argparse, hashlib, json, re

KEYS = ('log_E','log_Z','sqrt_E_over_nu')
ZERO = (0,0,0)
def rat(x):
    if type(x) is int and abs(x)<=1000000: return Q(x)
    if type(x) is str and re.fullmatch(r'[+-]?[0-9]{1,7}(?:/[1-9][0-9]{0,6})?',x): return Q(x)
    raise ValueError('bounded rational required')
def candidate(t):
    if type(t) is not dict or set(t)!=set(KEYS): raise ValueError('invalid functional grammar')
    p,q,c=(rat(t[k]) for k in KEYS)
    if not (q>0 and c>=0 and max(abs(p),q,c)<=16): raise ValueError('coefficient bounds')
    return p,q,c
def encode(p,q,c): return dict(zip(KEYS,map(str,(p,q,c))))
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def cross(a,b): return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))
def neg(k): return tuple(-x for x in k)
def sign(x): return (x>0)-(x<0)
def root_sign(a,b,e):
    # sign(a*sqrt(e)+b), exactly, with no numerical square root
    if e<=0: raise ValueError('positive energy required')
    if not a or not b or sign(a)==sign(b): return sign(a or b)
    return sign(a)*sign(a*a*e-b*b)
def derivative_sign(t,r,nu):
    p,q,c=candidate(t); E,Z,Ed,Zd=r
    if E<=0 or Z<=0 or nu<=0: raise ValueError('positive E,Z,nu required')
    return root_sign(p*Ed/E+q*Zd/Z,c*Ed/(2*nu),E)
def family(a,b,c,d,k):
    return [[[0,k,0],'sin',[a,0,0]],[[0,0,k],'sin',[0,b,0]],[[k,0,0],'sin',[0,0,c]],[[k,k,0],'sin',[0,0,d]]]
def family_metrics(a,b,c,d,k,nu):
    E=Q(a*a+b*b+c*c+d*d,4); Z=Q(k*k*(a*a+b*b+c*c+2*d*d),4)
    P=Q(k**4*(a*a+b*b+c*c+4*d*d),4)
    return E,Z,-2*nu*Z,-Q(a*c*d*k**3,4)-2*nu*P
# Independent exact Fourier audit: complex coefficient pairs, direct advection.
def ca(a,b): return (a[0]+b[0],a[1]+b[1])
def cm(a,b): return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def cs(a,b): return (a[0]*b,a[1]*b)
def metrics(modes,nu):
    if type(modes) is not list or not 1<=len(modes)<=8 or nu<=0: raise ValueError('invalid field')
    U={}; z=(Q(0),Q(0))
    for row in modes:
        if type(row) is not list or len(row)!=3: raise ValueError('invalid mode')
        k,w,a=row
        if type(k) is not list or len(k)!=3 or any(type(i) is not int or abs(i)>32 for i in k) or not any(k): raise ValueError('invalid wavevector')
        if type(a) is not list or len(a)!=3 or w not in ('sin','cos'): raise ValueError('invalid amplitude')
        k=tuple(k); a=tuple(rat(i) for i in a)
        if dot(k,a): raise ValueError('not solenoidal')
        for l,sgn in ((k,-1),(neg(k),1)):
            v=[(i/2,Q(0)) if w=='cos' else (Q(0),sgn*i/2) for i in a]
            U[l]=[ca(x,y) for x,y in zip(U.get(l,[z]*3),v)]
    E=Z=P=N=NZ=Q(0)
    # For energy and enstrophy inner products, pressure is orthogonal to U.
    for k,u in U.items():
        kk=dot(k,k); norm=sum(a*a+b*b for a,b in u)
        E+=norm/2; Z+=kk*norm/2; P+=kk*kk*norm/2
        adv=[z]*3
        for l,v in U.items():
            m=tuple(i-j for i,j in zip(k,l))
            if m not in U: continue
            d=z
            for a,b in zip(v,m): d=ca(d,cs(a,b))
            d=(-d[1],d[0]) # multiply by i
            adv=[ca(a,cm(d,b)) for a,b in zip(adv,U[m])]
        rate=-sum(a*c+b*d for (a,b),(c,d) in zip(u,adv))
        N+=rate; NZ+=kk*rate
    if N!=0: raise ArithmeticError('energy cancellation failed')
    return E,Z,-2*nu*Z,NZ-2*nu*P

def digest(x): return hashlib.sha256(json.dumps(x,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()
def witness(t,modes,nu):
    r=metrics(modes,nu)
    if r[0]<=0 or derivative_sign(t,r,nu)<=0: return None
    body={'candidate':t,'modes':modes,'nu':str(nu),'metrics':list(map(str,r))}
    return {'body':body,'sha256':digest(body)}
def verify(w):
    try:
        if type(w) is not dict or set(w)!={'body','sha256'}: return False
        b=w['body']
        if set(b)!={'candidate','modes','nu','metrics'} or digest(b)!=w['sha256']: return False
        nu=rat(b['nu']); r=metrics(b['modes'],nu)
        # Independent sign comparison via the original logarithmic derivative.
        p,q,c=candidate(b['candidate']); E,Z,Ed,Zd=r
        if E<=0 or Z<=0 or nu<=0 or b['metrics']!=list(map(str,r)): return False
        a=p*Ed/E+q*Zd/Z; bterm=-c*Ed/(2*nu)
        return a>0 and a*a*E>bterm*bterm
    except (ValueError,TypeError,KeyError,ArithmeticError): return False

def samples(seed,count):
    rng=Random(seed)
    for _ in range(count):
        modes=[]
        for j in range(4):
            k=tuple(rng.randint(-3,3) for _ in range(3))
            if k==ZERO: k=(1,0,0)
            a=cross(k,tuple(rng.randint(-5,5) for _ in range(3)))
            modes.append([list(k),rng.choice(('sin','cos')),list(a)])
        yield modes,Q(rng.randint(1,4),rng.randint(1,4))
def triads(seed,count):
    rng=Random(seed); done=0
    while done<count:
        k=tuple(rng.randint(-3,3) for _ in range(3)); l=tuple(rng.randint(-3,3) for _ in range(3))
        if not any(cross(k,l)): continue
        m=tuple(a+b for a,b in zip(k,l)); modes=[]
        scale=rng.choice((8,32,128))
        for n,w in zip((k,l,m),('sin','sin','sin')):
            a=cross(n,tuple(rng.randint(-4,4) for _ in range(3)))
            modes.append([list(n),w,[scale*x for x in a]])
        if not all(any(row[2]) for row in modes): continue
        yield modes,Q(rng.randint(1,4),4); done+=1

def run(seed=41206):
    # The generator uses a closed-form family; the witness checker never does.
    train=[]; rng=Random(seed)
    for i in range(100):
        a,b,c,d=[rng.randint(-20,20) for _ in range(4)]; k=rng.randint(1,4); nu=Q(rng.randint(1,4),4)
        if not any((a,b,c,d)): continue
        m=family(a,b,c,d,k); r=family_metrics(a,b,c,d,k,nu)
        if r!=metrics(m,nu): raise ArithmeticError('independent family cross-check failed')
        train.append((m,nu,r))
    # Escalation after failure: amplitude, unequal shape, then arbitrary modes.
    attack=[]
    for k,A,b in product((1,2,4,8),(16,64,256),(0,1,8)):
        m=family(2*A,b,2*A,-A,k); nu=Q(1); attack.append((m,nu,metrics(m,nu)))
    for m,nu in list(samples(seed+1,64))+list(triads(seed+3,64)):
        r=metrics(m,nu)
        if r[0]>0: attack.append((m,nu,r))
    hold=[]
    for m,nu in list(samples(seed+2,64))+list(triads(seed+4,96)):
        r=metrics(m,nu)
        if r[0]>0: hold.append((m,nu,r))
    # Fixed portfolio, feedback supplies the first failed field to subsequent candidates.
    choices=[Q(0),Q(4,25),Q(1,5),Q(1,4),Q(1,3),Q(1,2),Q(1),Q(2)]
    feedback=[]; rounds=[]; found=None
    for c in choices:
        t=encode(0,1,c); row={'candidate':t,'feedback_cases':len(feedback)}
        failure=None
        for stage,panel in [('feedback',feedback),('train',train),('adversarial',attack)]:
            for m,nu,r in panel:
                if derivative_sign(t,r,nu)>0:
                    failure=(m,nu,r); w=witness(t,m,nu)
                    if not w or not verify(w): raise ArithmeticError('unverified witness')
                    row.update(status='REFUTED',stage=stage,witness=w); break
            if failure: break
        if failure: feedback.append(failure)
        else: row['status']='TRAIN_SURVIVOR'; found=t
        rounds.append(row)
        if found: break
    holdout_witness=None
    if found:
        for m,nu,r in hold:
            if derivative_sign(found,r,nu)>0:
                holdout_witness=witness(found,m,nu)
                if not holdout_witness or not verify(holdout_witness): raise ArithmeticError('bad holdout witness')
                break
    return {'seed':seed,'training_fields':len(train),'adversarial_fields':len(attack),'holdout_fields':len(hold),'rounds':rounds,'candidate':found,'holdout_status':('REFUTED' if holdout_witness else 'NOT_REFUTED_FINITE_PANEL') if found else 'NOT_RUN','holdout_witness':holdout_witness,'verdict':'RESEARCH_ONLY','claims':[],'memory_write':'NOT_STORED','global_regularity':'UNKNOWN'}
if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('--seed',type=int,default=41206); a=p.parse_args()
    print(json.dumps(run(a.seed),indent=2,allow_nan=False))
