"""Finite exact cutoff-leakage witnesses and active-interval budget checks."""
import argparse,json,math,random
from fractions import Fraction as F
from pathlib import Path

ZERO=(0,0,0)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def scale(a,v):return tuple(a*x for x in v)
def cross(a,b):return tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3))
def high(k,N):return max(map(abs,k))>N
def conv_nl(u):
    v={}
    for p,a in u.items():
        for q,b in u.items():
            k=add(p,q)
            if k!=ZERO:v[k]=add(v.get(k,ZERO),scale(-dot(a,q),b))
    return {k:add(w,scale(-F(dot(k,w),dot(k,k)),k)) for k,w in v.items() if any(w)}
def sensitivity(s,u,v):
    """Fourier contraction ∫curl(u)·S(s)curl(v); group by strain frequency²."""
    U={k:cross(k,x) for k,x in u.items()};V={k:cross(k,x) for k,x in v.items()}
    co={}
    for k,S in s.items():
        a=dot(k,k)
        for l,w in U.items():
            z=V.get(scale(-1,add(k,l)),ZERO)
            co[a]=co.get(a,F(0))+F(dot(w,k)*dot(S,z)+dot(w,S)*dot(k,z),2)
    return co
def leaky_coeff(u,N):
    n=conv_nl(u); h={k:v for k,v in n.items() if high(k,N) and any(v)}
    a=sensitivity(h,u,u)
    for k,v in sensitivity(u,u,h).items():a[k]=a.get(k,0)+2*v
    return a,h
def ball(q2):
    if not 0<=q2<=8:raise ValueError('in this exact check use q²≤8')
    s=sum(F(3*(-1)**j,(2*j+3)*math.factorial(2*j+1))*q2**j for j in range(13))
    rem=F(3,29*math.factorial(27))*q2**13
    return s-rem,s
def near_sum(a,R):
    lo=hi=F(0)
    for k,v in a.items():
        m1,m2=ball(k*R*R)
        lo+=min(v*(1-m1),v*(1-m2));hi+=max(v*(1-m1),v*(1-m2))
    return lo,hi
def seed(seed):
    # Odd real amplitudes represent Fourier uhat=-i v, real solenoidal field.
    rng=random.Random(seed)
    K=[(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,-1,0),(1,0,1),(0,1,1),(1,1,1),(1,-1,1)]
    if seed%3==1:K=[(2,2,2),(1,-2,-2)]
    if seed%3==2:K=[(3,3,3),(1,-3,-3)]
    a={}
    for k in K:
        v=cross(k,tuple(rng.randint(-2,2) for _ in range(3)))
        if any(v):a[k]=v;a[scale(-1,k)]=scale(-1,v)
    return a, (1,2,3)[seed%3]
def plus_fields(u,v,c=1):
    return {k:add(u.get(k,ZERO),scale(c,v.get(k,ZERO))) for k in u.keys()|v.keys()}

def active_test():
    # Construction: Qn evolves affinely and is cut exactly at active signs.
    t=[F(0),F(1),F(2),F(3),F(4)]
    q=[F(-1),F(1),F(-1),F(1),F(-1)];g=F(1,3)
    J=Jf=crossq=IU=F(0);count=0
    for a,b,x,y in zip(t,t[1:],q,q[1:]):
        p=-x/(y-x)
        l,r=(p,F(1)) if x<0 else (F(0),p)
        count+=int(x<0<y)
        A=x+(y-x)*l;B=x+(y-x)*r;h=(b-a)*(r-l)
        j=h*(A*A+A*B+B*B)/3;jc=g*h*(A+B)/2
        J+=j;crossq+=jc;IU+=B-A+2*j+2*jc
        Jf+=(b-a)*g*g
    assert IU==max(q[-1],0)-max(q[0],0)+2*J+2*crossq
    assert J+max(q[-1],0)<=max(q[0],0)+IU+Jf
    return dict(recharges=count,J=str(J),Jfar=str(Jf),cross=str(crossq),signed_active_U=str(IU))
def run(out):
    examples={}
    for i in range(160):
        u,N=seed(i);a,h=leaky_coeff(u,N)
        R=F(1,2*N)
        lo,hi=near_sum(a,R)
        tag='positive' if lo>0 else 'negative' if hi<0 else None
        if tag and tag not in examples:
            inverse={k:scale(-1,v) for k,v in u.items()}
            a2,h2=leaky_coeff(inverse,N)
            assert a==a2 and h==h2 # even quartic defect and even vector quadratic nonlinearity.
            examples[tag]=dict(seed=i,radius=str(R),cutoff=N,strain_coeff={str(k):str(v) for k,v in a.items()},
                 full_stretch_defect=str(sum(a.values())),near_enclosure=[str(lo),str(hi)],
                 near_approx=float((lo+hi)/2),discarded_modes=len(h),
                 field=[dict(k=k,v=v) for k,v in u.items()])
        if len(examples)==2:break
    assert set(examples)=={'positive','negative'},examples
    common={}
    for tag,v in examples.items():
        factor=3//v['cutoff']; assert factor*v['cutoff']==3
        u={scale(factor,x['k']):tuple(x['v']) for x in v['field']}
        a,h=leaky_coeff(u,3)
        p=plus_fields(u,h);z=plus_fields(u,h,-1)
        ap=sensitivity(p,p,p);az=sensitivity(z,z,z);ah=sensitivity(h,h,h)
        assert all((ap.get(k,0)-az.get(k,0))/2-ah.get(k,0)==a.get(k,0)
                   for k in ap.keys()|az.keys()|ah.keys()|a.keys())
        lo,hi=near_sum(a,F(1,6))
        assert lo>0 if tag=='positive' else hi<0
        common[tag]=dict(cutoff=3,radius='1/6',near_enclosure=[str(lo),str(hi)],near_approx=float((lo+hi)/2))
    test=active_test()
    report=dict(scope='FINITE_EXACT_RATIONAL_T3_JETS_NO_NEW_SAT_SEARCH',examples=examples,same_cutoff_and_radius=common,active_test=test)
    print('TEMPORAL12',[(k,v['seed'],v['near_approx'],v['full_stretch_defect']) for k,v in examples.items()],{k:v['near_approx'] for k,v in common.items()},test)
    if out:
        out.mkdir(parents=True,exist_ok=False)
        (out/'temporal-exact.json').write_text(json.dumps(report,indent=2)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path);a=p.parse_args()
    run(a.out)
