#!/usr/bin/env python3
"""R3 continuous Fourier-Taylor bridge: exact bounds, not a sampled PDE solve.
No native solver call. Analytic premises require independent review.
"""
from fractions import Fraction as F
from itertools import product
import argparse, copy, hashlib, json
from pathlib import Path

SCOPE = 'R3_SCHWARTZ_LOCALIZED_TAYLOR_GREEN_CONTINUUM_MAJORANT'
ORDERS = (0, 2, 4, 6, 8)
CASES = ((F(1), F(1)), (F(1,4), F(1)), (F(1,100), F(1)),
         (F(1), F(4)), (F(1), F(16)))

def req(ok, why):
    if not ok:
        raise ValueError(why)

def exact_support():
    modes=list(product((-1,1), repeat=3))
    for k in modes:
        c=(-F(k[0],8),F(k[1],8),F(0)) # imaginary coefficient
        req(sum(x*y for x,y in zip(k,c))==0,'solenoidal mode')
        req(sum(x*x for x in c)==F(1,32),'mode size')
    for k,l,m in product(modes,repeat=3):
        q=[a+b+c for a,b,c in zip(k,l,m)]
        req(all(abs(x)>=1 for x in q),'zero triad')
    req(3*F(7,8)**2>F(3,2)**2 and 3*F(9,8)**2<4,'support radii')
    # |c| in [7/40,3/16], |A|<=5/48; |xi-k|<1/4.
    req(F(7,40)**2<F(1,32)<F(3,16)**2,'velocity brackets')
    req(F(1,96)<F(5,48)**2 and 3*F(1,8)**2<F(1,4)**2,'potential brackets')
    req(F(7,40)-F(5,192)>F(19,128) and F(3,16)+F(5,192)<F(7,32),'packet bounds')
    req(F(1,2)*F(3,2)**4*8*F(19,128)**2*64>25,'Q lower')
    req(F(1,2)*4*14**2<21**2,'S upper')
    return {'solenoidal_modes':8,'nonzero_triples':512,'initial_signed_production':'0'}

def bounds(n,nu,m):
    a=[F(63,4)*m]
    for j in range(n):
        a.append((4*nu*(j+1)**2*a[j]+2*(j+2)*sum(a[i]*a[j-i] for i in range(j+1)))/(j+1))
    r=[]
    for j in range(n,2*n+1):
        r.append((4*nu*(j+1)**2*a[j] if j==n else F(0)) +
            2*(j+2)*sum(a[i]*a[j-i] for i in range(max(0,j-n),min(j,n)+1)))
    return a,r

def evaluate(n,nu,m,h,eps):
    req(n in ORDERS and nu>0 and m>0 and h>0 and eps>=0,'input')
    t=nu*h*h; a,r=bounds(n,nu,m)
    W=sum((a[j]*t**j for j in range(1,n+1)),F(0))
    V=a[0]+W; R=sum((x*t**j for j,x in enumerate(r,n)),F(0))
    forcing=eps+t*R; d=2*forcing; B=W+d
    image=forcing+2*h*(2*V*d+d*d); lip=2*h*(2*V+2*d)
    P=B/2*((21*m)**2+42*m*B+4*B*B/3)
    D=2*nu*(5*m-8*B)**2
    admitted=d>0 and image<d and lip<1 and 8*B<5*m and P<D
    return dict(scope=SCOPE,order=n,nu=str(nu),amplitude=str(m),h=str(h),epsilon=str(eps),
        T=str(t),a=list(map(str,a)),residual_degrees=list(range(n,2*n+1)),r=list(map(str,r)),
        V=str(V),R=str(R),delta=str(d),motion=str(B),image=str(image),lip=str(lip),
        production_upper=str(P),dissipation_lower=str(D),gap_upper=str(P-D),
        admitted=admitted,native_new_decision='NOT_RUN',continuous_field_evaluated=False,
        independent_analytic_review='PENDING',universal_regularity='UNKNOWN')

def replay(row):
    req(row['scope']==SCOPE and row['native_new_decision']=='NOT_RUN' and
        row['continuous_field_evaluated'] is False and row['independent_analytic_review']=='PENDING' and
        row['universal_regularity']=='UNKNOWN','scope/promotion')
    n=row['order']; nu,m,h,eps,t=map(F,[row[k] for k in ('nu','amplitude','h','epsilon','T')])
    req(type(n) is int and n in ORDERS and nu>0 and m>0 and h>0 and eps>=0 and t==nu*h*h,'input replay')
    a=list(map(F,row['a'])); r=list(map(F,row['r']))
    req(len(a)==n+1 and a[0]==F(63,4)*m and all(x>0 for x in a),'coefficient list')
    req(len(r)==n+1 and row['residual_degrees']==list(range(n,2*n+1)),'full residual degrees')
    # Independent convolution via all ordered coefficient pairs.
    c=[F(0)]*(2*n+1)
    for i,x in enumerate(a):
        for j,y in enumerate(a): c[i+j]+=x*y
    for j in range(n):
        req((j+1)*a[j+1]==4*nu*(j+1)**2*a[j]+2*(j+2)*c[j],'coefficient replay')
    req(all(r[j-n]==2*(j+2)*c[j]+(4*nu*(n+1)**2*a[n] if j==n else 0)
        for j in range(n,2*n+1)),'residual replay')
    def horner(z):
        y=F(0)
        for x in reversed(z): y=y*t+x
        return y
    V=horner(a); R=t**n*horner(r); d=2*(eps+t*R); B=V-a[0]+d
    # Expanded forms, no reuse of evaluate.
    I=eps+t*R+4*h*V*d+2*h*d*d; lip=4*h*(V+d)
    P=F(441,2)*m*m*B+21*m*B*B+F(2,3)*B**3
    D=2*nu*(25*m*m-80*m*B+64*B*B)
    expected=(V,R,d,B,I,lip,P,D,P-D)
    keys=('V','R','delta','motion','image','lip','production_upper','dissipation_lower','gap_upper')
    req(all(F(row[k])==v for k,v in zip(keys,expected)),'scalar replay')
    admitted=d>0 and I<d and lip<1 and 8*B<5*m and P<D
    req(row['admitted'] is admitted,'admission mismatch')
    return admitted

def run():
    support=exact_support(); rows=[]
    for nu,m in CASES:
        # Matched rational windows; no optimization over future trajectory.
        for eps in (F(0),m/F(10**6)):
            for n in ORDERS:
                r=evaluate(n,nu,m,1/(128*m),eps)
                req(replay(r),'matched-window admission');rows.append(r)
    bad=0
    for k,val in [('scope','T3'),('T','0'),('r',[]),('residual_degrees',[]),('admitted',False),
                  ('continuous_field_evaluated',True),('universal_regularity','SAT'),('epsilon','1'),('gap_upper','0')]:
        x=copy.deepcopy(rows[1]);x[k]=val
        try: replay(x)
        except (ValueError,TypeError,KeyError,ZeroDivisionError):bad+=1
        else: raise AssertionError('tamper accepted: '+k)
    for nu,m in CASES:
        x=evaluate(2,nu,m,1/(8*m),F(0))
        req(not replay(x),'overlarge time accepted');bad+=1
    result=dict(scope=SCOPE,support=support,rows=rows,admitted=len(rows),negative_controls=bad,
        native_new_decision='NOT_RUN',full_R3_trajectory='NOT_COMPUTED',independent_analytic_review='PENDING',
        universal_regularity='UNKNOWN')
    return result

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path);a=p.parse_args()
    result=run()
    for r in result['rows']:
        if r['epsilon']=='0':
            print('CONTINUOUS_BRIDGE01_ROW',json.dumps(dict(order=r['order'],nu=r['nu'],amplitude=r['amplitude'],T=float(F(r['T'])),delta=float(F(r['delta'])),gap_ratio=float(F(r['production_upper'])/F(r['dissipation_lower'])),admitted=r['admitted'])))
    print('CONTINUOUS_BRIDGE01_SUMMARY',json.dumps({k:v for k,v in result.items() if k!='rows'},sort_keys=True))
    if a.out:
        result['source_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
        a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(result,sort_keys=True,indent=2)+'\n')
if __name__=='__main__':main()
