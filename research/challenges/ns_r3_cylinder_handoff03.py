"""Arithmetic-only handoff; no native selection or numerical PDE evolution."""
from fractions import Fraction as F
from math import ceil, comb
from pathlib import Path
import hashlib, json, argparse

PARENT_SHA256='a6a997d154dd54a463bb13b536db73ec88ebdd09c889a214c661029089090059'
GRID=2**80
CAP=F(3,40)

def coeff(nu,M,N):
    a=[F(63,4)*M]
    for j in range(N):
        a.append((4*nu*(j+1)**2*a[j]+2*(j+2)*sum(a[i]*a[j-i] for i in range(j+1)))/(j+1))
    r=[F(0)]*N+[4*nu*(N+1)**2*a[-1]]+[F(0)]*N
    for j in range(N,2*N+1):
        r[j]+=2*(j+2)*sum(a[i]*a[j-i] for i in range(max(0,j-N),min(N,j)+1))
    return a,r

def replay_coeff(nu,M,N):
    a=[F(63,4)*M]
    for j in range(1,N+1):
        a.append(4*nu*j*a[-1]+F(2*(j+1),j)*sum(x*y for x,y in zip(a,reversed(a))))
    r=[F(0)]*(2*N+1)
    r[N]=4*nu*(N+1)**2*a[-1]
    for i,x in enumerate(a):
        for j,y in enumerate(a):
            if i+j>=N:r[i+j]+=2*(i+j+2)*x*y
    return a,r

def val(a,t):return sum(x*t**j for j,x in enumerate(a))
def horner(a,t):
    v=F(0)
    for x in reversed(a):v=v*t+x
    return v

def integ(a,s,t):return sum(x*(t**(j+1)-s**(j+1))/(j+1) for j,x in enumerate(a))
def replay_integ(a,s,t):
    d=t-s
    return sum(x*comb(j,k)*s**(j-k)*d**(k+1)/(k+1) for j,x in enumerate(a) for k in range(j+1))

def admissible(row,a,r,nu,M,h,previous,j):
    s,t,err,delta,V,I,alpha,ratio=row
    d=nu*h*h
    if (s,t,err)!=(j*d,(j+1)*d,previous):return False
    if V!=horner(a,t) or I!=replay_integ(r,s,t) or alpha!=F(7,8)*h:return False
    if not (delta>0 and delta>=err and err+I+alpha*delta*(2*V+delta)<delta and 2*alpha*(V+delta)<1):return False
    e=(V-a[0]+delta)/4+7*M*nu*t
    L=F(7,5)*M-e;H=F(10,7)*M+e
    return ratio==(F(22,21)*H*H/(16*L*L) if L>0 else None)

def run(nu,M,N,eps,h,n=12):
    a,r=coeff(nu,M,N);aa,rr=replay_coeff(nu,M,N);assert (a,r)==(aa,rr)
    d=nu*h*h;alpha=F(7,8)*h;err=eps; rows=[]
    for j in range(n):
        s=j*d;t=s+d;V=val(a,t);I=integ(r,s,t);eta=err+I;q=1-2*alpha*V
        if q<=0:break
        delta=F(ceil(F(101,100)*eta/q*GRID),GRID)
        if not (eta+alpha*(2*V*delta+delta*delta)<delta and 2*alpha*(V+delta)<1):break
        e=(V-a[0]+delta)/4+7*M*nu*t
        L=F(7,5)*M-e;H=F(10,7)*M+e
        ratio=F(22,21)*(H/L)**2/16 if L>0 else None
        row=(s,t,err,delta,V,I,alpha,ratio)
        assert admissible(row,aa,rr,nu,M,h,err,j)
        rows.append(row);err=delta
    return a,r,rows

def main():
    p=argparse.ArgumentParser();p.add_argument('--out',default='cylinder_handoff03_results');p.add_argument('--local-only',action='store_true');args=p.parse_args()
    if not args.local_only:
        parent=Path(__file__).with_name('ns_r3_continuous_bridge01.py')
        assert hashlib.sha256(parent.read_bytes()).hexdigest()==PARENT_SHA256
    # e>8/3, hence 1/(2e)<3/16<49/256, proving the heat multiplier constant.
    assert F(3,16)<F(7,16)**2
    data=[];controls=0;total=0;improved=0;stress=None
    for nu,M in [(F(1),1),(F(1,4),1),(F(1,100),1),(F(1),4),(F(1),16)]:
        for N in [0,2,4,6,8]:
            for eps in [F(0),F(M,10**6)]:
                h=F(1,128*M);a,r,rows=run(nu,M,N,eps,h);assert rows
                good=0
                for row in rows:
                    if row[-1] is None or row[-1]>=CAP:break
                    good+=1
                assert good>=1
                improved+=good>1;total+=len(rows)
                # Mutations of real second-slab rows; cannot erase residual or handoff.
                if len(rows)>1:
                    row=rows[1];prev=rows[0][3]
                    for k,v in [(0,F(0)),(2,F(0)),(5,F(0)),(6,F(1,2)*h),(3,prev),(7,F(0))]:
                        bad=list(row);bad[k]=v
                        if bad[k]!=row[k]:
                            assert not admissible(bad,a,r,nu,M,h,prev,1);controls+=1
                record={'nu':str(nu),'M':M,'order':N,'epsilon':str(eps),'h':str(h),'accepted_slabs':len(rows),'strict_cylinder_slabs':good,'rows':[[str(x) for x in row] for row in rows]}
                data.append(record)
                if (nu,M,N,eps)==(1,16,8,F(16,10**6)):
                    stress={'slabs':good,'T':str(rows[good-1][1]),'delta':str(rows[good-1][3]),'delta_decimal':float(rows[good-1][3]),'ratio_decimal':float(rows[good-1][-1])}
    summary={'cases':len(data),'accepted_slabs':total,'extended_strict_cylinder_cases':improved,'negative_controls':controls,'stress':stress,'parent_binding':'SKIPPED_LOCAL_ONLY' if args.local_only else 'PASS','source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'native_new_decision':'NOT_RUN','trajectory':'NOT_COMPUTED','analytic_review':'PENDING','universal_regularity':'UNKNOWN'}
    out=Path(args.out);out.mkdir(parents=True,exist_ok=True)
    (out/'rows.json').write_text(json.dumps(data,indent=2));(out/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary))
if __name__=='__main__':main()
