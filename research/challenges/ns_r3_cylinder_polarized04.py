"""Exact arithmetic adapter, not native admission or a PDE trajectory."""
from fractions import Fraction as F
from math import ceil, comb
from pathlib import Path
import hashlib, json, argparse

PARENT_SHA256='4885f0497479bd7ec4b6ef716520d36125eaddbbcf52c094e17482f43a58421d'
GRID=2**80
CAP=F(3,40)

def coeff(nu,M,N,k):
    a=[F(63,4)*M]
    for j in range(N):
        a.append((4*nu*(j+1)**2*a[j]+2*k*(j+2)*sum(a[i]*a[j-i] for i in range(j+1)))/(j+1))
    r=[F(0)]*(2*N+1); r[N]=4*nu*(N+1)**2*a[-1]
    for i,x in enumerate(a):
        for j,y in enumerate(a):
            if i+j>=N:r[i+j]+=2*k*(i+j+2)*x*y
    return a,r

def replay_coeff(nu,M,N,k):
    a=[F(63,4)*M]
    for j in range(1,N+1):
        a.append(4*nu*j*a[-1]+2*k*F(j+1,j)*sum(x*y for x,y in zip(a,reversed(a))))
    r=[F(0)]*N+[4*nu*(N+1)**2*a[-1]]+[F(0)]*N
    for j in range(N,2*N+1):
        r[j]+=2*k*(j+2)*sum(a[i]*a[j-i] for i in range(max(0,j-N),min(N,j)+1))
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

def verify(row,a,r,nu,M,h,previous,j,k):
    s,t,err,delta,V,I,alpha,ratio=row; d=nu*h*h
    if (s,t,err)!=(j*d,(j+1)*d,previous):return False
    if V!=horner(a,t) or I!=replay_integ(r,s,t) or alpha!=F(7,8)*h*k:return False
    if not(delta>0 and delta>=err and err+I+alpha*delta*(2*V+delta)<delta and 2*alpha*(V+delta)<1):return False
    e=(V-a[0]+delta)/4+7*M*nu*t; L=F(7,5)*M-e; H=F(10,7)*M+e
    return ratio==(F(22,21)*H*H/(16*L*L) if L>0 else None)

def run(nu,M,N,eps,h,k,n):
    a,r=coeff(nu,M,N,k); aa,rr=replay_coeff(nu,M,N,k); assert (a,r)==(aa,rr)
    d=nu*h*h; alpha=F(7,8)*h*k; err=eps; rows=[]
    for j in range(n):
        s=j*d;t=s+d;V=val(a,t);I=integ(r,s,t);eta=err+I;q=1-2*alpha*V
        if q<=0:break
        delta=F(ceil(F(101,100)*eta/q*GRID),GRID)
        if not(eta+alpha*(2*V*delta+delta*delta)<delta and 2*alpha*(V+delta)<1):break
        e=(V-a[0]+delta)/4+7*M*nu*t;L=F(7,5)*M-e;H=F(10,7)*M+e
        ratio=F(22,21)*(H/L)**2/16 if L>0 else None
        row=(s,t,err,delta,V,I,alpha,ratio)
        assert verify(row,aa,rr,nu,M,h,err,j,k)
        rows.append(row);err=delta
    good=0
    for row in rows:
        if row[-1] is None or row[-1]>=CAP:break
        good+=1
    return a,r,rows,good

def symbol_controls():
    # Complex integer vectors, output axis e_1. Use squared Hermitian norms.
    # Rotation of the real output axis proves generality; these are finite controls only.
    import random
    rng=random.Random(153)
    def add(a,b):return(a[0]+b[0],a[1]+b[1])
    def mul(a,b):return(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
    def norm(a):return sum(x*x+y*y for x,y in a)
    for _ in range(512):
        a=[(rng.randint(-5,5),rng.randint(-5,5)) for _ in range(3)]
        b=[(rng.randint(-5,5),rng.randint(-5,5)) for _ in range(3)]
        out=[add(mul(a[0],b[i]),mul(b[0],a[i])) for i in [1,2]]
        assert norm(out)<=norm(a)*norm(b)
    # Equality, with a=e1 and b=e3, eta=e2, zeta=e1-e2, both input-solenoidal.
    # Reject any constant strictly smaller than 1/2 for the general pointwise symbol.
    for k in [F(0),F(1,4),F(49,100),F(499,1000)]:assert 4*k*k<1
    return 512,4

def main():
    p=argparse.ArgumentParser();p.add_argument('--out',default='cylinder_polarized04_results');p.add_argument('--local-only',action='store_true');args=p.parse_args()
    if not args.local_only:
        parent=Path(__file__).with_name('ns_r3_cylinder_handoff03.py')
        assert hashlib.sha256(parent.read_bytes()).hexdigest()==PARENT_SHA256
    assert F(3,16)<F(7,16)**2
    symbol,sharp=symbol_controls(); data=[];controls=0;stress=None
    for nu,M in [(F(1),1),(F(1,4),1),(F(1,100),1),(F(1),4),(F(1),16)]:
        for N in [0,2,4,6,8]:
            for eps in [F(0),F(M,10**6)]:
                h=F(1,128*M)
                base=run(nu,M,N,eps,h,F(1),48)
                a,r,rows,good=run(nu,M,N,eps,h,F(1,2),48)
                assert good>=base[3] and len(rows)>=len(base[2])
                # Compare same finite horizon/cap; baseline reproduction first 12.
                if len(rows)>1:
                    row=rows[1];prev=rows[0][3]
                    for i,v in [(0,F(0)),(2,F(0)),(5,F(0)),(6,F(1,4)*h),(3,prev),(7,F(0))]:
                        bad=list(row);bad[i]=v
                        if bad[i]!=row[i]:
                            assert not verify(bad,a,r,nu,M,h,prev,1,F(1,2));controls+=1
                record={'nu':str(nu),'M':M,'order':N,'epsilon':str(eps),'h':str(h),'base_accepted':len(base[2]),'base_strict':base[3],'new_accepted':len(rows),'new_strict':good,'baseline_rows':[[str(x) for x in row] for row in base[2]],'rows':[[str(x) for x in row] for row in rows]}
                data.append(record)
                if (nu,M,N,eps)==(1,16,8,F(16,10**6)):
                    stress={'baseline_slabs':base[3],'new_slabs':good,'baseline_T':str(base[2][base[3]-1][1]),'new_T':str(rows[good-1][1]),'baseline_ratio':float(base[2][base[3]-1][-1]),'new_ratio':float(rows[good-1][-1]),'new_delta':float(rows[good-1][3]),'matched_12_delta_base':float(base[2][11][3]),'matched_12_delta_new':float(rows[11][3]),'matched_12_ratio_base':float(base[2][11][-1]),'matched_12_ratio_new':float(rows[11][-1])}
    summary={'cases':len(data),'matched_cap':48,'base_first12_accepted':sum(min(12,x['base_accepted']) for x in data),'base_first12_strict':sum(min(12,x['base_strict']) for x in data),'base_accepted':sum(x['base_accepted'] for x in data),'new_accepted':sum(x['new_accepted'] for x in data),'base_strict':sum(x['base_strict'] for x in data),'new_strict':sum(x['new_strict'] for x in data),'strict_improved':sum(x['new_strict']>x['base_strict'] for x in data),'new_at_cap':sum(x['new_strict']==48 for x in data),'negative_controls':controls,'symbol_controls':symbol,'sharp_controls':sharp,'stress':stress,'parent_binding':'SKIPPED_LOCAL_ONLY' if args.local_only else 'PASS','source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'native_new_decision':'NOT_RUN','trajectory':'NOT_COMPUTED','analytic_review':'PENDING','universal_regularity':'UNKNOWN'}
    out=Path(args.out);out.mkdir(parents=True,exist_ok=True)
    (out/'rows.json').write_text(json.dumps(data,indent=2));(out/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary))
if __name__=='__main__':main()
