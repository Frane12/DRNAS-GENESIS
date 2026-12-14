"""SEGMENT33: predeclared phase-general holdout, full rational complex
Fourier residual and moving strain bootstrap. Normalized T^3 only.
Every case recorded, no postselection or change of certificate thresholds.
"""
from pathlib import Path
import sys,json,hashlib,random
from collections import defaultdict
from itertools import combinations
from math import isqrt
HERE=Path(__file__).resolve().parent
P=HERE.parent
sys.path.insert(0,str(P/'RAW-DYNAMIC-SPLIT31'))
from check31 import F,up,rt,q2,dot,dynamic,lattice_certificate
from check30 import (Q,neg,addq,iproj,rounded,boxbern,scalarbern)
from check29 import weight,d,threshold,ceildiv
from check28 import advance

Z6=(0,)*6
Z3=(0,)*3
def conj(v):return v[:3]+tuple(-x for x in v[3:])
def proj(q,v):return iproj(q,v[:3])+iproj(q,v[3:])
def field_check(a):
    assert all(q!=Z3 and dot(q,v[:3])==0 and dot(q,v[3:])==0
               and a.get(neg(q))==conj(v) for q,v in a.items())
def cross(a,b):return(a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def canonical(q):return max(q,neg(q))
def round6(q,v):return rounded(q,v[:3])+rounded(q,v[3:])

def initial_general(case):
    rng=random.Random(case['seed']);K=case['K'];A=F(case['amplitude'])
    n=case['pairs']
    while True:
        modes=[canonical(tuple(rng.randint(-1,1) for _ in range(3)))]
        if modes[0]==Z3:continue
        while len(modes)<n:
            q=canonical(tuple(rng.randint(-K,K) for _ in range(3)))
            if q2(q)>=K*K and q not in modes:modes.append(q)
        if any(dot(p,cross(q,r)) for p,q,r in combinations(modes,3)):break
    field={}
    for q in modes:
        while True:
            x=cross(q,tuple(rng.randint(-3,3) for _ in range(3)))
            y=cross(q,tuple(rng.randint(-3,3) for _ in range(3)))
            if any(cross(x,y)):break
        # Independently transverse real and imaginary parts; fixed rational
        # amplitudes, followed by exact solenoidal integer-lattice rounding.
        a=A*F(rng.choice((2,3,4)),8);b=A*F(rng.choice((2,3,4)),8)
        v=tuple(Q*a*xj/max(map(abs,x)) for xj in x)+tuple(Q*b*yj/max(map(abs,y)) for yj in y)
        z=round6(q,v)
        assert any(z[:3]) and any(z[3:]) and any(cross(z[:3],z[3:]))
        field[q]=z;field[neg(q)]=conj(z)
    field_check(field)
    return field

def addraw(a,b):
    for q,v in b.items():
        w=a.get(q,Z6);a[q]=tuple(x+y for x,y in zip(v,w))
def raw_sym(a,b,same=False):
    # N=-Pi i sum (u_p dot q)u_q, actual complex Fourier coefficients.
    # Combine two ordered contributions before Leray projection.
    out={};aa=list(a.items());bb=aa if same else list(b.items())
    for i,(p,v) in enumerate(aa):
        vr,vi=v[:3],v[3:]
        for j in range(i+1 if same else 0,len(bb)):
            q,w=bb[j];z=addq(p,q)
            if z==Z3:continue
            wr,wi=w[:3],w[3:]
            a0,a1=dot(vr,q),dot(vi,q);b0,b1=dot(wr,p),dot(wi,p)
            if not (a0 or a1 or b0 or b1):continue
            real=tuple(a0*wi[k]+a1*wr[k]+b0*vi[k]+b1*vr[k] for k in range(3))
            imag=tuple(-a0*wr[k]+a1*wi[k]-b0*vr[k]+b1*vi[k] for k in range(3))
            u=real+imag
            if any(u):
                prev=out.get(z,Z6);out[z]=tuple(x+y for x,y in zip(prev,u))
    return {q:v for q,v in out.items() if any(v)}
def coeffraw(pol,k):
    out={}
    for i in range(k+1):
        j=k-i
        if i>j or j>=len(pol):continue
        addraw(out,raw_sym(pol[i],pol[j],i==j))
    return {q:v for q,v in out.items() if any(v)}
def nextcoef(old,raw,support,dt,nu,k):
    out={}
    for q in support:
        if q<neg(q):continue
        qq=q2(q);a=old.get(q,Z6);pn=proj(q,raw.get(q,Z6))
        v=[dt/(k+1)*(-nu*qq*x+F(y,qq*Q)) for x,y in zip(a,pn)]
        x=round6(q,v)
        if any(x):out[q]=x;out[neg(q)]=conj(x)
    field_check(out);return out
class ResourceGuard(Exception):pass
def polynomial(start,support,dt,nu):
    pol=[start];raw=[]
    for k in range(3):
        n=coeffraw(pol,k);raw.append(n)
        pol.append(nextcoef(pol[k],n,support,dt,nu,k))
        if any(abs(x)>10*Q for v in pol[-1].values() for x in v):
            raise ResourceGuard('reference coefficient exceeds fixed guard 10')
    for k in range(3,7):raw.append(coeffraw(pol,k))
    end={}
    for a in pol:addraw(end,a)
    end={q:v for q,v in end.items() if any(v)}
    field_check(end)
    if any(abs(x)>10*Q for v in end.values() for x in v):
        raise ResourceGuard('reference endpoint exceeds fixed guard 10')
    return pol,raw,end

def normbox(v):
    n=sum(max(abs(l),abs(h))**2 for l,h in v);r=isqrt(n)
    return F(r+(r*r<n),Q)
def refbox(pol):
    out={}
    for q in set().union(*(set(x) for x in pol)):
        v=[a.get(q,Z6) for a in pol]
        out[q]=normbox([boxbern([(x[i],x[i]) for x in v],3) for i in range(6)])
    return out
def resbox(pol,raw,dt,nu):
    out={}
    keys=set().union(*(set(a) for a in pol),*(set(a) for a in raw))
    for q in keys:
        qq=q2(q);assert qq>0
        den=dt.numerator*nu.denominator*qq*Q
        A=dt.denominator*nu.denominator*qq*Q
        B=dt.numerator*nu.numerator*qq*qq*Q
        C0=dt.numerator*nu.denominator
        p=[a.get(q,Z6) for a in pol]+[Z6]*4
        projected=[proj(q,a.get(q,Z6)) for a in raw]
        vals=[[] for _ in range(6)]
        for k in range(7):
            for i in range(6):
                n=(k+1)*p[k+1][i]*A+p[k][i]*B-projected[k][i]*C0
                vals[i].append((n//den,ceildiv(n,den)))
        out[q]=normbox([boxbern(x,6) for x in vals])
    return out
def signed_action(pol,K,nu,dt,soft):
    Z=[F(0)]*7
    for q in set().union(*(set(x) for x in pol)):
        w=weight(q,K,soft)[1]
        if not w:continue
        v=[a.get(q,Z6) for a in pol]
        for i in range(4):
            for j in range(i,4):
                Z[i+j]+=w*dot(v[i],v[j])*F(1 if i==j else 2,2*Q*Q)
    P0=[dt*d*nu*K*K*Z[i]+((i+1)*Z[i+1] if i<6 else 0) for i in range(7)]
    if scalarbern(Z)<=0:return F(0)
    return max(F(0),scalarbern(P0))
def donors(field,K):
    out=[]
    for s in (False,True):
        b=sum(weight(q,K,s)[0]*F(dot(v,v),2*Q*Q) for q,v in field.items())
        assert b>0
        out.append(dict(B0=str(b)))
    return out

def enrich(support,rank,n):
    pairs=sorted((q for q in rank if q>neg(q) and rank[q]>0 and q not in support),
                 key=lambda q:(-rank[q],q))[:n]
    return set(support)|{q for p in pairs for q in (p,neg(p))}
def first_support(field,n):
    raw=raw_sym(field,field,True)
    # |q| times projected nonlinear coefficient, squared, exact ranking.
    rank={q:F(dot(proj(q,v),proj(q,v)),q2(q)) for q,v in raw.items()}
    return enrich(set(field),rank,n)

def make_cells(case,field,M,support):
    K=case['K'];nu=F(case['nu']);T=1/(nu*K*K);dt=T/M
    start=dict(field)
    assert set(start)<=support and all(neg(q) in support for q in support)
    e0=F(0);out=[];action=[F(0),F(0)];positive=[0,0]
    omitted=defaultdict(F);max_modes=0
    for j in range(M):
        pol,raw,end=polynomial(start,support,dt,nu)
        assert pol[0]==start
        va=refbox(pol);fa=resbox(pol,raw,dt,nu)
        max_modes=max(max_modes,len(fa))
        for q,x in fa.items():
            if q not in support:omitted[q]=max(omitted[q],x*rt(q2(q)))
        r0=rt(sum(x*x for x in fa.values()))
        r1=rt(sum(q2(q)*x*x for q,x in fa.items()))
        # Complex coefficient w orthogonal to the real q:
        # sym(q tensor w) has operator norm |q||w|/2 (complex Euclidean
        # operator norm). Fourier triangle bound controls real strain.
        g=up(sum(rt(q2(q))*x/2 for q,x in va.items()))
        H=up(sum(q2(q)*x for q,x in va.items()))
        e0,Acell=advance(e0,(g-nu)*dt,r0*dt)
        splits=[]
        for cutoff in (0,K*K,4*K*K):
            low=rt(sum(q2(q)*x*x for q,x in fa.items() if q2(q)<=cutoff))
            high=rt(sum(x*x for q,x in fa.items() if q2(q)>cutoff))
            splits.append((low,high))
        amps=[]
        for i,soft in enumerate((False,True)):
            BU=rt(sum(weight(q,K,soft)[0]*x*x for q,x in va.items()))
            VU=rt(sum(abs(weight(q,K,soft)[1])*x*x for q,x in va.items()))
            amps.append((BU,VU))
            val=up(signed_action(pol,K,nu,dt,soft));action[i]+=val;positive[i]+=val>0
        out.append(dict(dt=dt,r0=r0,r1=r1,g=g,H=H,A=Acell,splits=splits,amps=amps))
        start=end
    return out,action,positive,omitted,max_modes

def direct_raw(pol,k):
    # Independent ordered-pair expansion using scalar complex arithmetic
    # implemented as exact pairs, rather than combined cross terms.
    out=defaultdict(lambda:[0]*6)
    for i,a in enumerate(pol):
        j=k-i
        if not 0<=j<len(pol):continue
        for p,v in a.items():
            for q,w in pol[j].items():
                s=addq(p,q);ar=dot(v[:3],q);ai=dot(v[3:],q)
                for l in range(3):
                    out[s][l]+=ar*w[l+3]+ai*w[l]
                    out[s][l+3]-=ar*w[l]-ai*w[l+3]
    return {q:tuple(v) for q,v in out.items() if any(v)}
def controls(case):
    # Sign control for two transverse real modes.
    a={(1,0,0):(0,1,0,0,0,0)};b={(0,1,0):(0,0,1,0,0,0)}
    assert raw_sym(a,b)[(1,1,0)]==(0,0,0,0,0,-1)
    field=initial_general(case);K=case['K'];nu=F(case['nu'])
    dt=1/(nu*K*K*64);support=first_support(field,16)
    pol,raw,end=polynomial(field,support,dt,nu)
    assert all(raw[k]==direct_raw(pol,k) for k in range(7))
    fa=resbox(pol,raw,dt,nu)
    for s in (F(0),F(1,2),F(1)):
        for q,b in fa.items():
            qq=q2(q)
            v=tuple(sum(F(pol[k].get(q,Z6)[i],Q)*s**k for k in range(4)) for i in range(6))
            vt=tuple(sum(F(k*pol[k].get(q,Z6)[i],Q)*s**(k-1)/dt for k in range(1,4)) for i in range(6))
            n=tuple(sum(F(proj(q,raw[k].get(q,Z6))[i],qq*Q*Q)*s**k for k in range(7)) for i in range(6))
            f=tuple(x+nu*qq*y-z for x,y,z in zip(vt,v,n))
            assert dot(f,f)<=b*b
    print('Independent general-complex ordered convolution and rational residual controls passed.',flush=True)
def main():
    import argparse
    ap=argparse.ArgumentParser();ap.add_argument('--index',type=int,required=True);args=ap.parse_args()
    protocol=json.loads((HERE/'protocol.json').read_text())
    assert len(protocol['cases'])==12 and F(protocol['threshold'])==threshold and int(protocol['rounding_scale'])==Q
    case=protocol['cases'][args.index];assert case['id']==f'H{args.index+1:02d}'
    lat=lattice_certificate();controls(case)
    field=initial_general(case);K=case['K'];nu=F(case['nu'])
    old=donors(field,K);prm=(case['id'],F(0),F(0),K,nu)
    support=first_support(field,16);ledger=[];certs=[]
    for M in (64,128):
        try:
            data,act,pos,omitted,nm=make_cells(case,field,M,support)
        except ResourceGuard as exc:
            ledger.append(dict(M=M,reference_modes=len(support),resource_guard=str(exc)));break
        Av=[up(act[i]/F(old[i]['B0'])) for i in range(2)]
        diag=dict(M=M,reference_modes=len(support),full_residual_modes=nm,
                  positive_cells=pos,Av=list(map(str,Av)),I0=str(up(sum(z['dt']*z['r0'] for z in data))),
                  I1=str(up(sum(z['dt']*z['r1'] for z in data))))
        print('reference',case['id'],diag,flush=True)
        pure=dynamic(prm,data,old,Av,False);split=dynamic(prm,data,old,Av,True)
        for tag,z in [('pure',pure),('split',split)]:
            if z['certified']:certs.append((M,tag,z))
        ledger.append(dict(reference=diag,pure=pure,split=split))
        print('comparison',case['id'],M,{k:{a:b for a,b in v.items() if a!='trace'} for k,v in [('pure',pure),('split',split)]},flush=True)
        if any(all(t['passed']) for _,_,t in certs):break
        support=enrich(support,omitted,16)
    for stage in ledger:
        for k in ('pure','split'):
            if k not in stage:continue
            last=F(0)
            for cell in stage[k]['trace']:
                assert F(cell['incoming'])==last
                assert F(cell['local'])<F(cell['cap']) and F(cell['incoming'])<F(cell['cap'])
                assert F(cell['end'])<=F(cell['local'])
                last=F(cell['end'])
    row=dict(case=case,initial_modes=len(field),initial_donor=old,
             boot=bool(certs),passed=[any(t['passed'][i] for _,_,t in certs) for i in range(2)],
             pure_boot=any(k=='pure' for _,k,_ in certs),split_boot=any(k=='split' for _,k,_ in certs))
    if certs:
        row['best_E1']=str(min(F(t['E1']) for _,_,t in certs))
        row['best_S']=[str(min(F(t['S'][i]) for _,_,t in certs)) for i in range(2)]
    print('holdout_result',row,flush=True)
    obj=dict(scope='T3 finite windows, R3 OPEN',lattice=lat,row=row,
             initial_field=[dict(q=list(q),coefficient=list(v)) for q,v in sorted(field.items())],
             scale=Q,ledger=ledger)
    p=HERE/f"result_{case['id']}.json";p.write_text(json.dumps(obj,indent=2)+'\n')
    print('sha256',hashlib.sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
