"""SEGMENT29: exact second Picard reference; full projected residual via
rational interval convolution, local dissipative bootstrap from SEGMENT28.
Normalized mean-zero T^3, frozen 48-case panel. R^3 OPEN.
"""
from pathlib import Path
import sys,json,hashlib
from collections import defaultdict
from functools import lru_cache
from math import factorial,isqrt
HERE=Path(__file__).resolve().parent
P=HERE.parent
sys.path.insert(0,str(P/'RAW-DISSIPATIVE-SEGMENT28'))
from check28 import C, lattice_certificate, advance, run_radius, cells as cells28
from check25 import F,D,up,rt,q2,dot,mul,add,verify,initial,weight,product,c,rho,d,threshold
from check26 import exint

ZERO=(F(0),)*3
Q=D

def ceildiv(n,d):
    assert d>0
    return -((-n)//d)
def fix(x):
    x=F(x)
    return (x.numerator*Q//x.denominator,ceildiv(x.numerator*Q,x.denominator))
def mulraw(a,b):
    v=(a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1])
    return min(v),max(v)
def linear(v,coef):
    l=h=0
    for (a,b),x in zip(v,coef):
        if x>=0:l+=a*x;h+=b*x
        else:l+=b*x;h+=a*x
    return l,h
def imax(i):return max(abs(i[0]),abs(i[1]))
def norm_box(v):
    n=sum(imax(x)**2 for x in v)
    r=isqrt(n)
    return F(r+(r*r<n),Q)

# Exponential-polynomial basis tau^p exp(-m*tau/K^2), tau=t/T.
def plus(a,b,sgn=1):
    out=dict(a)
    for k,v in b.items():out[k]=add(out.get(k,ZERO),mul(sgn,v))
    return {k:v for k,v in out.items() if any(v)}
def scale(a,s):return {k:mul(s,v) for k,v in a.items() if s and any(v)}
def convtime(a,b):
    raw={}
    for ((m,p),q),v in a.items():
        for ((n,j),r),w in b.items():
            z=add(q,r);s=dot(v,r)
            if not s:continue
            k=((m+n,p+j),z)
            raw[k]=add(raw.get(k,ZERO),mul(s,w))
    out={}
    for (s,q),v in raw.items():
        if not any(v):continue
        assert q2(q)>0
        v=add(v,mul(-dot(q,v)/q2(q),q))
        if any(v):out[s,q]=v
    verify(out)
    return out
def duhamel(src,K,nu):
    T=1/(nu*K*K)
    out={}
    def put(s,q,v):out[s,q]=add(out.get((s,q),ZERO),v)
    for ((m,p),q),v in src.items():
        rq=q2(q);h=F(rq-m,K*K);v=mul(T,v)
        if not h:
            put((rq,p+1),q,mul(F(1,p+1),v))
        else:
            for j in range(p+1):
                k=F((-1)**j*factorial(p),factorial(p-j))/h**(j+1)
                put((m,p-j),q,mul(k,v))
                if j==p:put((rq,0),q,mul(-k,v))
    out={k:v for k,v in out.items() if any(v)}
    verify(out)
    return out
def derivative(field,K):
    out={}
    for ((m,p),q),v in field.items():
        k=((m,p),q);out[k]=add(out.get(k,ZERO),mul(-F(m,K*K),v))
        if p:
            k=((m,p-1),q);out[k]=add(out.get(k,ZERO),mul(p,v))
    return {k:v for k,v in out.items() if any(v)}
def atzero(field):
    out={}
    for ((m,p),q),v in field.items():
        if p==0:out[q]=add(out.get(q,ZERO),v)
    return {q:v for q,v in out.items() if any(v)}
def check_reference(v,a,src,K,nu):
    T=1/(nu*K*K)
    heat={k:mul(-F(q2(k[1]),K*K),w) for k,w in v.items()}
    assert derivative(v,K)==plus(heat,scale(src,T))
    assert atzero(v)==atzero(a)
    verify(v)
def references(prm):
    geo,A,h,K,nu=prm
    a={((q2(q),0),q):v for (_,q),v in initial(geo,A,h,K).items()}
    n=convtime(a,a)
    v1=plus(a,duhamel(n,K,nu))
    n1=convtime(v1,v1)
    v2=plus(a,duhamel(n1,K,nu))
    w=plus(v2,v1,-1)
    check_reference(v1,a,n,K,nu);check_reference(v2,a,n1,K,nu)
    assert w and not atzero(w)
    return v1,v2,w,n1

# Group each signed scalar series before enclosing its time evolution.
def pack(series,K):
    s={k:F(x) for k,x in series.items() if x}
    out=[]
    for j in range(4):
        out.append([(k,fix(x)) for k,x in s.items() if x])
        if j==3:break
        ds=defaultdict(F)
        for (m,p),x in s.items():
            ds[m,p]-=F(m,K*K)*x
            if p:ds[m,p-1]+=p*x
        s={k:x for k,x in ds.items() if x}
    return out
def pack_field(field,K):
    g=defaultdict(dict)
    for (s,q),v in field.items():g[q][s]=v
    return {q:[pack({s:v[j] for s,v in x.items()},K) for j in range(3)] for q,x in g.items()}
def signatures(packed):
    return {s for pp in packed for order in pp for s,x in order}
@lru_cache(None)
def basis(s,K,j,M):
    m,p=s
    l=F(j,M);r=F(j+1,M);mid=(l+r)/2
    low,high=exint(F(m,K*K)*mid)
    a=fix(mid**p*low)[0];b=fix(mid**p*high)[1]
    sup=fix(r**p*exint(F(m,K*K)*l)[1])[1]
    return (a,b),(0,sup)
def series_sum(terms,bas,wide=False):
    l=h=0
    for s,x in terms:
        a,b=mulraw(x,bas[s][int(wide)])
        l+=a;h+=b
    return l//Q,ceildiv(h,Q)
def enclosure(p,bas,M):
    mid=series_sum(p[0],bas)
    a=imax(series_sum(p[1],bas))
    b=imax(series_sum(p[2],bas))
    z=imax(series_sum(p[3],bas,True))
    # Taylor with uniform third-derivative remainder, outward rounding.
    rad=ceildiv(a,2*M)+ceildiv(b,8*M*M)+ceildiv(z,48*M**3)
    return mid[0]-rad,mid[1]+rad
def fieldbox(g,bas,M):
    return {q:tuple(enclosure(p,bas,M) for p in v) for q,v in g.items()}

def wpair(a,b,K,soft,rate=None):
    idx=defaultdict(list)
    for (s,q),v in b.items():idx[q].append((s,v))
    out=defaultdict(F)
    for ((m,p),q),v in a.items():
        W=weight(q,K,soft)[1]
        if rate is not None:W*=rate(q)
        if not W:continue
        for (n,j),z in idx[q]:
            out[m+n,p+j]+=W*dot(v,z)
    return {k:x for k,x in out.items() if x}
def scalplus(a,b):
    out=defaultdict(F,a)
    for k,x in b.items():out[k]+=x
    return {k:x for k,x in out.items() if x}

def residual(v1,w):
    # N(v2,v2)-N(v1,v1)=N(v1,w)+N(w,v1)+N(w,w).
    # All output modes retained; real odd imaginary Fourier convention
    # as in WINDOW25. Interval products accumulate in Q^2 units before
    # exact rational Leray projection and one outward division.
    raw={}
    for a,b in ((v1,w),(w,v1),(w,w)):
        for q,x in a.items():
            for r,y in b.items():
                z=add(q,r)
                if z==(0,0,0):continue # mean-zero divergence-free identity
                al,ah=linear(x,r)
                if not (al or ah):continue
                t=raw.get(z)
                if t is None:t=raw[z]=[[0,0] for _ in range(3)]
                for k in range(3):
                    lo,hi=mulraw((al,ah),y[k]);t[k][0]+=lo;t[k][1]+=hi
    out={}
    for q,x in raw.items():
        qq=q2(q);v=[]
        for i in range(3):
            coef=[(qq if i==j else 0)-q[i]*q[j] for j in range(3)]
            l,h=linear(x,coef)
            v.append((l//(qq*Q),ceildiv(h,qq*Q)))
        out[q]=norm_box(v)
    return out

def make_cells(prm,M,ref):
    geo,A,h,K,nu=prm;T=1/(nu*K*K)
    v1,v2,w,n1=ref
    g1,g2,gw=[pack_field(v,K) for v in (v1,v2,w)]
    lam=d*nu*K*K
    pairs=[]
    for soft in (False,True):
        Z={s:x/2 for s,x in wpair(v2,v2,K,soft).items()}
        P0=scalplus(wpair(v2,n1,K,soft),
                    wpair(v2,v2,K,soft,lambda q:lam/2-nu*q2(q)))
        pairs.append((pack(Z,K),pack(P0,K)))
    sigs=set()
    for g in (g1,g2,gw):
        for v in g.values():sigs.update(signatures(v))
    for pair in pairs:sigs.update(signatures(pair))
    dt=T/M;e0=F(0);out=[]
    action=[F(0),F(0)];positive=[0,0]
    maxmodes=0
    for j in range(M):
        bas={s:basis(s,K,j,M) for s in sigs}
        x,y,z=[fieldbox(g,bas,M) for g in (g1,g2,gw)]
        fa=residual(x,z);va={q:norm_box(v) for q,v in y.items()}
        maxmodes=max(maxmodes,len(fa))
        r0=rt(sum(v*v for v in fa.values()))
        r1=rt(sum(q2(q)*v*v for q,v in fa.items()))
        g=up(sum(rt(q2(q))*v for q,v in va.items()))
        H=up(sum(q2(q)*v for q,v in va.items()))
        e0,Acell=advance(e0,(g-nu)*dt,r0*dt)
        splits=[]
        for cutoff in (0,K*K,4*K*K):
            low=rt(sum(q2(q)*v*v for q,v in fa.items() if q2(q)<=cutoff))
            high=rt(sum(v*v for q,v in fa.items() if q2(q)>cutoff))
            splits.append((low,high))
        amps=[]
        for i,soft in enumerate((False,True)):
            BU=rt(sum(weight(q,K,soft)[0]*v*v for q,v in va.items()))
            VU=rt(sum(abs(weight(q,K,soft)[1])*v*v for q,v in va.items()))
            amps.append((BU,VU))
            zp,pp=pairs[i]
            zu=enclosure(zp,bas,M)[1];pu=enclosure(pp,bas,M)[1]
            if zu>0 and pu>0:
                action[i]+=dt*F(pu,Q);positive[i]+=1
        out.append(dict(dt=dt,r0=r0,r1=r1,g=g,H=H,A=Acell,splits=splits,amps=amps))
    return out,action,positive,maxmodes

def key(r):return(r['geo'],F(r['A']),F(r['h']),r['K'],F(r['nu']))
def main():
    lat=lattice_certificate()
    p=P/'RAW-DISSIPATIVE-SEGMENT28'/'results28.json'
    assert hashlib.sha256(p.read_bytes()).hexdigest()=='004ed17e2ddf79855bc75e67302e03b6b96b88e21e7389db5455bc9e1f8f1588'
    oldfile=P/'RAW-NONRESONANT-WINDOW25'/'results25.json'
    assert hashlib.sha256(oldfile.read_bytes()).hexdigest()=='26ce6f827f410d6750b9df0fc3a80e9fe09ec51376aaacba911bdfacb03c20c9'
    old={(*key(r),r['soft']):r for r in json.loads(oldfile.read_text())['rows'] if r['method']=='picard'}
    base=json.loads(p.read_text())['rows']
    assert len(base)==48 and sum(r['boot'] for r in base)==36
    results=[];ledger=[]
    for bb in base:
        prm=key(bb);geo,A,h,K,nu=prm
        r=dict(bb)
        if bb['boot'] and all(bb['passed']):
            results.append(r);continue
        assert nu==F(1,50)
        oo=[old[(*prm,s)] for s in (False,True)]
        ref=references(prm)
        print('reference',tuple(str(x) for x in prm),'modes',[len({q for _,q in v}) for v in ref],
              'terms',[len(v) for v in ref],flush=True)
        attempts=[];diagnostics=[];certs=[]
        for M in (64,128):
            data,act,pos,nm=make_cells(prm,M,ref)
            Av=[up(act[i]/F(oo[i]['B0'])) for i in range(2)]
            olddata=cells28(prm,M)
            integ=lambda x,k:sum(t['dt']*t[k] for t in x)
            dg=dict(M=M,positive_cells=pos,Av=[str(x) for x in Av],
                    residual_modes_upper=nm,
                    I0_ratio=float(integ(data,'r0')/integ(olddata,'r0')),
                    I1_ratio=float(integ(data,'r1')/integ(olddata,'r1')))
            diagnostics.append(dg);print('diagnostic',dg,flush=True)
            for ratio in (F(1,2),F(2,3),F(3,4),F(7,8),F(15,16),F(31,32)):
                tr=run_radius(prm,data,ratio*nu/C,oo,Av)
                tr['M']=M;attempts.append(tr)
                if tr['certified']:certs.append(tr)
            if any(all(t['passed']) for t in certs):break
        if certs:
            r['boot']=True
            r['passed']=[bb['passed'][i] or any(t['passed'][i] for t in certs) for i in range(2)]
            r['best_E1']=str(min(F(t['E1']) for t in certs))
            r['best_S']=[str(min(F(t['S'][i]) for t in certs)) for i in range(2)]
        results.append(r)
        ledger.append(dict(params=[str(x) for x in prm],attempts=attempts,diagnostics=diagnostics))
        print('target',r,flush=True)
    stats=dict(parameters=48,old_boot=sum(x['boot'] for x in base),boot=sum(x['boot'] for x in results),
               old_pass=[sum(x['passed'][i] for x in base) for i in range(2)],
               passed=[sum(x['passed'][i] for x in results) for i in range(2)],
               targeted=len(ledger),attempts=sum(len(x['attempts']) for x in ledger))
    assert len(ledger)==12 and len(results)==48
    assert all(not a['boot'] or b['boot'] for a,b in zip(base,results))
    assert all(not a['passed'][i] or b['passed'][i] for a,b in zip(base,results) for i in range(2))
    print('summary',stats,flush=True)
    out=dict(scope='T3 finite windows, R3 OPEN',lattice=lat,stats=stats,rows=results,ledger=ledger)
    p=HERE/'results29.json';p.write_text(json.dumps(out,indent=2)+'\n')
    print('sha256',hashlib.sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
