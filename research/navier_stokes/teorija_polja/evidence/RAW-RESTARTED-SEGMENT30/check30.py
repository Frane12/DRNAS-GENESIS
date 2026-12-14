"""SEGMENT30: continuous piecewise cubic spectral reference, rational full
PDE residual and Bernstein enclosures. No error reset between cells.
Frozen panel T^3, R^3 OPEN. Finite support is only a reference, not a PDE truncation.
"""
from pathlib import Path
import sys,json,hashlib
from collections import defaultdict
from functools import lru_cache
from math import comb,isqrt,lcm
HERE=Path(__file__).resolve().parent
P=HERE.parent
sys.path.insert(0,str(P/'RAW-PICARD2-SEGMENT29'))
from check29 import F,up,rt,q2,dot,weight,initial,product,d,threshold,ceildiv,references
from check28 import C,advance,run_radius,lattice_certificate
Q=9*10**18
ZERO=(0,0,0)
def neg(q):return tuple(-x for x in q)
def addq(p,q):return tuple(a+b for a,b in zip(p,q))
def iproj(q,v):
    # Return integer numerator of Leray projection, denominator |q|^2.
    qq=q2(q);s=dot(q,v)
    return tuple(qq*x-k*s for x,k in zip(v,q))
def nearest(x):
    x=F(x)
    return (2*x.numerator+x.denominator)//(2*x.denominator)
def rounded(q,v):
    # Exact divergence-free integer lattice rounding; impose conjugate symmetry.
    j=max(range(3),key=lambda j:abs(q[j]))
    k=abs(q[j]);out=[0,0,0]
    for i in range(3):
        if i!=j:out[i]=k*nearest(v[i]/k)
    s=-sum(q[i]*out[i] for i in range(3) if i!=j)
    assert s%q[j]==0
    out[j]=s//q[j]
    return tuple(out)
def field_check(a):
    assert all(q!=ZERO and dot(q,v)==0 and a.get(neg(q))==neg(v) for q,v in a.items())

def raw_sym(a,b,same=False):
    # Same-order contribution N(a,a), or both ordered cross terms.
    # Integer Fourier coefficients represent imaginary odd velocities / Q.
    out={}
    aa=list(a.items());bb=aa if same else list(b.items())
    for i,(p,v) in enumerate(aa):
        for j in range(i+1 if same else 0,len(bb)):
            q,w=bb[j];z=addq(p,q)
            if z==ZERO:continue
            s=dot(v,q);t=dot(w,p)
            if not (s or t):continue
            u=(s*w[0]+t*v[0],s*w[1]+t*v[1],s*w[2]+t*v[2])
            if not any(u):continue
            prev=out.get(z,ZERO)
            out[z]=(prev[0]+u[0],prev[1]+u[1],prev[2]+u[2])
    return {q:v for q,v in out.items() if any(v)}
def addraw(a,b):
    for q,v in b.items():
        w=a.get(q,ZERO);a[q]=tuple(x+y for x,y in zip(v,w))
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
        qq=q2(q);a=old.get(q,ZERO)
        pn=iproj(q,raw.get(q,ZERO))
        v=[dt/(k+1)*(-nu*qq*x+F(y,qq*Q)) for x,y in zip(a,pn)]
        x=rounded(q,v)
        if any(x):out[q]=x;out[neg(q)]=neg(x)
    field_check(out);return out
def polynomial(start,support,dt,nu):
    pol=[start];raw=[]
    for k in range(3):
        n=coeffraw(pol,k);raw.append(n)
        pol.append(nextcoef(pol[k],n,support,dt,nu,k))
    for k in range(3,7):raw.append(coeffraw(pol,k))
    end={}
    for a in pol:addraw(end,a)
    end={q:v for q,v in end.items() if any(v)}
    field_check(end)
    return pol,raw,end

@lru_cache(None)
def bernweights(n):
    L=lcm(*(comb(n,k) for k in range(n+1)))
    return L,tuple(tuple(comb(j,k)*(L//comb(n,k)) for k in range(j+1)) for j in range(n+1))
def boxbern(coeff,n):
    L,ws=bernweights(n)
    lo=None;hi=None
    for w in ws:
        a=sum(z*coeff[k][0] for k,z in enumerate(w))//L
        b=ceildiv(sum(z*coeff[k][1] for k,z in enumerate(w)),L)
        lo=a if lo is None else min(lo,a);hi=b if hi is None else max(hi,b)
    return lo,hi
def scalarbern(coeff):
    n=len(coeff)-1;L,ws=bernweights(n)
    return max(sum(z*coeff[k] for k,z in enumerate(w))/L for w in ws)
def normbox(v):
    n=sum(max(abs(l),abs(h))**2 for l,h in v);r=isqrt(n)
    return F(r+(r*r<n),Q)
def refbox(pol):
    out={}
    for q in set().union(*(set(x) for x in pol)):
        v=[a.get(q,ZERO) for a in pol]
        out[q]=normbox([boxbern([(x[i],x[i]) for x in v],3) for i in range(3)])
    return out
def resbox(pol,raw,dt,nu):
    # f=v_t -nu Delta v-N(v,v). Use all modes, including those absent
    # from the reference support. Each coefficient gets outward integer bounds.
    out={}
    keys=set().union(*(set(a) for a in pol),*(set(a) for a in raw))
    for q in keys:
        qq=q2(q);assert qq>0
        den=dt.numerator*nu.denominator*qq*Q
        A=dt.denominator*nu.denominator*qq*Q
        B=dt.numerator*nu.numerator*qq*qq*Q
        C0=dt.numerator*nu.denominator
        p=[a.get(q,ZERO) for a in pol]+[ZERO]*4
        proj=[iproj(q,a.get(q,ZERO)) for a in raw]
        vals=[[] for _ in range(3)]
        for k in range(7):
            for i in range(3):
                n=(k+1)*p[k+1][i]*A+p[k][i]*B-proj[k][i]*C0
                vals[i].append((n//den,ceildiv(n,den)))
        out[q]=normbox([boxbern(x,6) for x in vals])
    return out
def signed_action(pol,K,nu,dt,soft):
    # Z polynomial computed with exact coefficients.
    Z=[F(0)]*7
    for q in set().union(*(set(x) for x in pol)):
        w=weight(q,K,soft)[1]
        if not w:continue
        v=[a.get(q,ZERO) for a in pol]
        for i in range(4):
            for j in range(i,4):
                Z[i+j]+=w*dot(v[i],v[j])*F(1 if i==j else 2,2*Q*Q)
    lam=d*nu*K*K
    # dt*P_v = dZ/ds + dt*lambda*Z.
    P0=[dt*lam*Z[i]+((i+1)*Z[i+1] if i<6 else 0) for i in range(7)]
    if scalarbern(Z)<=0:return F(0)
    return max(F(0),scalarbern(P0))
def startfield(prm):
    geo,A,h,K,nu=prm
    out={}
    for (_,q),v in initial(geo,A,h,K).items():
        x=tuple(F(z)*Q for z in v)
        assert all(z.denominator==1 for z in x)
        out[q]=tuple(int(z) for z in x)
    field_check(out);return out
def make_cells(prm,M,support):
    geo,A,h,K,nu=prm;T=1/(nu*K*K);dt=T/M
    start=startfield(prm)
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
        g=up(sum(rt(q2(q))*x for q,x in va.items()))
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
def key(r):return(r['geo'],F(r['A']),F(r['h']),r['K'],F(r['nu']))
def main():
    lat=lattice_certificate()
    p=P/'RAW-PICARD2-SEGMENT29'/'results29.json'
    assert hashlib.sha256(p.read_bytes()).hexdigest()=='e2481bed68fc80f9a8532dd71265fc5415f967ff82ab4c797d32330fea90014f'
    oldfile=P/'RAW-NONRESONANT-WINDOW25'/'results25.json'
    assert hashlib.sha256(oldfile.read_bytes()).hexdigest()=='26ce6f827f410d6750b9df0fc3a80e9fe09ec51376aaacba911bdfacb03c20c9'
    old={(*key(r),r['soft']):r for r in json.loads(oldfile.read_text())['rows'] if r['method']=='picard'}
    base=json.loads(p.read_text())['rows']
    assert len(base)==48 and sum(r['boot'] for r in base)==42
    results=[];ledger=[]
    for bb in base:
        prm=key(bb);geo,A,h,K,nu=prm;r=dict(bb)
        if bb['boot'] and all(bb['passed']):
            results.append(r);continue
        oo=[old[(*prm,s)] for s in (False,True)]
        v2=references(prm)[1];support={q for _,q in v2}
        certs=[];attempts=[];diagnostics=[]
        for M in (64,128):
            data,act,pos,omitted,nm=make_cells(prm,M,support)
            Av=[up(act[i]/F(oo[i]['B0'])) for i in range(2)]
            dg=dict(M=M,reference_modes=len(support),full_residual_modes=nm,
                    positive_cells=pos,Av=[str(x) for x in Av],
                    I0=str(up(sum(z['dt']*z['r0'] for z in data))),
                    I1=str(up(sum(z['dt']*z['r1'] for z in data))))
            diagnostics.append(dg);print('diagnostic',tuple(map(str,prm)),dg,flush=True)
            for ratio in (F(1,2),F(2,3),F(3,4),F(7,8),F(15,16),F(31,32)):
                tr=run_radius(prm,data,ratio*nu/C,oo,Av)
                tr['M']=M;attempts.append(tr)
                if tr['certified']:certs.append(tr)
            if any(all(t['passed']) for t in certs):break
            # Deterministic reference refinement only; all omitted modes were
            # included in the prior residual. Keep both signs, 16 new pairs.
            pairs=sorted((q for q in omitted if q>neg(q) and omitted[q]>0),
                         key=lambda q:(-omitted[q],q))[:16]
            for q in pairs:support.add(q);support.add(neg(q))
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
    assert len(ledger)==8 and len(results)==48
    assert all(not a['boot'] or b['boot'] for a,b in zip(base,results))
    assert all(not a['passed'][i] or b['passed'][i] for a,b in zip(base,results) for i in range(2))
    print('summary',stats,flush=True)
    out=dict(scope='T3 finite windows, R3 OPEN',lattice=lat,stats=stats,rows=results,ledger=ledger)
    p=HERE/'results30.json';p.write_text(json.dumps(out,indent=2)+'\n')
    print('sha256',hashlib.sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
