"""Exact controls for strain geometry, the new mixed bound and support selection."""
from adapt import inputs,prev,rt,up,q2,F,sys,HERE,PARENT,json,make_row
from gram import bern,directional,Q
from identity35 import work,sym
from collections import defaultdict
from itertools import product
from math import comb

def test(case):
    f=prev.initial_general(case);nu=F(case['nu'])
    s=prev.first_support(f,16);dt=1/(128*nu*case['K']**2)
    pol,raw,e=prev.polynomial(f,s,dt,nu)
    va=prev.refbox(pol)
    g=up(sum(rt(q2(k))*x/2 for k,x in va.items()))
    H=up(sum(q2(k)*x for k,x in va.items()))
    pair,joint,m=directional(pol,g,H)
    # Check the integral by contracting e_i e_j against 2*S(-Delta v).
    av={k:tuple(q2(k)*x for x in v) for k,v in f.items()}
    tensors={k:sym(k,v) for k,v in av.items()}
    other=work(f,prev.direct_raw([e],0))
    total=0
    for p,x in e.items():
        for q,y in e.items():
            k=prev.neg(prev.addq(p,q))
            if k not in tensors:continue
            for i,j in product(range(3),repeat=2):
                a,b=tensors[k][i][j]
                total+=a*(x[i]*y[j]-x[i+3]*y[j+3])-b*(x[i]*y[j+3]+x[i+3]*y[j])
    assert total==2*other and other!=0
    assert abs(other)<=m*Q*sum(prev.dot(v,v) for v in e.values())
    samples=0
    for t in (F(0),F(1,3),F(1,2),F(1)):
        S=[F(0)]*9;L=[F(0)]*3;T=[F(0)]*9
        for n,k in enumerate(sorted(k for k in s if k>prev.neg(k))):
            a=bern(pol,k)
            val=[sum(t**d*p.get(k,prev.Z6)[i] for d,p in enumerate(pol)) for i in range(6)]
            for i in range(6):
                assert 3*val[i]==sum(comb(3,d)*t**d*(1-t)**(3-d)*a[d][i] for d in range(4))
            # Independent rational unit phases (allowed even when not spatially compatible).
            r=F((n*17)%19-9,7)
            co=(1-r*r)/(1+r*r);si=2*r/(1+r*r)
            assert co*co+si*si==1
            u=[(val[i]*co-val[i+3]*si)/Q for i in range(3)]
            y=[-(val[i]*si+val[i+3]*co)/Q for i in range(3)]
            for i in range(3):
                L[i]+=2*q2(k)*u[i]
                for j in range(3):
                    v=k[i]*y[j]+k[j]*y[i]
                    S[3*i+j]+=v
                    T[3*i+j]+=q2(k)*v
        assert S[0]+S[4]+S[8]==T[0]+T[4]+T[8]==0
        assert sum(x*x for x in S)<=2*joint[0]**2 and sum(x*x for x in L)<=joint[1]**2
        assert sum(x*x for x in T)<=2*m**2
        for x in ((1,0,0),(1,2,-3),(5,-1,2)):
            for B,b in ((S,joint[0]),(T,m)):
                assert sum(sum(x[i]*B[3*i+j] for i in range(3))**2 for j in range(3))<=q2(x)*b**2
                samples+=1
    return samples

def verify_modes():
    # Optional slow constructor, no precomputed rankings in this function.
    for code in ('H05','H12'):
        c,f,_=inputs(code+('-64' if code=='H05' else '-74'))
        def pinned(s):
            key=code+'-'+str(len(s))
            assert s==inputs(key)[2]
            print('verified',key,flush=True)
        s0=prev.first_support(f,16)
        p0=prev.make_cells(c,f,64,s0)[3]
        s=prev.enrich(s0,p0,16);pinned(s)
        if code=='H05':
            s=prev.enrich(s0,p0,48);pinned(s)
            pinned(prev.enrich(s,prev.make_cells(c,f,128,s)[3],32))
        else:
            p=prev.make_cells(c,f,128,s)[3]
            pinned(prev.enrich(s,p,32))
            s=s|prev.first_support(f,1000)
            s=prev.enrich(s,p,120-len(s)//2);pinned(s)
            rank=defaultdict(F)
            nu=F(c['nu']);dt=1/(128*nu*c['K']**2);start=f
            for _ in range(8):
                pol,raw,start=prev.polynomial(start,s,dt,nu)
                for q,x in prev.resbox(pol,raw,dt,nu).items():
                    if q not in s:rank[q]=max(rank[q],rt(q2(q))*x)
            pinned(prev.enrich(s,rank,40))

if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    rows=[test(case) for case in json.loads((PARENT/'protocol.json').read_text())['cases']]
    print('Exact nonzero mixed identities:',len(rows),'direction tests:',sum(rows),flush=True)
    if '--modes' in sys.argv:verify_modes()
