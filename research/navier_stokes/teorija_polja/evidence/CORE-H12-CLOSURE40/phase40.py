"""Exact phase-sensitive Fourier square bound for H12.
No point sampling used as a supremum certificate: all convolution outputs
of the squared real fields are included. Optional exact samples audit scaling.
"""
import json,sys
from collections import defaultdict
from pathlib import Path
import closure40 as c
from gram import bern,root,sym,Q
from adapt import prev,F,up,rt,q2
HERE=Path(__file__).resolve().parent
OLD=c.directional
STATS=[]

def prod(a,b):
    ar,ai=a;br,bi=b
    return (prev.dot(ar,br)-prev.dot(ai,bi),
            prev.dot(ar,bi)+prev.dot(ai,br))

def add(acc,z,r,i,m):
    v=acc[z];v[0]+=m*r;v[1]+=m*i

def audit_sample(items,bounds):
    for x in ((0,0,0),(1,0,0),(1,2,3)):
        for tag,dim in ((0,9),(1,3),(2,9)):
            v=[0]*dim
            for k,kk,S,V in items:
                z=(sum(a*b for a,b in zip(k,x)))%4
                a,b=(S if tag!=1 else V)
                mul=kk if tag==2 else 1
                for j in range(dim):
                    v[j]+=mul*(a[j] if z==0 else -b[j] if z==1 else -a[j] if z==2 else b[j])
            assert sum(a*a for a in v)<=bounds[tag]**2

def square_bound(pol):
    modes=sorted(set().union(*pol))
    B={q:bern(pol,q) for q in modes}
    limits=[0,0,0]
    for j in range(4):
        items=[]
        for q in modes:
            v=B[q][j];a,b=v[:3],v[3:];kk=q2(q)
            if not any(v):continue
            # 2*(3Q)*S_hat and (3Q)*A v_hat.
            S=(tuple(-t for t in sym(q,b)),sym(q,a))
            V=(tuple(kk*t for t in a),tuple(kk*t for t in b))
            items.append((q,kk,S,V))
        U=[defaultdict(lambda:[0,0]) for _ in range(3)]
        for i,(q,qq,S,V) in enumerate(items):
            for j2 in range(i,len(items)):
                p,pp,T,W=items[j2];k=prev.addq(q,p)
                # Squared real fields have conjugate-symmetric coefficients.
                if k<prev.neg(k):continue
                m=1 if i==j2 else 2
                a,b=prod(S,T);d,e=prod(V,W)
                add(U[0],k,a,b,m)
                add(U[1],k,d,e,m)
                add(U[2],k,a,b,m*qq*pp)
        vals=[]
        for acc in U:
            z=acc[(0,0,0)]
            assert z[1]==0 and z[0]>=0
            sq=z[0]+2*sum(root(a*a+b*b) for k,(a,b) in acc.items() if k!=(0,0,0))
            vals.append(root(sq))
        audit_sample(items,vals)
        limits=[max(a,b) for a,b in zip(limits,vals)]
    return (up(rt(F(2,3))*F(limits[0],6*Q)),
            up(F(limits[1],3*Q)),
            up(rt(F(2,3))*F(limits[2],6*Q)))

def directional(pol,g,H):
    pair,joint,m=OLD(pol,g,H)
    gn,Hn,mn=square_bound(pol)
    G=min(joint[0],gn);L=min(joint[1],Hn);M=min(m,mn)
    STATS.append(dict(old_g=str(joint[0]),new_g=str(G),old_H=str(joint[1]),new_H=str(L),old_m=str(m),new_m=str(M)))
    print('PHASE40_RATIO',float(G/joint[0]) if joint[0] else 1,
          float(L/joint[1]) if joint[1] else 1,float(M/m) if m else 1,flush=True)
    return pair,(G,L),M

if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    c.directional=directional
    c.run(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3],bool(int(sys.argv[4])))
    (HERE/'phase40-stats.json').write_text(json.dumps(STATS,indent=2)+'\n')
