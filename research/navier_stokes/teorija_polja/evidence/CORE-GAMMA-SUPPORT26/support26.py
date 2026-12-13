"""Exact initial observable-jet cutoff audit, not a time-evolution certificate."""
from pathlib import Path
import sys,json
from math import comb
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'CORE-GAMMA-PROP25'))
sys.path.insert(0,str(HERE.parent/'DRNAS_GAMMA_PROP25'))
import prop25 as m
Q=m.Q

def convolution(a,b,M):
    da,aa=m.integers(a); db,bb=m.integers(b); out={}
    for p,v in aa.items():
        for q,w in bb.items():
            k=tuple(p[i]+q[i] for i in range(3))
            if k==(0,0,0) or (M is not None and max(map(abs,k))>M): continue
            c=m.dot(q,v)
            if not c:continue
            old=out.get(k,(0,0,0));out[k]=tuple(old[i]+c*w[i] for i in range(3))
    r={}
    for k,v in out.items():
        k2=m.dot(k,k);kv=m.dot(k,v);z=tuple(Q(k2*v[i]-kv*k[i],k2*da*db) for i in range(3))
        if any(z):r[k]=z
    return r

def jets(u,nu,M,order=4):
    a=[u]
    for n in range(order):
        a.append(m.add(m.visc(a[n],nu),*(m.scale(convolution(a[i],a[n-i],M),comb(n,i)) for i in range(n+1))))
    for field in a:
        assert all(m.dot(k,v)==0 and field.get(tuple(-x for x in k))==tuple(-x for x in v) for k,v in field.items())
    def ej(P):return [sum(comb(n,i)*m.inner(a[i],a[n-i],P) for i in range(n+1))/2 for n in range(order+1)]
    B,F=ej(m.V),ej(m.W); q=[F[0]/B[0]]
    for n in range(1,order+1):q.append((F[n]-sum(comb(n,i)*q[i]*B[n-i] for i in range(n)))/B[0])
    return dict(M=M,counts=[len(x) for x in a],B=B,F=F,q=q)

def main():
    u=m.initial24();nu=Q(307194167423129,40651259904000000);results=[]
    for M in (2,3,4,5,6,None):
        row=jets(u,nu,M);results.append(row)
        print(M,row['counts'],list(map(float,row['q'])),flush=True)
    full=results[-1]
    for r in results[:-1]:
        r['equal_q']=[a==b for a,b in zip(r['q'],full['q'])]
        r['equal_B']=[a==b for a,b in zip(r['B'],full['B'])]
        r['equal_F']=[a==b for a,b in zip(r['F'],full['F'])]
        print(r['M'],r['equal_q'],flush=True)
        for n in range(5):
            if r['M']>=2*((n+2)//2):assert r['equal_q'][n] and r['equal_B'][n] and r['equal_F'][n]
    (HERE/'support26_results.json').write_text(json.dumps(m.encode(dict(scope='exact initial jets only; periodic mean-zero trigonometric data; no continuum trajectory certificate',nu=nu,results=results)),indent=2))
if __name__=='__main__':main()
