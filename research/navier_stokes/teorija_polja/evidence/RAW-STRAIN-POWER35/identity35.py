"""Cross-check strain identities with exact Gaussian integer Fourier sums."""
from focus import prev,PARENT,BASE,CS,CG,F,rt,q2,json
from itertools import product
neg=prev.neg
add=prev.addq

def sym(k,v):
    # twice the strain with integer real and imaginary parts
    return [[(-k[i]*v[j+3]-k[j]*v[i+3], k[i]*v[j]+k[j]*v[i])
             for j in range(3)] for i in range(3)]

def trace3(a,b,c):
    out=0
    for i,j,k in product(range(3),repeat=3):
        x,y=a[i][j];p,q=b[j][k];r,s=c[k][i]
        out+=(x*p-y*q)*r-(x*q+y*p)*s
    return out

def triple(x,y,z):
    return sum(trace3(a,b,z[neg(add(p,q))]) for p,a in x.items() for q,b in y.items()
               if neg(add(p,q)) in z)

def work(x,raw):
    return sum(q2(k)*prev.dot(v,raw[k]) for k,v in x.items() if k in raw)

def test(case):
    v=prev.initial_general(case)
    # e is an arbitrary test field rather than the unknown PDE error.
    # Combine two orders to avoid trivial zero third moments.
    supp=prev.first_support(v,12)
    raw=prev.raw_sym(v,v,True)
    h=prev.nextcoef(v,raw,supp,F(1,10),F(case['nu']),0)
    e=dict(v)
    prev.addraw(e,h)
    prev.field_check(e)
    u=prev.direct_raw([e],0)
    mix=prev.direct_raw([v,e],1)
    sv,se=[{k:sym(k,w) for k,w in a.items()} for a in (v,e)]
    # 2*S tensors give factor 8. Leray drops from the solenoidal tests.
    pp=work(e,u);lin=work(e,mix);other=work(v,u)
    assert 6*pp==-triple(se,se,se)
    assert 2*(lin+other)==-triple(sv,se,se)
    a2,b2,d2=[sum(q2(k)**j*prev.dot(w,w) for k,w in e.items()) for j in range(3)]
    assert pp**4<=CS**4*(b2*d2)**3
    g=sum(rt(q2(k)*prev.dot(w,w))/2 for k,w in v.items())
    H=sum(q2(k)*rt(prev.dot(w,w)) for k,w in v.items())
    assert abs(lin+other)<=CG*g*b2
    assert abs(other)<=H*rt(a2*b2)
    return dict(case=case['id'],modes=len(e),nonzero_self=bool(pp),nonzero_cross=bool(lin+other))
if __name__=='__main__':
    rows=[test(case) for case in json.loads((PARENT/'protocol.json').read_text())['cases']]
    print(json.dumps(rows,indent=2))
    assert all(r['nonzero_self'] and r['nonzero_cross'] for r in rows)
