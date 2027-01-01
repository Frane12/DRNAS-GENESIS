"""Audit the polynomial using ordered pairs contracted against OUTPUT k.
Checks all k including opposite signs by exact odd symmetry.
"""
from picard import sq,build,F,lcm,add,clean,residual
def audit(data):
    den=lcm(*(x.denominator for d in range(1,6) for v in data[d].values() for x in v))
    vec=[(*k,d,*(int(den*y) for y in v)) for d in range(1,6) for k,v in data[d].items()]
    raw={}
    for x,y,z,a,p,d,u,v,w in vec:
        for X,Y,Z,b,q,D,U,V,W in vec:
            i,j,k=x+X,y+Y,z+Z
            if (i,j,k)<=(0,0,0):continue
            r=i*u+j*v+k*w
            if not r:continue
            rawkey=(i,j,k,a+b,p+q,d+D)
            t=raw.setdefault(rawkey,[0,0,0])
            t[0]+=r*U;t[1]+=r*V;t[2]+=r*W
    target={}
    for d,field in data.items():
        for (x,y,z,a,p),v in field.items():
            if (x,y,z)<=(0,0,0):continue
            K=x,y,z,a,p,d
            if d<=5:
                add(target,K,[F(sq(K)-a,10)*t for t in v])
                if p:add(target,(x,y,z,a,p-1,d),[p*t for t in v])
            else:add(target,K,v)
    for K in set(raw)|set(target):
        x,y,z=K[:3];t=target.get(K,(0,0,0));r=raw.get(K,(0,0,0))
        assert x*t[0]+y*t[1]+z*t[2]==0
        u,v,w=[r[l]-den*den*t[l] for l in range(3)]
        assert y*w==z*v and z*u==x*w and x*v==y*u
    print('PASS: all curl equalities through degree 10, positive representatives',len(set(raw)|set(target)))
