from fractions import Fraction as F
def add(r,k,v,s=F(1)):
    t=r.get(k,(F(0),)*3);t=tuple(x+s*y for x,y in zip(t,v))
    if any(t):r[k]=t
    elif k in r:del r[k]
def plus(r,b,s=F(1)):
    for k,v in b.items():add(r,k,v,s)
    return r
def B(a,b):
    r={}
    for p,u in a.items():
        for q,v in b.items():
            d=sum(x*y for x,y in zip(u,q))
            if not d:continue
            k=tuple(x+y for x,y in zip(p,q));l=sum(x*x for x in k)
            if not l:continue
            c=sum(x*y for x,y in zip(k,v))/l
            add(r,k,tuple(x-c*y for x,y in zip(v,k)),d)
    return r
def heat(a,nu):
    r={}
    for k,v in a.items():add(r,k,v,-nu*sum(x*x for x in k))
    return r
def dot(a,b):
    return sum(sum(x*x for x in k)*sum(x*y for x,y in zip(u,b[k])) for k,u in a.items() if k in b)
U={}
def put(k,v):
    add(U,k,v);add(U,tuple(-x for x in k),v,F(-1))
put((0,0,1),(F(-3,2),F(0),F(0)))
put((1,0,0),(F(0),F(-1,2),F(0)))
put((0,1,0),(F(0),F(0),F(-1,2)))
put((1,1,0),(F(0),F(0),F(-1,4)))
put((1,-1,0),(F(0),F(0),F(-1,4)))
put((2,1,0),(F(0),F(0),F(1,4)))
put((-2,1,0),(F(0),F(0),F(1,4)))
for nu in (F(0),F(1,1000)):
    U1=plus(B(U,U),heat(U,nu))
    U2=plus(plus(B(U1,U),B(U,U1)),heat(U1,nu))
    U3=plus(plus(plus(B(U2,U),B(U1,U1),F(2)),B(U,U2)),heat(U2,nu))
    Z=dot(U,U);Y=dot(U,U1);Yp=dot(U1,U1)+dot(U,U2);Ypp=3*dot(U1,U2)+dot(U,U3)
    FF=Z*Yp-3*Y*Y;Fp=Z*Ypp-4*Y*Yp
    expect=(F(29,4),F(1,8),F(111,16),F(3,4),F(201,4),F(63,32)) if nu==0 else (F(29,4),F(449,4000),F(2772731,400000),F(587606837,10**9),F(803487187,16000000),F(4591036083,4*10**9))
    assert (Z,Y,Yp,Ypp,FF,Fp)==expect
    print(nu,Z,Y,Yp,Ypp,FF,Fp,[len(U),len(U1),len(U2),len(U3)])
nu=F(1,100);Y=90-412*nu;Yp=936-3780*nu+7016*nu*nu
assert 88*Yp-3*Y*Y>0 and F(88)*Yp/(2*Y*Y)>F(3,2)
nu=F(90,412);assert 936-3780*nu+7016*nu*nu>0
assert F(13,4)*F(1,4)-3*F(3,4)**2==F(-7,8)
