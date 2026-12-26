from fractions import Fraction as F
def check(a,d,b,e,nu=F(1,10000)):
    # shared advector amplitude one, two passive pair amplitudes (a,d) and (b,e)
    lam=[1,10,4,13,9]; mass=[a*a,d*d,b*b,e*e,1]
    U,Z,A,B=[2*sum(w*l**j for l,w in zip(lam,mass)) for j in range(4)]
    c=F(Z,U); m=F(A,Z); t1=2*a*d;t2=4*b*e
    P=9*(t1+t2); GA=9*(11*t1+17*t2)
    g=2*(P-nu*A)/Z
    xi=F(GA,A)-2*F(P,Z)
    f=lambda l: (F(l,c)-m/c)**2/(1+F(l,c))
    w=lambda l: F(l,l+c)
    r=t1*(f(10)-f(1))+t2*(f(13)-f(4))
    Tw=(t1*(w(10)-w(1))+t2*(w(13)-w(4)))/U
    y=m/c
    assert Tw==(F(P,Z)-r/U)/(1+y)**2
    assert g>0 and Tw>0
    return xi,r,g,Tw
rows=[((2,-1,8,3),(1,1)),((4,-1,2,3),(-1,1)),((1,1,5,5),(-1,-1)),((5,2,5,2),(1,-1))]
for x,sign in rows:
    a=check(*x); assert a[0]*sign[0]>0 and a[1]*sign[1]>0
    print(x,*a)
U,Z,A,B,P,GA=54,88,412,3508,90,990
c,m,nu=F(Z,U),F(A,Z),F(1,100)
gamma=c/m; j=F(B,A)-2*c+c*c/m
n=F(GA,A)-nu*c*(3-gamma)
g=2*(P-nu*A)/Z
assert (g,j,n,n-nu*j,n-nu*j-g)==(F(2147,1100),F(437197,75087),F(354365,150174),F(640039,278100),F(534811,1529550))
assert n-nu*j==F(GA,A)-nu*(F(B,A)+c)
assert (c+1)*(c+10)-(c+m)**2==F(-13435,1452)
assert (10*F(10,10+c)-10*F(1,1+c))/U==F(990,11147)
print("exact rational checks passed")
