from fractions import Fraction as F
class I:
    def __init__(self,a,b=None):
        self.lo=F(a); self.hi=F(a if b is None else b); assert self.lo<=self.hi
    def __add__(x,y):
        if not isinstance(y,I): y=I(y)
        return I(x.lo+y.lo,x.hi+y.hi)
    __radd__=__add__
    def __neg__(x): return I(-x.hi,-x.lo)
    def __sub__(x,y): return x+-y
    def __rsub__(x,y): return -x+y
    def __mul__(x,y):
        if not isinstance(y,I): y=I(y)
        vals=[x.lo*y.lo,x.lo*y.hi,x.hi*y.lo,x.hi*y.hi];return I(min(vals),max(vals))
    __rmul__=__mul__
    def __truediv__(x,y):
        if not isinstance(y,I): y=I(y)
        assert not y.lo<=0<=y.hi
        return x*I(1/y.hi,1/y.lo)
    def __rtruediv__(x,y):return I(y)/x
    def square(x):
        z=x*x;return I(0,z.hi) if x.lo<=0<=x.hi else z
    def absmax(x):return I(max(abs(x.lo),abs(x.hi)))
    def sym(x):return I(-x.hi,x.hi)
    def within(x,lo,hi):return F(lo)<x.lo<=x.hi<F(hi)
    def __repr__(x):return str((float(x.lo),float(x.hi)))
def verify(a,d,b,e,h=F(0)):
    nu=F(1,100);J=6;K=7;adv=I(1-9*nu*h,1)
    mom=[2*9**p*adv.square() for p in range(4)]
    P=GA=mid=midq=midv=I(0); rows=[]; tails=[]
    for m,x,y in [(1,I(a),d),(2,I(b),I(e))]:
        E=(4*m*h/(1-4*m*h))*(x.absmax()+2*y.absmax())+nu*h*(m*m*x.absmax()+2*(m*m+9)*y.absmax())
        C=lambda j:(x if j==0 else y if j==1 else I(0))+(E/2**abs(j)).sym()
        lam=lambda j:m*m+9*j*j
        for j in range(-J,J+1):
            for p in range(4):mom[p]+=2*lam(j)**p*C(j).square()
        for p in range(4):
            tail=12*lam(K)**p*E.square()/4**K
            mom[p]+=I(0,tail.hi)
        for j in range(-J,J+1):
            l,L=lam(j),lam(j+1)
            edge=2*m*adv*C(j)*C(j+1)
            quart=2*m*m*adv.square()*(C(j).square()-C(j+1).square()+C(j-1)*C(j+1)-C(j)*C(j+2))
            visc=-nu*(9+l+L)*edge
            P+=(L-l)*edge;GA+=(L*L-l*l)*edge;rows.append((l,L,edge,quart,visc))
        H=6*E.square()/4**(K-2); Ft=2*m*H; Fqt=8*m*m*H;Fvt=nu*(9+2*lam(K+1))*Ft
        P+=((18*K+9)*Ft).sym();GA+=(2*lam(K+1)**2*Ft).sym();tails.append((Ft,Fqt,Fvt))
        # exact t0 middle derivatives only
        if h==0:
            q0=2*m*x*y
            mid+=q0;midq+=4*m*m*(x.square()-y.square());midv+=-nu*(9+lam(0)+lam(1))*q0
    U,Z,A,B=mom;c=Z/U;m=A/Z;g=2*(P-nu*A)/Z;k=g+2*nu*c
    j=B/A-2*c+c.square()/m;n=GA/A-nu*c*(3-c/m);net=n-nu*j-g
    w=lambda l:l/(l+c)
    wp=lambda l:-k*w(l)*(1-w(l))
    Sw=Sq=Sv=Sm=I(0)
    for l,L,edge,quart,visc in rows:
        diff=w(L)-w(l);Sw+=edge*diff;Sq+=quart*diff;Sv+=visc*diff;Sm+=edge*(wp(L)-wp(l))
    for Ft,Fqt,Fvt in tails:
        Sw+=Ft.sym();Sq+=Fqt.sym();Sv+=Fvt.sym();Sm+=(k.absmax()*Ft/2).sym()
    Sp=Sq+Sv+Sm; T=Sw/U;Tp=(Sp+2*nu*c*Sw)/U
    return locals()
a=verify(1,I(1),7,3)
assert a['Sp'].lo==F(758185309194778661006325835161,3534615419814203505084322550)==a['Sp'].hi
assert a['Tp'].lo==F(3146256657169086268452168711,1767307709907101752542161275)==a['Tp'].hi
assert (a['midq']+a['midv']).lo==F(15444,25)
left=verify(8,I(F(-10837,10000)),5,2)
right=verify(8,I(F(-10835,10000)),5,2)
assert left['Sw'].hi<F('-.00081222') and right['Sw'].lo>F('.00078760')
box=verify(8,I(F(-10837,10000),F(-10835,10000)),5,2)
assert box['g'].within('.748396','.748536') and box['net'].within('.779254','.779576')
assert box['Sp'].within('218.0556','218.0655') and box['Tp'].within('1.14555','1.14562')
h=F(1,100000); t=verify(8,I(F(-10837,10000)),5,2,h)
assert t['g'].within('.746925','.749868') and t['net'].within('.774958','.783838')
assert t['Sp'].within('217.863','218.257') and t['Tp'].within('1.14435','1.14682')
assert left['Sw'].hi+t['Sp'].hi*F(372,10**8)<0
assert left['Sw'].lo+t['Sp'].lo*F(374,10**8)>0
print("exact verified regeneration, no reset",[(k,t[k]) for k in ('g','net','Sq','Sv','Sm','Sp','Tp')])
