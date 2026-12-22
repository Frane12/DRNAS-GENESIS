"""Finite exact scalar gate checks, not NS or time integration."""
from fractions import Fraction as F
import json
rows=[]
for n in range(32):
    l=F(1,2**n)
    for i in range(101):
        s=F(i,100)
        r_off=n-s*s*(1-s)
        Foff=(-2*s+3*s*s)/l
        assert r_off<=n and Foff<=1/l
        s=2*s
        r_rec=n+s-s*s/4
        Fj=(1-s/2)/l
        assert n<=r_rec<=n+1 and Fj>=0
    offclock=l; frontierclock=2*l; jump=1/l
    assert -F(1,2)/l**2 < 0
    rows.append(dict(n=n,gap_clock=str(offclock),frontier_clock=str(frontierclock),recharge=str(jump),frontier_Ftau=str(-F(1,2)/l**2)))
assert sum(F(a['gap_clock'])+F(a['frontier_clock']) for a in rows)<6
assert sum(F(a['recharge']) for a in rows)==2**32-1
nu=F(1,16); Z=F(1); P=F(1,4); D=F(3); Pdot=F(1,2)-nu;Ddot=F(3,2)-10*nu
H=P-nu*D; Hd=Pdot-nu*Ddot; A=Hd/Z**3; Ft=A-2*(H/Z**2)**2
assert H==F(1,16) and Ft==F(3,8)
y=nu*D/P;G=P**4/(Z**2*D**3)
assert G*y**3*(1-y)==nu**3*H/Z**2
print(json.dumps(dict(scope='SCALAR_RELAXATION_AND_KNOWN_EXACT_INITIAL_JET_CHECK',last=rows[-1],
                 active_seed_F=str(H/Z**2),active_seed_Ftau=str(Ft),
                 exact_limiting_clock='6',completed_levels=32),indent=2))
