from fractions import Fraction as F
for j in range(1,151):
    A=F(j+1,7); x=F(j,11); Z=(A+2*x)/4; D=(A+4*x)/2; L=(A+8*x)/2
    assert -16+2*D/Z+6*L/D==(2*x-A)*(16*x+6*A)/((A+2*x)*(A+4*x))
for c in [F(1,2),F(2)]:
    nu=F(1,32); A=2; x=c*c; Z=(A+2*x)/4; D=(A+4*x)/2; L=(A+8*x)/2
    P=c/4; H=P-nu*D; qv=-4*P
    T=nu*(-16+2*D/Z+6*L/D)
    assert H>0
    assert T==nu*(4*Z*D*qv+2*P*D*D+6*P*Z*L)/(P*Z*D)
    assert (T>0)==(c>1)
    print(c,'H=',H,'viscous Gprime/G=',T)
for j in range(1,151):
    Z,D,P,nu,Qs,Qh,Qv,Nd,L=map(F,(j+1,j+2,j+3,4,5,6,7,8,9))
    P1=Qs-Qh+nu*Qv; D1=Nd-2*nu*L; Z1=P-nu*D
    W=4*Z*D*P1-2*P*D*Z1-3*P*Z*D1
    NL=4*Z*D*(Qs-Qh)-2*P*P*D-3*P*Z*Nd
    V=nu*(4*Z*D*Qv+2*P*D*D+6*P*Z*L)
    assert W==NL+V
    assert P**3*W/(Z**3*D**4)==P**4/(Z**2*D**3)*(4*P1/P-2*Z1/Z-3*D1/D)
print('450 exact signed algebra/substitution checks PASS')
