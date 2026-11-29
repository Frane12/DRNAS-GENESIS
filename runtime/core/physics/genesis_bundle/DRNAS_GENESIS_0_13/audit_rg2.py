"""Separate exact verifier using Casimir/dimension relation and integer multiplicities."""
from fractions import Fraction as Q
from collections import Counter
from rg2_domain import parse
from audit_spectrum import residual
from audit_rg import coefficients as b1
from nhc import digest,canonical

# independent table of dimension and Casimirs, including Higgs separately
R={'s':(1,0,0),'l':(2,Q(3,4),0),'c':(3,0,Q(4,3)),'cb':(3,0,Q(4,3)),'q':(6,Q(3,4),Q(4,3)),'qb':(6,Q(3,4),Q(4,3))}

def coefficients(rows,h,n,pairs):
    b=b1(rows,h,n);CA=(0,2,3);adj=(1,3,8)
    content=[]
    for (r,z),count in Counter(rows).items():
        d,C2,C3=R[r];content.append((d,(Q(z*z,4*h*h),C2,C3),count*n,Q(1,2)))
    content.append((2,(Q(1,4),Q(3,4),0),1,Q(1)))
    B=[]
    for i in range(3):
        row=[]
        for j in range(3):
            a=Q(-34,3)*CA[i]**2 if i==j else Q(0)
            for d,C,m,k in content:
                T=Q(d,adj[i])*C[i];diag=CA[i]*(Q(2,3) if k==1 else Q(10,3)) if i==j else 0
                a+=m*T*(4*k*C[j]+diag)
            row.append(a)
        B.append(row)
    D=[]
    for i,j in pairs:
        # sum over two real Higgs components per complex component, trace over Weyl states
        r,z=rows[i];s,w=rows[j];d,c2,c3=R[r];e,d2,d3=R[s]
        # each doublet component contributes y^2; each singlet has two Higgs channels -> 2*y^2
        L=(Q(z*z,4*h*h),c2,c3);S=(Q(w*w,4*h*h),d2,d3)
        D.append([Q(n,adj[k])*(d*L[k]+2*e*S[k]) for k in range(3)])
    return b,B,D

def extrema(b,B,D,eps):
    # affine range over closed box, independent summation of signed coefficients
    allcoef=[list(B[i])+[-d[i] for d in D] for i in range(3)]
    return [[b[i]+eps*sum(v for v in a if v<0),b[i]+eps*sum(v for v in a if v>0)] for i,a in enumerate(allcoef)]

def verify(t,c):
    rows,h,n,eps,pairs=parse(t)
    if c.get('task_sha256')!=digest(t) or any(residual(t['spectrum_task'],rows).values()):return False
    b,B,D=coefficients(rows,h,n,pairs);bounds=extrema(b,B,D,eps);base={'task_sha256':digest(t)}
    status=c['status'];req=t['require']
    if status=='RG2_SIGN_REFUTED':
        if req!='negative_su2' or set(c)!={'task_sha256','status','x','z','value'}:return False
        x=list(map(Q,c['x']));z=list(map(Q,c['z']))
        if len(x)!=3 or len(z)!=len(D) or not all(0<=v<=eps for v in x+z):return False
        value=b[1]+sum(v*w for v,w in zip(B[1],x))-sum(v*d[1] for v,d in zip(z,D))
        return x[1]>0 and value>=0 and Q(c['value'])==value
    if status=='RG2_HYPERCHARGE_FIXED_POINT_EXCLUDED':
        return req=='nonzero_y_fixed_point' and bounds[0][0]>0 and canonical(c)==canonical(dict(base,status=status,lower=str(bounds[0][0])))
    if status!='RG2_COEFFICIENTS_CERTIFIED' or req=='nonzero_y_fixed_point' or (req=='negative_su2' and bounds[1][1]>=0):return False
    return canonical(c)==canonical(dict(base,status=status,b=list(map(str,b)),B=[list(map(str,r)) for r in B],D=[list(map(str,r)) for r in D],bounds=[list(map(str,r)) for r in bounds]))
