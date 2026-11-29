"""Exact coefficient generator for gauge beta to two loops (diagonal real Yukawas)."""
import argparse,json,time
from fractions import Fraction as F
from rg2_domain import parse
from spectrum_domain import REP
from spectrum_engine import violations
from nhc import digest,strict_json
from rg_engine import betas

def coeff(rows,h,n,pairs):
    CA=[0,2,3];b=betas(rows,h,n)
    B=[[F(-34,3)*CA[i]**2 if i==j else F(0) for j in range(3)] for i in range(3)]
    for r,z,weight,scalar in [(r,z,n,False) for r,z in rows]+[('l',h,1,True)]:
        c,d=REP[r];col=3 if c else 1;y=F(z,2*h)
        C=[y*y,F(3,4) if d==2 else F(0),F(4,3) if c else F(0)]
        T=[col*d*y*y,F(col,2) if d==2 else F(0),F(d,2) if c else F(0)]
        for i in range(3):
            for j in range(3):
                B[i][j]+=weight*T[i]*((4 if scalar else 2)*C[j]+((F(2,3) if scalar else F(10,3))*CA[i] if i==j else 0))
    D=[]
    for i,j in pairs:
        r,z=rows[i];_,w=rows[j];c,_=REP[r];col=3 if c else 1
        D.append([2*n*col*(F(z,2*h)**2+F(w,2*h)**2),F(n*col,2),F(2*n) if c else F(0)])
    return b,B,D

def generate(t,budget=2000,seconds=20):
    start=time.monotonic();rows,h,n,eps,pairs=parse(t)
    if seconds<=0 or budget<3+len(rows)+len(pairs) or any(violations(t['spectrum_task'],rows)):return None
    b,B,D=coeff(rows,h,n,pairs)
    bounds=[[b[i]+eps*(sum(min(0,v) for v in B[i])-sum(d[i] for d in D)),b[i]+eps*sum(max(0,v) for v in B[i])] for i in range(3)]
    base={'task_sha256':digest(t)}
    if t['require']=='negative_su2':
        if bounds[1][1]>=0:
            x=[eps if v>0 else F(0) for v in B[1]];x[1]=eps
            val=b[1]+sum(v*w for v,w in zip(B[1],x))
            if val<0:return None
            return dict(base,status='RG2_SIGN_REFUTED',x=list(map(str,x)),z=['0']*len(D),value=str(val))
    elif t['require']=='nonzero_y_fixed_point':
        if bounds[0][0]<=0:return None
        return dict(base,status='RG2_HYPERCHARGE_FIXED_POINT_EXCLUDED',lower=str(bounds[0][0]))
    if time.monotonic()-start>=seconds:return None
    return dict(base,status='RG2_COEFFICIENTS_CERTIFIED',b=list(map(str,b)),B=[list(map(str,r)) for r in B],D=[list(map(str,r)) for r in D],bounds=[list(map(str,r)) for r in bounds])

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--seconds',type=float,default=20);p.add_argument('--budget',type=int,default=2000);a=p.parse_args()
    try:
        with open(a.task,'rb') as f:t=strict_json(f.read())
        print(json.dumps(generate(t,a.budget,a.seconds) or {'status':'UNKNOWN'}))
    except (ValueError,TypeError,KeyError,ArithmeticError):print('{"status":"UNKNOWN"}')
