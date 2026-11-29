"""Generate exact one-loop gauge beta coefficients and formal affine inverse-coupling trajectory."""
import argparse,json,time
from fractions import Fraction as F
from rg_domain import parse,req
from spectrum_domain import REP
from spectrum_engine import violations
from nhc import digest,strict_json

def betas(rows,h,copies):
    # Hypercharge normalization Y=z/(2h) => Y_H=1/2. One complex Higgs doublet total.
    b=[F(1,6),-F(43,6),F(-11)]
    for r,z in rows:
        c,d2=REP[r];d3=3 if c else 1;y=F(z,2*h)
        b[0]+=F(2,3)*copies*d3*d2*y*y
        b[1]+=F(1,3)*copies*d3*(d2==2)
        b[2]+=F(1,3)*copies*d2*(c!=0)
    return b

def generate(t,budget=2000,seconds=20):
    start=time.monotonic();rows,h,n,a,end,floor=parse(t)
    if any(violations(t['spectrum_task'],rows)) or budget<len(rows)+3 or seconds<=0:return None
    b=betas(rows,h,n);v=[x-y*end for x,y in zip(a,b)]
    af=[x<0 for x in b];ok=[min(x,y)>=floor for x,y in zip(a,v)]
    if time.monotonic()-start>=seconds:return None
    require=t['require'];base={'task_sha256':digest(t)}
    for j in range(3):
        if require in ('af','both') and j>0 and not af[j]:
            return dict(base,status='RG_REQUIREMENT_REFUTED',group=j,criterion='AF',value=str(b[j]))
        if require in ('window','both') and not ok[j]:
            return dict(base,status='RG_REQUIREMENT_REFUTED',group=j,criterion='WINDOW',value=str(v[j]))
    return dict(base,status='RG_ONE_LOOP_CERTIFIED',betas=list(map(str,b)),inverse_end_formal=list(map(str,v)),asymptotically_free=af,window_ok=ok,
        floor_tau=[str((x-floor)/y) if y>0 else None for x,y in zip(a,b)],landau_tau=[str(x/y) if y>0 else None for x,y in zip(a,b)])

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--seconds',type=float,default=20);p.add_argument('--budget',type=int,default=2000);a=p.parse_args()
    try:
        with open(a.task,'rb') as f:t=strict_json(f.read())
        print(json.dumps(generate(t,a.budget,a.seconds) or {'status':'UNKNOWN'}))
    except (ValueError,TypeError,KeyError,ArithmeticError):print('{"status":"UNKNOWN"}')
