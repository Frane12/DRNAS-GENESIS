"""GENESIS spectrum generator: exhaustive meet-in-the-middle multiset search."""
import argparse,json,time
from itertools import combinations_with_replacement
from collections import defaultdict,Counter
from math import comb
from spectrum_domain import parse,REP,CONDITIONS,MAX_RESULTS
from nhc import digest,strict_json

def vector(p):
    r,z=p;c,w=REP[r];d=3 if c else 1
    return (c*w, w*z if c else 0, d*z if w==2 else 0,d*w*z,d*w*z**3,d if w==2 else 0)

def flags(t,parts):
    count=Counter(parts);bad=0
    if t['chiral']:
        for (r,z),m in count.items():
            c,w=REP[r];conj=next(k for k,v in REP.items() if v==(-c,w));other=(conj,-z)
            if other!=(r,z) and other in count:bad=1;break
            if other==(r,z) and (w==1 or m>1):bad=1;break
    return (bad,int(t['require_color'] and not any(REP[r][0] for r,z in parts)),int(t['require_weak'] and not any(REP[r][1]==2 for r,z in parts)),int(t['require_charged'] and not any(z for r,z in parts)))

def violations(t,parts):
    v=tuple(map(sum,zip(*(vector(p) for p in parts))));return (*v[:5],v[5]%2,*flags(t,parts))

def edges(t,parts):
    h=t['higgs_charge'];out=[]
    for i,(r,z) in enumerate(parts):
        c,w=REP[r]
        for j in range(i+1,len(parts)):
            s,y=parts[j];e,v=REP[s]
            if c+e or w+v!=3:continue
            for sign in (-1,1):
                if z+y+sign*h==0:out.append([i,j,sign])
    return out

def generate(t,budget=2000,seconds=20):
    cat,ids=parse(t);base={'task_sha256':digest(t)}
    if ids is not None:
        parts=[cat[i] for i in ids]
        for k,v in zip(CONDITIONS,violations(t,parts)):
            if v:return {**base,'status':'SPECTRUM_REFUTED','witness':[k,v]}
        return {**base,'status':'SPECTRUM_CERTIFIED','yukawa_edges':edges(t,parts)}
    n=t['n'];m=len(cat);k=n//2;l=n-k
    cost=comb(m+k-1,k)+(0 if k==l else comb(m+l-1,l))
    if budget<cost:return None
    deadline=time.monotonic()+seconds;vs=list(map(vector,cat))
    def key(ids):
        a=[0]*6
        for i in ids:
            for j,v in enumerate(vs[i]):a[j]+=v
        a[5]%=2;return tuple(a)
    idx=defaultdict(list)
    for j,tail in enumerate(combinations_with_replacement(range(m),l)):
        if j%256==0 and time.monotonic()>=deadline:return None
        idx[key(tail)].append(tail)
    result=[];lookups=0
    for head in combinations_with_replacement(range(m),k):
        if time.monotonic()>=deadline:return None
        a=key(head);target=tuple(-x for x in a[:5])+(a[5],)
        for tail in idx.get(target,()):
            lookups+=1
            if lookups%256==0 and time.monotonic()>=deadline:return None
            if head and head[-1]>tail[0]:continue
            ids=head+tail;parts=[cat[i] for i in ids]
            if any(flags(t,parts)):continue
            result.append({'fields':[list(x) for x in parts],'yukawa_edges':edges(t,parts)})
            if len(result)>MAX_RESULTS:return None
    # sorted by catalogue index (the head and tail iteration already have this order)
    return {**base,'status':'FINITE_SPECTRUM_SET_CERTIFIED','spectra':result}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--seconds',type=float,default=20);p.add_argument('--budget',type=int,default=2000);a=p.parse_args()
    try:
        with open(a.task,'rb') as f:t=strict_json(f.read())
        print(json.dumps(generate(t,a.budget,a.seconds) or {'status':'UNKNOWN'}))
    except (ValueError,TypeError,KeyError,ArithmeticError):print('{"status":"UNKNOWN"}')
