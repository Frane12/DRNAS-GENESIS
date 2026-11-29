"""Construct charge-resolved Yukawa matrices, structural rank, exact mass polynomials."""
import argparse,json,time
from collections import defaultdict
from mass_domain import parse,req
from spectrum_domain import REP
from spectrum_engine import violations,edges
from nhc import digest,strict_json

def charpoly(Y,n):
    # Faddeev-LeVerrier, integer Gram matrix; coeffs highest degree first.
    G=[[sum(row[i]*row[j] for row in Y) for j in range(n)] for i in range(n)]
    B=[[int(i==j) for j in range(n)] for i in range(n)];out=[1]
    for k in range(1,n+1):
        C=[[sum(G[i][l]*B[l][j] for l in range(n)) for j in range(n)] for i in range(n)]
        c,r=divmod(-sum(C[i][i] for i in range(n)),k);assert r==0
        out.append(c);B=[[C[i][j]+(c if i==j else 0) for j in range(n)] for i in range(n)]
    return out

def generate(t,budget=2000,seconds=20):
    start=time.monotonic();rows,h,w,ys=parse(t);s=t['spectrum_task']
    if any(violations(s,rows)):return None
    es=edges(s,rows);req(t['mode']!='sample' or set(ys)=={tuple(e) for e in es})
    # row = doublet component T3=sign/2, column = conjugate singlet.
    # Q in charge-grid units equals z+sign*h for doublets, z for singlets.
    blocks=defaultdict(lambda:[[],[]]);N=0
    for i,(r,z) in enumerate(rows):
        c,d=REP[r];N+=(3 if c else 1)*d
        if d==2:
            for k in (-1,1):blocks[c,z+k*h][0].append([i,k])
        else:blocks[-c,-z][1].append(i)
    if budget<len(blocks)+len(es) or seconds<=0:return None
    out=[];pairs=0;actual=0
    for (c,q),(rr,cc) in sorted(blocks.items()):
        if time.monotonic()-start>=seconds:return None
        # All entries in a block are independent allowed Yukawa coefficients.
        rank=min(len(rr),len(cc));mult=3 if c else 1;pairs+=mult*rank
        if t['require_full_mass'] and len(rr)!=len(cc):
            return {'task_sha256':digest(t),'status':'FULL_MASS_OBSTRUCTED','witness':[c,q,1 if len(rr)>len(cc) else -1,max(len(rr),len(cc)),min(len(rr),len(cc))]}
        b={'sector':[c,q],'rows':rr,'columns':cc,'generic_rank':rank}
        if t['mode']=='sample':
            mat=[[ys[min(i,j),max(i,j),k] for j in cc] for i,k in rr]
            p=charpoly(mat,len(cc));r=len(p)-1
            while r and p[r]==0:r-=1
            actual+=mult*r;b.update(matrix=mat,gram_polynomial=[str(x) for x in p],sample_rank=r)
        out.append(b)
    status='MASS_STRUCTURE_CERTIFIED' if t['mode']=='generic' else 'MASS_SPECTRUM_CERTIFIED'
    return {'task_sha256':digest(t),'status':status,'vev_squared':str(w),'higgs_mass_squared':-2*t['m2'],'unbroken_dimension':1,'weyl_components':N,'generic_massless':N-2*pairs,'sample_massless':N-2*actual if t['mode']=='sample' else -1,'blocks':out}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--seconds',type=float,default=20);p.add_argument('--budget',type=int,default=2000);a=p.parse_args()
    try:
        with open(a.task,'rb') as f:t=strict_json(f.read())
        print(json.dumps(generate(t,a.budget,a.seconds) or {'status':'UNKNOWN'}))
    except (ValueError,TypeError,KeyError,ArithmeticError):print('{"status":"UNKNOWN"}')
