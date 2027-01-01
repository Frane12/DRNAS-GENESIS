"""Rigorous uniform-in-amplitude interval enclosures. Python integers only."""
from picard import build,sq,F,lcm,defaultdict
from math import isqrt,comb,factorial
from functools import lru_cache
import sys,json
S=10**26
def ceil(x,d):return -((-x)//d)
def root(x):return isqrt(x-1)+1 if x else 0
@lru_cache(None)
def expbox(a,j,N):
    # e^(-aj/(20N)) = (e^(-x))^256. Consecutive alternating Taylor bounds.
    x=F(a*j,20*N*256)
    assert 0<=x<=1
    t=s=F(1)
    for i in range(1,33):
        t=t*(-x)/i;s+=t
    lo=s-t*x/33
    l=int(S*lo);u=ceil(S*s.numerator,s.denominator)
    for i in range(8):l=l*l//S;u=ceil(u*u,S)
    return l,u
def compile_rows(data,A):
    ids={};rows={};groups=defaultdict(int);directions=[]
    for d,field in data.items():
        modes=defaultdict(lambda:[[],[],[]])
        for (x,y,z,a,p),v in field.items():
            if (x,y,z)<(0,0,0):continue # +/- exactly checked
            b=ids.setdefault((a,p),len(ids))
            for i,r in enumerate(v):
                if r:modes[x,y,z][i].append((b,r*A**d))
        for k,components in modes.items():
            indices=[]
            for row in components:
                row.sort()
                sign=-1 if row and row[0][1]<0 else 1
                if sign<0:row=[(b,-v) for b,v in row]
                indices.append(sign*(1+rows.setdefault(tuple(row),len(rows))))
            if d<=5:directions.append((d,k,indices))
            groups[d,sq(k),tuple(sorted(abs(x)-1 for x in indices))]+=2
    table=[]
    for row in rows:
        L=lcm(*(v.denominator for _,v in row))
        table.append((L,[(b,int(v*L)) for b,v in row]))
    return list(ids),table,[(d,m,r,c) for (d,m,r),c in groups.items()],directions
def basis_plan(ids,N):
    # Coefficients of f^(r)(t)/r! * (1/(2N))^r, f=t^p exp(-at/10).
    out=[]
    for a,p in ids:
        plan=[]
        for r in range(5):
            plan.append([(p-i,comb(p,i)*(-a)**(r-i),factorial(r-i)*10**(r-i)*(2*N)**(r+p-i))
                         for i in range(min(r,p)+1)])
        out.append((a,plan))
    return out
def basis_box(plan,j,N):
    # j=odd midpoint numerator over 2N. degree 4 bounds Taylor remainder on full slab.
    out=[]
    for a,rules in plan:
        lo,hi=expbox(a,j,N);upper=expbox(a,j-1,N)[1]
        z=[]
        for rule in rules[:4]:
            l=u=0
            for b,c,d in rule:
                h=c*j**b
                l+=h*(lo if h>=0 else hi)//d
                u+=ceil(h*(hi if h>=0 else lo),d)
            z.extend((l,u))
        z.append(sum(ceil(abs(c)*(j+1)**b*upper,d) for b,c,d in rules[4]))
        out.append(z)
    return out
def row_bounds(table,B):
    maxima=[];points=[];centres=[];radii=[]
    for L,terms in table:
        l0=u0=l1=u1=l2=u2=l3=u3=err=0
        for b,c in terms:
            if c>=0:
                x,y,f,g,h,i,r,s,e=B[b]
            else:
                y,x,g,f,i,h,s,r,e=B[b]
            l0+=c*x;u0+=c*y;l1+=c*f;u1+=c*g;l2+=c*h;u2+=c*i;l3+=c*r;u3+=c*s;err+=abs(c)*e
        val=max(-l0,u0)
        maxima.append(ceil(val+max(-l1,u1)+max(-l2,u2)+max(-l3,u3)+err,L))
        points.append(ceil(val,L))
        mid=(l0+u0)//(2*L)
        centres.append(mid)
        radii.append(ceil(max(u0-mid*L,mid*L-l0)+max(-l1,u1)+max(-l2,u2)+max(-l3,u3)+err,L))
    return maxima,points,centres,radii
def aggregate(vals,groups):
    shell=defaultdict(int);res=defaultdict(int);X=0
    for d,m,(i,j,k),c in groups:
        a=vals[i]**2+vals[j]**2+vals[k]**2
        if d<=5:
            shell[-m if d==1 else m]+=c*root(a)
            X+=c*root(ceil(a,m))
        else:res[d]+=c*root(ceil(a,m))
    return dict(shell),dict(res),X
def job(i):
    vals,_,centres,radii=row_bounds(TABLE,basis_box(PLAN,2*i+1,N))
    shell,res,X=aggregate(vals,GROUPS)
    end=None
    if (i+1)*2%N==0:
        _,points,_,_=row_bounds(TABLE[:NV],basis_box(PLAN,2*i+2,N))
        end=aggregate(points,VG)[2]
    return [shell,res,X,end,centres[:NV],radii[:NV]]
def make(data,N0,T,path,workers=4,den=7,residual_table=None):
    import multiprocessing as mp
    global TABLE,PLAN,GROUPS,NV,VG,N
    N=N0
    ids,TABLE,GROUPS,dirs=compile_rows(data,F(1,den));PLAN=basis_plan(ids,N)
    VG=[g for g in GROUPS if g[0]<=5]
    NV=max(max(g[2]) for g in VG)+1
    meta=dict(N=N,T=T,A=f'1/{den}',den=den,scale=S,counts={d:len(f)*(1 if d<=5 else 2) for d,f in data.items()},
        modes={d:len(set(k[:3] for k in f))*(1 if d<=5 else 2) for d,f in data.items()},
        basis=len(ids),rows=len(TABLE),groups=len(GROUPS),NV=NV,terms=sum(len(t[1]) for t in TABLE))
    print('A = 1/'+str(den), 'N =',N,'T =',T,flush=True)
    meta['dirs']=dirs
    with open(path,'w') as f,mp.get_context('fork').Pool(workers) as pool:
        print(json.dumps(meta),file=f)
        for i,row in enumerate(pool.imap(job,range(N*T))):
            if residual_table is not None:
                assert not row[1] and len(residual_table)==N*T
                row[1]={d:ceil(x*7**d,den**d) for d,x in enumerate(residual_table[i],6)}
            print(json.dumps(row),file=f)
            if (i+1)%N==0:
                print((i+1)//N,row[2]/S,sum(row[1].values())/S,flush=True);f.flush()
