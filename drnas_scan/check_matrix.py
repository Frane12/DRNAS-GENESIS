"""Recompute selected shell bounds from the unexpanded projected symbol with Python integers."""
from itertools import product
from direction import load,S,units,root,ceil
import json
I=range(3)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def mat(A,B):return [[dot(a,b) for b in zip(*B)] for a in A]
def bound(A,q):
    # largest eigenvalue of Pq A Pq from trace and trace of square
    n=dot(q,q)
    P=[[n*(i==j)-q[i]*q[j] for j in I] for i in I]
    G=mat(mat(P,A),P)
    tr=sum(G[i][i] for i in I)
    d=2*sum(x*x for row in G for x in row)-tr*tr
    # In the C++ version, round the radical on the n-scale, before the final division.
    assert d%(n*n)==0 and tr%n==0
    return ceil(tr//n+root(d//(n*n)),2*n)
def check(path):
    meta,rows=load(path)
    U=units(meta["den"])
    gram=[json.loads(line) for line in open(path+'.gram')]
    for j in (0,7*meta['N']-1,14*meta['N']-1,len(rows)-1):
        mid=rows[j][4]
        modes=[]
        for d,p,idx in meta['dirs']:
            a=[(mid[abs(i)-1]*(1 if i>0 else -1)*U+S//2)//S for i in idx]
            for sign in (-1,1):modes.append(([x*sign for x in p],a))
        for n in (1,2,5):
            best=-1
            for q in product(range(-2,3),repeat=3):
                if dot(q,q)!=n or q<(0,0,0):continue
                total=[[0]*3 for _ in I];ts=0
                for p,a in modes:
                    k=[p[i]+q[i] for i in I];h=dot(k,k)
                    if not h:continue
                    P=[[h*(i==l)-k[i]*k[l] for l in I] for i in I]
                    M=[[dot(k,a)*(i==l)+a[i]*k[l] for l in I] for i in I]
                    B=mat(P,M)
                    H=mat(list(zip(*B)),B)
                    H=[[n*x//h for x in row] for row in H]
                    tr=n*sum(H[i][i] for i in I)-dot(q,[dot(row,q) for row in H])
                    if not tr:continue
                    t=1+root(max(tr//(2*n*h*h),dot(a,a)*n//10000))
                    ts+=t
                    for i in I:
                        for l in I:
                            x=H[i][l]
                            total[i][l]+=(1 if x>=0 else -1)*(abs(x)//(h*h*t))+3*(i==l)
                best=max(best,ceil(bound(total,q)+ts,2))
            assert best==gram[j][1][n],(j,n,best,gram[j][1][n])
    print(path,'PASS 12 shell maxima')
