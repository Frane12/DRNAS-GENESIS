#!/usr/bin/env python3
"""Frozen all512 anisotropic exact Cheb mesh planner; actual polynomial support, no mesh execution."""
import json,sys,math,hashlib
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from core512_exact_moment_degree_gate_tight_density import P,add,mul,dotmean,sqsum,parse,moments,gates,sqrtb,canon
def support(p):return tuple(max((abs(k[j]) for k in p.d),default=0) for j in range(3))
def vmax(*xs):return tuple(max(x[i] for x in xs) for i in range(3))
def vs(*ps):return vmax(*(support(p) for p in ps))
def times(a,k):return tuple(k*x for x in a)
def ps(*ps):return tuple(sum(support(p)[j] for p in ps) for j in range(3)) if all(p.d for p in ps) else (0,0,0)
def actual_support(f):
    u,K=parse(f);Ki=vs(*u);G=[[u[i].der(j) for j in range(3)] for i in range(3)]
    w=[add([G[(i+2)%3][(i+1)%3],G[(i+1)%3][(i+2)%3].scale(-1)]) for i in range(3)]
    dw=[[w[i].der(j) for j in range(3)] for i in range(3)]
    Hw=[dw[i][j].der(l) for i in range(3) for j in range(3) for l in range(3)]
    Z=sqsum(w);q=[add(mul(G[i][j],w[j]) for j in range(3)) for i in range(3)]
    rho=add(mul(x,x) for x in w).scale(1/Z)
    d=add(mul(x,x) for r in dw for x in r).scale(1/Z)
    j=add(mul(w[i],q[i]) for i in range(3)).scale(1/Z);p=j.mean()
    v=[add([q[i],w[i].scale(-p)]) for i in range(3)]
    a=add(mul(x,x) for x in v).scale(1/Z)
    h=add([j,rho.scale(-p)]);h2s=ps(h,h);hrs=ps(h,rho);r2s=ps(rho,rho)
    dr=[rho.der(i) for i in range(3)];Hr=[[dr[i].der(j) for j in range(3)] for i in range(3)]
    dr2=add(mul(x,x) for x in dr);lapr=add(Hr[i][i] for i in range(3))
    gd=[d.der(i) for i in range(3)]
    divF=[add(mul(dw[a0][l],G[i][a0].der(l)) for a0 in range(3) for l in range(3)) for i in range(3)]
    md=add(mul(w[i],divF[i]) for i in range(3)).scale(1/Z)
    mixed=add(mul(dw[i][j0],q[i].der(j0)) for i in range(3) for j0 in range(3))
    ws=add(mul(mul(dw[i][j0],dw[i][k]),G[k][j0]) for i in range(3) for j0 in range(3) for k in range(3)).scale(1/Z)
    hv=add(mul(x,x) for x in Hw).scale(1/Z)
    fs=add(mul(mul(dr[i],dr[j0]),G[i][j0]) for i in range(3) for j0 in range(3))
    H2=add(mul(x,x) for r in Hr for x in r)
    HCs=vmax(*(ps(Hr[i][j0],dr[i],dr[j0]) for i in range(3) for j0 in range(3)))
    R4s=ps(dr2,dr2);DLs=ps(d,lapr);DRs=ps(d,dr2);GD=add(mul(gd[i],dr[i]) for i in range(3));D2s=ps(d,d)
    rs=support(rho);hs=vmax(h2s,hrs,r2s)
    # Exact complete signed numerator supports, or exact Minkowski product-support uppers for expensive products; h_nu² support in union of h0²,h0 rho,rho².
    leaf=[vs(a,rho),hs,vs(md,rho),rs,vs(ws,rho),support(fs),vs(hv,rho),vmax(support(H2),HCs,R4s),vmax(DLs,DRs,support(GD)),DRs,D2s]
    # Moment/Cauchy means on both grid and continuum; products of real polynomials.
    # F2=mean|divF|², S²=Z/2, R4=|dr|⁴, H2=|Hessρ|², D2=d², dr2, lapr², gd².
    moment=vmax(vs(rho,a,H2,dr2,hv,mixed),DRs,D2s,R4s,hs,times(Ki,2),times(vs(*divF),2),times(support(lapr),2),times(vs(*gd),2))
    euleaf=[vs(a,rho),h2s];eumoment=vmax(vs(a,rho),h2s)
    assert all(leaf[i][j]<=8*Ki[j] for i in range(len(leaf)) for j in range(3))
    assert all(moment[j]<=8*Ki[j] for j in range(3))
    assert all(rs[j]<=2*Ki[j] for j in range(3))
    return dict(Ki=Ki,rho_support=rs,leaf=leaf,moment=moment,Euler_leaf=euleaf,Euler_moment=eumoment)
def plan(K,M,SUP,cap=2048):
    old=gates(K,M,cap);eps=F(1,16);nu=F(1,100)
    low=F(old['rho_lower']);hi=F(old['rho_upper']);a=eps+(low+hi)/2
    S=F(old['S_lower']);Q=F(old['q_upper']);V=M['V'];H0=M['H0'];H=M['Hmax'];Z=M['Z']
    mc=sqrtb(M['divF2']/Z);ws=sqrtb(M['d2']*Z);fs=sqrtb(M['dr4']*Z/2)
    h2=M['Hrho2'];hcross=sqrtb(h2*M['dr4']);h4=M['dr4']
    c1=sqrtb(M['d2']*M['laprho2']);c2=M['ddr2'];c3=sqrtb(M['gdens2']*M['dr2']);V1=M['Bv']/Z;mix=abs(M['mixed'])/Z
    tol=F(1,320000000000)
    @lru_cache(None)
    def bounds(m):
        n=m+1;z=Q**n;d=1-Q;T0=z/d;T1=z*(n/d+Q/d**2);T2=z*(n*n/d+2*n*Q/d**2+Q*(1+Q)/d**3)
        dl=2*T0/n;d1=2*T0/S;d2=2*a*T0/S**3+2*T1/S**2;d3=(3*a*a/S**5+1/S**3)*T0+3*a*T1/S**4+T2/S**3
        return ([4*V*dl,4*H*d1,8*nu*mc*dl,8*nu*mix*dl,8*nu*ws*dl,2*nu*fs*d1,8*nu*nu*V1*dl,2*nu*nu*(h2*d1+2*hcross*d2+h4*d3),8*nu*nu*(max(c1,c3)*d1+c2*d2),4*nu*nu*c2*d2,4*nu*nu*M['d2']*d1],[2*(1+eps)*V*dl,4*H0*d1],[4*V*dl,4*H0*d1])
    def solve(idx,j):
        if bounds(cap)[idx][j]>tol:return None
        l,h=-1,cap
        while h-l>1:
            m=(l+h)//2
            if bounds(m)[idx][j]<=tol:h=m
            else:l=m
        return h
    ms=[[solve(i,j) for j in range(k)] for i,k in [(0,11),(1,2),(2,2)]]
    assert all(x is not None for z in ms for x in z)
    assert max(ms[0])==old['m_all'] and max(ms[1])==old['m_Euler_Qsp'] and max(ms[2])==old['m_Euler_QKsp']
    def rect(i):
        leaf=SUP['leaf'] if i==0 else SUP['Euler_leaf'];mom=SUP['moment'] if i==0 else SUP['Euler_moment'];rs=SUP['rho_support'];Ki=SUP['Ki']
        Ns=[1+max(mom[k],max(ms[i][j]*rs[k]+leaf[j][k] for j in range(len(leaf)))) for k in range(3)]
        generic=[1+(2*max(ms[i])+(8 if i==0 else 6))*k for k in Ki]
        assert all(Ns[k]<=generic[k] for k in range(3))
        return dict(N=Ns,volume=math.prod(Ns),generic_N=generic,generic_volume=math.prod(generic),degrees=ms[i],analytic_preview=[float(bounds(m)[i][j]) for j,m in enumerate(ms[i])])
    return dict(all=rect(0),Qsp=rect(1),QKsp=rect(2),old_isotropic=[old['N_all'],old['N_Euler_Qsp'],old['N_Euler_QKsp']],q_upper=old['q_upper'],S_lower=old['S_lower'],scope='Sufficient actual support rectangular Cheb gate, independent leaf degrees, same ABS/32; not minimum grid among all integration methods')
def main():
    sh=json.load(open(sys.argv[1]));assert hashlib.sha256(canon([[g['id'],g['field_sha']] for g in sh['fields']]).encode()).hexdigest()==sh['sha'];out=[]
    for f in sh['fields']:
        K,M=moments(f);sup=actual_support(f);g=plan(K,M,sup)
        one=dict(id=f['id'],field_sha=f['field_sha'],support=sup,gate=g);out.append(one)
        print('CORE512_RECT_GATE '+json.dumps(dict(id=f['id'],sha=f['field_sha'],A=g['all']['N'],Q=g['Qsp']['N'],K=g['QKsp']['N'],gA=g['all']['generic_N'],gQ=g['Qsp']['generic_N'],gK=g['QKsp']['generic_N'],iso=g['old_isotropic'])),flush=True)
        Path(sys.argv[2]).write_text(json.dumps(dict(shard=sh['sha'],family=sh['family'],rows=out),indent=2))
if __name__=='__main__':main()
