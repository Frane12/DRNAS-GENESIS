#!/usr/bin/env python3
"""Exhaustive exact sign classification of the frozen empirically unresolved comparator coordinates.
Periodic raw contractions only. All bounds below exact rational (no FFT, no floating quadrature).
"""
import json,sys,math,hashlib,collections
from fractions import Fraction as F
from pathlib import Path
sys.set_int_max_str_digits(0)
from core512_exact_moment_degree_gate import P,add,mul,dotmean,sqsum,sqrtb,parse,canon
EPS=F(1,16); ZR=(F(0),F(0))
SP=('centered_stretching_variance','physical_directional','mixed_div_FJ','mixed_gradient_q','weighted_strain','Fisher_strain','Fisher_viscous_total')
VS=('weighted_vorticity_Hessian','Fisher_Hessian','density_gradient_cross','density_log_gradient','density_square')
NUS=[F(1,100),F(1,10000),F(1,1000000),F(1,100000000),F(0)]
def ip(x):return (F(x),F(x))
def ia(*a):return (sum(x[0] for x in a),sum(x[1] for x in a))
def im(a,b):
    v=[x*y for x in a for y in b];return min(v),max(v)
def sc(a,x):return im(a,ip(x))
def diff(a,b):return ia(a,sc(b,-1))
def intr(a,b):
    c=max(a[0],b[0]),min(a[1],b[1]);assert c[0]<=c[1],(a,b);return c
def istr(a):return [str(x) for x in a]
def sign(a):
    if a==ZR:return 'EXACT_ZERO'
    if a[0]>0:return 'PROVEN_POS'
    if a[1]<0:return 'PROVEN_NEG'
    return 'UNRESOLVED'
def log_basic(x):
    assert 1<=x<=2
    z=(x-1)/(x+1);n=24
    s=2*sum(z**(2*j+1)/F(2*j+1) for j in range(n))
    tail=2*z**(2*n+1)/((2*n+1)*(1-z*z))
    return s,s+tail
LN2=log_basic(F(2))
def log_rational(x):
    assert x>0
    k=0
    while x>=2:x/=2;k+=1
    while x<1:x*=2;k-=1
    return ia(log_basic(x),sc(LN2,k))
def enc_weighted(p,w,nonneg=False):
    if not p.d:return ZR
    M=p.mean()
    if nonneg:
        assert M>=0
        return sc(w,M)
    # exact Cauchy in periodic probability measure
    a=(w[0]+w[1])/2;r=(w[1]-w[0])/2*sqrtb(p.sqnorm(),bits=100)
    return a*M-r,a*M+r
def build(f):
    u,K=parse(f);G=[[u[i].der(j) for j in range(3)] for i in range(3)]
    w=[add([G[(i+2)%3][(i+1)%3],G[(i+1)%3][(i+2)%3].scale(-1)]) for i in range(3)]
    dw=[[w[i].der(j) for j in range(3)] for i in range(3)]
    Z=sqsum(w); A=sqsum(x for row in dw for x in row); m=A/Z
    assert Z>0 and A>0
    q=[add(mul(G[i][j],w[j]) for j in range(3)) for i in range(3)]
    rho=add(mul(x,x) for x in w).scale(1/Z)
    d=add(mul(x,x) for row in dw for x in row).scale(1/Z)
    j=add(mul(w[i],q[i]) for i in range(3)).scale(1/Z); p=j.mean()
    v=[add([q[i],w[i].scale(-p)]) for i in range(3)]
    a=add(mul(x,x) for x in v).scale(1/Z); V=sqsum(v)/Z
    assert a.mean()==V and rho.mean()==1 and d.mean()==m
    h=add([j,rho.scale(-p)])
    dr=[rho.der(l) for l in range(3)]
    Hr=[[dr[a0].der(l) for l in range(3)] for a0 in range(3)]
    lapr=add(dr[l].der(l) for l in range(3))
    gd=[d.der(l) for l in range(3)]
    dr2=add(mul(x,x) for x in dr)
    H2=add(mul(x,x) for row in Hr for x in row)
    HC=add(mul(Hr[i][k],mul(dr[i],dr[k])) for i in range(3) for k in range(3))
    R4=mul(dr2,dr2)
    ddr2=mul(d,dr2);d2=mul(d,d);dLap=mul(d,lapr);Grad=add(mul(gd[i],dr[i]) for i in range(3))
    hv=add(mul(x,x) for row in dw for x0 in row for x in [x0.der(l) for l in range(3)]).scale(1/Z)
    divF=[add(mul(dw[a0][l],G[i][a0].der(l)) for a0 in range(3) for l in range(3)) for i in range(3)]
    md=add(mul(w[i],divF[i]) for i in range(3)).scale(1/Z)
    mix=sum(dotmean(dw[i][l],q[i].der(l)) for i in range(3) for l in range(3))/Z
    ws=add(mul(G[k][l],mul(dw[i][l],dw[i][k])) for i in range(3) for l in range(3) for k in range(3)).scale(1/Z)
    fs=add(mul(G[i][j0],mul(dr[i],dr[j0])) for i in range(3) for j0 in range(3))
    # Exact finite translation projection: w(rho) is invariant under every shift
    # annihilating rho's Fourier support. Averaging removes all other numerator modes.
    shifts=[]
    from itertools import product
    for den in (2,3,4):
        for g in product(range(den),repeat=3):
            if any(g) and all(sum(k[j]*g[j] for j in range(3))%den==0 for k in rho.d):
                shifts.append((den,g))
    def proj(P0):
        return P({k:v0 for k,v0 in P0.d.items()
             if all(sum(k[j]*g[j] for j in range(3))%den==0 for den,g in shifts)},P0.den)
    one=P({(0,0,0):(1,0)})
    delta=rho.l1()-1;r0=F(17,16);Dpoly=add([rho,one.scale(-1)]).scale(1/r0)
    dmax=delta/r0;assert 0<=dmax<F(1,10)
    R=1+delta;L=1-delta;rl=L+EPS;ru=R+EPS
    degree=6;pw=[one]
    for n in range(degree):pw.append(mul(pw[-1],Dpoly))
    l17=log_rational(F(17))
    logtail=dmax**(degree+1)/(F(degree+1)*(1-dmax))
    def log1p(P0):
        P0=proj(P0)
        if not P0.d:return ZR
        s=sum(F((-1)**(n+1),n)*dotmean(P0,pw[n]) for n in range(1,degree+1))
        e=sqrtb(P0.sqnorm(),bits=160)*logtail
        return s-e,s+e
    def recip(P0,k):
        P0=proj(P0)
        if not P0.d:return ZR
        s=sum((-1)**n*math.comb(k+n-1,n)*dotmean(P0,pw[n]) for n in range(degree+1))/r0**k
        ratio=F(degree+k+1,degree+2)*dmax
        assert ratio<1
        tail=F(math.comb(k+degree,degree+1))*dmax**(degree+1)/(1-ratio)/r0**k
        e=sqrtb(P0.sqnorm(),bits=160)*tail
        return s-e,s+e
    lrho=log1p(rho);lone=log1p(one)
    B=ia(l17,lrho);C0=ia(ip(1),sc(ia(l17,lone),-EPS))
    def qsp_weight(P0):
        m0=P0.mean()
        return ia(sc(l17,(1+EPS)*m0),ip(-m0),log1p(P0),sc(lone,EPS*m0))
    def qk_weight(P0):
        return diff(log1p(P0),sc(lrho,P0.mean()))
    def plusB_weight(P0):
        return ia(sc(l17,2*P0.mean()),log1p(P0),sc(lrho,P0.mean()))
    cq=qsp_weight(a);ck=qk_weight(a)
    V1=sc(plusB_weight(hv),-2)
    V2=sc(ia(recip(H2,1),sc(recip(HC,2),-2),recip(R4,3)),-1)
    V2=intr(V2,(V2[0],-rl*dr2.mean()/ru**2))
    V3a=sc(diff(recip(dLap,1),recip(ddr2,2)),4)
    V3b=sc(recip(Grad,1),-4)
    V3=intr(V3a,V3b)
    V4=sc(recip(ddr2,2),2)
    V5=sc(recip(d2,1),-2)
    Fvis=[V1,V2,V3,V4,V5]
    Str=sc(plusB_weight(ws),-2)
    Fish=sc(recip(fs,1),-1)
    mdq=sc(qsp_weight(md),-2)
    mdk=sc(qk_weight(md),-2)
    out={}
    for nu in NUS:
        hn=add([h,rho.scale(nu*m)])
        D=intr(sc(recip(mul(hn,hn),1),2),(2*hn.sqnorm()/ru,2*hn.sqnorm()/rl))
        assert sign(D) in ('PROVEN_POS','EXACT_ZERO')
        visc=[sc(x,nu**2) for x in Fvis];vt=ia(*visc)
        qsp=[cq,D,sc(mdq,nu),sc(ia(B,C0),2*nu*mix),sc(Str,nu),sc(Fish,nu),vt]
        qk=[ck,D,sc(mdk,nu),sc(B,4*nu*mix),sc(Str,nu),sc(Fish,nu),vt]
        res={**{'Qsp.'+k:x for k,x in zip(SP,qsp)},**{'QKsp.'+k:x for k,x in zip(SP,qk)},**{'V.'+k:x for k,x in zip(VS,visc)}}
        out[str(nu)]=res
    return out,dict(V=str(V),H0=str(h.sqnorm()),rho_min=str(L),rho_max=str(R),exact_shifts=len(shifts),degree=degree,nu0_direction=('EXACT_ZERO' if not h.d else 'PROVEN_POS'),V3_route_intersection=[istr(V3a),istr(V3b)])
def main():
    sh=json.load(open(sys.argv[1])); comp=json.load(open(sys.argv[2]))
    assert hashlib.sha256(canon([[g['id'],g['field_sha']] for g in sh['fields']]).encode()).hexdigest()==sh['sha']
    cr={(x['field_sha'],F(str(x['nu']))):x for x in comp['rows']}; assert len(cr)==2560
    out=[];counts=collections.Counter();own=collections.Counter();mut=[]
    for f in sh['fields']:
        bounds,meta=build(f)
        for nu in NUS:
            original=cr[(f['field_sha'],nu)]
            B=bounds[str(nu)];seen=[]
            for key,orig in original['signs'].items():
                assert key in B
                if orig=='unresolved':
                    s=sign(B[key]);counts[s]+=1;own[key]+=1
                    seen.append(dict(coordinate=key,classification=s,exact_interval=istr(B[key]),source='exact translation projection and degree6 log/reciprocal moments'))
            out.append(dict(id=f['id'],field_sha=f['field_sha'],nu=str(nu),original_unresolved=seen,all_certified_signs={k:sign(v) for k,v in B.items()},meta=meta))
            # Known rigorous actual near-helical pair/four sign certificate on frozen inputs.
            # Do not use any empirical interval to establish ratios.
            if f['family']=='near_helical_stealth' and nu>0:
                delta=F(f['meta']['stealth_delta'])
                assert delta<=F(1,1000)
                D='Qsp.physical_directional';v5='V.density_square'
                assert sign(B[D])=='PROVEN_POS' and sign(B[v5])=='PROVEN_NEG'
                assert sign(B['V.Fisher_Hessian'])=='PROVEN_NEG' and sign(B['V.density_log_gradient'])=='PROVEN_POS'
                pair_lower=nu**2/(210*delta**2)
                pair_abs=420*delta**2;four_abs=422*delta**2
                mut.append(dict(id=f['id'],field_sha=f['field_sha'],nu=str(nu),delta=str(delta),pair_ratio_lower=str(pair_lower),
                    ratio_tiers=[n for n in (10**6,10**9,10**12) if pair_lower>=n],
                    pair_scalar_stealth=pair_abs<=F(1,10**10),four_scalar_stealth=four_abs<=F(1,10**10),
                    pair_scalar_delta_bound=str(pair_abs),four_scalar_delta_bound=str(four_abs),
                    strict_sign_aware_reject=True,source='independent actual paired/four-sign proof eae6c446 and e3e98db4; original frozen metadata and exact signs'))
        print('EXACT_SIGN_FIELD',f['id'],dict(counts),flush=True)
    Path(sys.argv[3]).write_text(json.dumps(dict(shard=sh['sha'],family=sh['family'],counts=dict(counts),ownership=dict(own),rows=out,certified_mutations=mut),indent=2))
if __name__=='__main__':main()
