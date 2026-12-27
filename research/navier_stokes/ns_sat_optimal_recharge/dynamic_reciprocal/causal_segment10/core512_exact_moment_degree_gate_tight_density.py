#!/usr/bin/env python3
"""Exact moment-weighted sufficient quadrature degree for frozen CORE512.
No grid execution or automatic relabeling; integer complex Fourier convolution."""
import json,sys,math,hashlib
from fractions import Fraction as F
from pathlib import Path
from collections import defaultdict
ZERO=(0,0,0)
def clean(d):return {k:v for k,v in d.items() if v!=(0,0)}
class P:
    def __init__(self,d=None,den=1):
        self.d={} if d is None else clean(d);self.den=den
    def scale(self,s):
        s=F(s);return P({k:(a*s.numerator,b*s.numerator) for k,(a,b) in self.d.items()},self.den*s.denominator)
    def der(self,j):
        return P({k:(-k[j]*b,k[j]*a) for k,(a,b) in self.d.items()},self.den)
    def mean(self):
        a,b=self.d.get(ZERO,(0,0));assert b==0;return F(a,self.den)
    def sqnorm(self):return F(sum(a*a+b*b for a,b in self.d.values()),self.den*self.den)
    def l1(self):return F(sum(abs(a)+abs(b) for a,b in self.d.values()),self.den)
def add(xs):
    xs=list(xs);den=math.lcm(*(x.den for x in xs));d=defaultdict(lambda:[0,0])
    for x in xs:
        f=den//x.den
        for k,(a,b) in x.d.items():d[k][0]+=a*f;d[k][1]+=b*f
    return P({k:tuple(v) for k,v in d.items()},den)
def mul(x,y):
    d=defaultdict(lambda:[0,0])
    for k,(a,b) in x.d.items():
        for l,(c,e) in y.d.items():
            n=(k[0]+l[0],k[1]+l[1],k[2]+l[2]);d[n][0]+=a*c-b*e;d[n][1]+=a*e+b*c
    return P({k:tuple(v) for k,v in d.items()},x.den*y.den)
def dotmean(x,y):
    a=0
    for k,(r,i) in x.d.items():
        s,j=y.d.get(k,(0,0));a+=r*s+i*j
    return F(a,x.den*y.den)
def sqsum(xs):return sum(x.sqnorm() for x in xs)
def sqrtb(x,bits=80,upper=True):
    assert x>=0
    n=x.numerator<<(2*bits);d=x.denominator
    a=math.isqrt(n//d)
    if upper and a*a*d<n:a+=1
    return F(a,1<<bits)
def canon(x):return json.dumps(x,separators=(',',':'),ensure_ascii=False)
def parse(f):
    m=f['exact_modes'];assert hashlib.sha256(canon(m).encode()).hexdigest()==f['field_sha']
    z=[(tuple(k),[[F(x) for x in c] for c in v]) for k,v in m]
    den=math.lcm(*(x.denominator for _,v in z for c in v for x in c))
    u=[P({k:tuple(int(x*den) for x in v[i]) for k,v in z},den) for i in range(3)]
    assert not add(u[i].der(i) for i in range(3)).d
    return u,max(abs(x) for k,_ in z for x in k)
def moments(f):
    u,K=parse(f);G=[[u[i].der(j) for j in range(3)] for i in range(3)]
    w=[add([G[(i+2)%3][(i+1)%3],G[(i+1)%3][(i+2)%3].scale(-1)]) for i in range(3)]
    dw=[[w[i].der(j) for j in range(3)] for i in range(3)]
    Hw=[dw[i][j].der(l) for i in range(3) for j in range(3) for l in range(3)]
    U=sqsum(u);Z=sqsum(w);A=sqsum(x for row in dw for x in row);Bv=sqsum(Hw)
    assert U>0 and Z>0
    q=[add(mul(G[i][j],w[j]) for j in range(3)) for i in range(3)]
    rho=add(mul(x,x) for x in w).scale(1/Z)
    d=add(mul(x,x) for row in dw for x in row).scale(1/Z)
    j=add(mul(w[i],q[i]) for i in range(3)).scale(1/Z);p=j.mean();m=A/Z
    assert rho.mean()==1 and d.mean()==m
    v=[add([q[i],w[i].scale(-p)]) for i in range(3)]
    h=add([j,rho.scale(-p)]);hmax=add([h,rho.scale(F(1,100)*m)])
    dr=[rho.der(i) for i in range(3)]
    Hr=[dr[i].der(j) for i in range(3) for j in range(3)]
    lapr=add(dr[i].der(i) for i in range(3))
    gd=[d.der(i) for i in range(3)]
    gd2=add(mul(x,x) for x in dr)
    # Exact divergence of FJ, via expanded local contraction; no pressure or cutoff.
    divF=[add(mul(dw[a][l],G[i][a].der(l)) for a in range(3) for l in range(3)) for i in range(3)]
    mixed=sum(dotmean(dw[i][j],q[i].der(j)) for i in range(3) for j in range(3))
    mom=dict(V=sqsum(v)/Z,H0=h.sqnorm(),Hmax=max(h.sqnorm(),hmax.sqnorm()),rho2=rho.sqnorm(),d2=d.sqnorm(),
      dr2=sqsum(dr),dr4=gd2.sqnorm(),Hrho2=sqsum(Hr),laprho2=lapr.sqnorm(),gdens2=sqsum(gd),
      ddr2=dotmean(d,gd2),divF2=sqsum(divF),mixed=mixed,Z=Z,U=U,A=A,Bv=Bv,
      R=sum(x.l1()**2 for x in w)/Z,
      rho_nonzero_l1=sum(sqrtb(F(a*a+b*b,rho.den*rho.den)) for k,(a,b) in rho.d.items() if k!=ZERO))
    assert mom['ddr2']>=0 and mom['R']>=1
    return K,mom
def gates(K,M,cap=2048):
    eps=F(1,16);nu=F(1,100);R=M['R'];s=M['rho_nonzero_l1'];lo=max(F(0),1-s);hi=min(R,1+s);assert 0<=lo<=hi
    a=eps+(lo+hi)/2;b=(hi-lo)/2
    S=sqrtb((eps+lo)*(eps+hi),bits=40,upper=False);assert S>0
    Q=b/(a+S);n=(Q.numerator*(1<<24)+Q.denominator-1)//Q.denominator;Q=F(n,1<<24);assert 0<=Q<1
    V=M['V'];H0=M['H0'];H=M['Hmax'];Z=M['Z']
    # Cauchy with exact nonnegative polynomial moments; rational sqrt upper.
    mc=sqrtb(M['divF2']/Z);ws=sqrtb(M['d2']*Z);fs=sqrtb(M['dr4']*Z/2)
    h2=M['Hrho2'];hcross=sqrtb(h2*M['dr4']);h4=M['dr4']
    c1=sqrtb(M['d2']*M['laprho2']);c2=M['ddr2'];c3=sqrtb(M['gdens2']*M['dr2'])
    V1=M['Bv']/Z;mix=abs(M['mixed'])/Z
    tol=F(1,320000000000) # ABS/32
    def bounds(m):
        n=m+1;z=Q**n;d=1-Q
        T0=z/d;T1=z*(n/d+Q/d**2);T2=z*(n*n/d+2*n*Q/d**2+Q*(1+Q)/d**3)
        dl=2*T0/n;d1=2*T0/S;d2=2*a*T0/S**3+2*T1/S**2
        d3=(3*a*a/S**5+1/S**3)*T0+3*a*T1/S**4+T2/S**3
        # Max Qsp/QKsp, all viscosities including endpoints.
        E=[4*V*dl,4*H*d1,8*nu*mc*dl,8*nu*mix*dl,8*nu*ws*dl,2*nu*fs*d1,
           8*nu*nu*V1*dl,2*nu*nu*(h2*d1+2*hcross*d2+h4*d3),
           8*nu*nu*(max(c1,c3)*d1+c2*d2),4*nu*nu*c2*d2,4*nu*nu*M['d2']*d1]
        # Qsp/QKsp separately Euler center and directional.
        EUQ=[2*(1+eps)*V*dl,4*H0*d1]
        EUK=[4*V*dl,4*H0*d1]
        return E,EUQ,EUK
    def solve(idx):
        if max(bounds(cap)[idx])>tol:return None,None,None
        lo,hi=-1,cap
        while hi-lo>1:
            md=(lo+hi)//2
            if max(bounds(md)[idx])<=tol:hi=md
            else:lo=md
        E=bounds(hi)[idx]
        return hi,2*K*hi+(8 if idx==0 else 6)*K+1,[str(float(x)) for x in E]
    de,N,err=solve(0);dq,Nq,eq=solve(1);dk,Nk,ek=solve(2)
    return dict(rho_lower=str(lo),rho_upper=str(hi),S_lower=str(S),q_upper=str(Q),m_all=de,N_all=N,err_all=err,m_Euler_Qsp=dq,N_Euler_Qsp=Nq,err_Euler_Qsp=eq,m_Euler_QKsp=dk,N_Euler_QKsp=Nk,err_Euler_QKsp=ek,degree_cap=cap,per_leaf_exact_tol=str(tol),bound_scope='minimum degree for stated sufficient rational gate; not true minimum N; error previews only')
def main():
    sh=json.load(open(sys.argv[1]));assert hashlib.sha256(canon([[g['id'],g['field_sha']] for g in sh['fields']]).encode()).hexdigest()==sh['sha']
    out=[]
    for f in sh['fields']:
        K,M=moments(f);g=gates(K,M)
        row=dict(id=f['id'],field_sha=f['field_sha'],K=K,exact_moments={k:str(v) for k,v in M.items()},gate=g)
        out.append(row);print('CORE512_MOMENT_GATE',row['id'],g['N_all'],g['N_Euler_Qsp'],g['N_Euler_QKsp'],flush=True)
        Path(sys.argv[2]).write_text(json.dumps(dict(shard=sh['sha'],family=sh['family'],rows=out),indent=2))
if __name__=='__main__':main()
