#!/usr/bin/env python3
"""One frozen original FAIL field; analytic gate only, no grid."""
import json,sys,hashlib
from pathlib import Path
from fractions import Fraction as F
from core512_exact_moment_degree_gate_tight_density import P,add,mul,dotmean,sqsum,parse,moments,gates,sqrtb
root=Path(__file__).parent
manifest=json.loads((root/'core512_full12_feasible56_manifest.json').read_text())
remaining=sorted((r for r in manifest['rows'] if r['plan']=='ABSTAIN_RESOURCE'),key=lambda r:(r['rectangular_volume'],r['id']))
assert len(remaining)==390 and remaining[0]['id']=='near_laplacian_gram_11' and remaining[0]['rectangular_volume']==257**3
sh=json.loads((root/'core512_f4.json').read_text());assert sh['sha']=='b818f844e7b21e6ebb6c7092ac88fb4018ad178545d416eb8c9d916ab90bfae3'
row=next(r for r in sh['fields'] if r['id']=='near_laplacian_gram_11');assert row['field_sha']=='eaa51d536b5572b91c81d9146e6bb07d9fa4c88d2fbadae10d877596ad67f3b2'
assert row['K']==1 and row['epsilon']==0.0625
u,K=parse(row);G=[[u[i].der(j) for j in range(3)] for i in range(3)]
w=[add([G[(i+2)%3][(i+1)%3],G[(i+1)%3][(i+2)%3].scale(-1)]) for i in range(3)]
dw=[[w[i].der(j) for j in range(3)] for i in range(3)]
Hw=[dw[i][j].der(l) for i in range(3) for j in range(3) for l in range(3)]
Z=sqsum(w);A=sqsum(x for r in dw for x in r);m=A/Z
q=[add(mul(G[i][j],w[j]) for j in range(3)) for i in range(3)]
rho=add(mul(x,x) for x in w).scale(1/Z)
d=add(mul(x,x) for r in dw for x in r).scale(1/Z)
j=add(mul(w[i],q[i]) for i in range(3)).scale(1/Z);p=j.mean()
v=[add([q[i],w[i].scale(-p)]) for i in range(3)]
a=add(mul(x,x) for x in v).scale(1/Z)
h=add([j,rho.scale(-p)]);h2=mul(h,h);hr=mul(h,rho);r2=mul(rho,rho)
dr=[rho.der(i) for i in range(3)];Hr=[[dr[i].der(j) for j in range(3)] for i in range(3)]
dr2=add(mul(x,x) for x in dr);lapr=add(Hr[i][i] for i in range(3))
gd=[d.der(i) for i in range(3)]
divF=[add(mul(dw[a0][l],G[i][a0].der(l)) for a0 in range(3) for l in range(3)) for i in range(3)]
md=add(mul(w[i],divF[i]) for i in range(3)).scale(1/Z)
ws=add(mul(mul(dw[i][j0],dw[i][k]),G[k][j0]) for i in range(3) for j0 in range(3) for k in range(3)).scale(1/Z)
hv=add(mul(x,x) for x in Hw).scale(1/Z)
fs=add(mul(mul(dr[i],dr[j0]),G[i][j0]) for i in range(3) for j0 in range(3))
H2=add(mul(x,x) for r in Hr for x in r)
HC=add(mul(mul(Hr[i][j0],dr[i]),dr[j0]) for i in range(3) for j0 in range(3))
R4=mul(dr2,dr2);DL=mul(d,lapr);DR=mul(d,dr2);GD=add(mul(gd[i],dr[i]) for i in range(3));D2=mul(d,d)
_,M=moments(row);g=gates(K,M);assert K==1 and g['N_all']==257
V=a.mean();assert V==M['V'] and h2.mean()==M['H0'] and hv.mean()==M['Bv']/Z and D2.mean()==M['d2'] and DR.mean()==M['ddr2']
eps=F(1,16);R=F(g['rho_upper']);Q=F(g['q_upper']);S=F(g['S_lower']);lo=F(g['rho_lower']);aa0=eps+(lo+R)/2
# name, exact polynomial, nonpolynomial factor log or inv^k, provably nonnegative numerator
items=[('B',rho,0,True),('ab',a,0,True),('mdb',md,0,False),('wsb',ws,0,False),('hvb',hv,0,True),
 ('h2',h2,1,True),('hr',hr,1,False),('rho2',r2,1,True),('fs',fs,1,False),('H2',H2,1,True),
 ('HC',HC,2,False),('R4',R4,3,True),('DL',DL,1,False),('DR',DR,2,True),('GD',GD,1,False),('D2',D2,1,True)]

# Exact rational N_r=32 density range, not a full12 operational grid.
# Root-of-unity interval from recursive half-angle algebra, then symmetry.
def neg(x):return (-x[1],-x[0])
def root(x):return (sqrtb(x[0],bits=80,upper=False),sqrtb(x[1],bits=80,upper=True))
def halfplus(x):return ((1+x[0])/2,(1+x[1])/2)
def halfminus(x):return ((1-x[1])/2,(1-x[0])/2)
def timesi(x,y):
    z=[a*b for a in x for b in y];return min(z),max(z)
def addi(x,y):return x[0]+y[0],x[1]+y[1]
def scalei(x,a):return (a*x[0],a*x[1]) if a>=0 else (a*x[1],a*x[0])
one=(F(1),F(1));zero=(F(0),F(0))
cos1=zero;sin1=one
for _ in range(3): # pi/2 -> pi/4 -> pi/8 -> pi/16
    sin1=root(halfminus(cos1));cos1=root(halfplus(cos1))
NR=32
tr=[(one,zero)]
for j0 in range(1,NR):
    c,s0=tr[-1];tr.append((addi(timesi(c,cos1),neg(timesi(s0,sin1))),addi(timesi(c,sin1),timesi(s0,cos1))))
# Fixed denominator outward rounding of root intervals before integer point sums.
D=1<<70
def fixed(x):
    return (x[0].numerator*D//x[0].denominator,-((-x[1].numerator*D)//x[1].denominator))
tr=[(fixed(c),fixed(s0)) for c,s0 in tr]
def scalep(x,a):return (a*x[0],a*x[1]) if a>=0 else (a*x[1],a*x[0])
mn=None;mx=None
for i in range(NR):
    for j0 in range(NR):
        for k0 in range(NR):
            lower=upper=0
            for k,(a0,b0) in rho.d.items():
                c,s0=tr[(k[0]*i+k[1]*j0+k[2]*k0)%NR]
                L1,h1i=scalep(c,a0);L2,h2i=scalep(s0,-b0)
                lower+=L1+L2;upper+=h1i+h2i
            mn=lower if mn is None else min(mn,lower)
            mx=upper if mx is None else max(mx,upper)
density_grid_lo=F(mn,D*rho.den);density_grid_hi=F(mx,D*rho.den)
# True maxima/minima of the smooth periodic density have zero gradient.
# Nearest lattice point coordinate distances ≤ pi/NR. Taylor's integral
# formula and pi²<10 bound remainder by 5/NR² * sum_ij ||d_ij rho||∞.
Hsum=sum(F((sum(abs(x) for x in k))**2,rho.den)*sqrtb(F(a0*a0+b0*b0)) for k,(a0,b0) in rho.d.items())
radius_err=F(5,NR**2)*Hsum
oldlo,oldhi=lo,R
lo=max(F(0),oldlo,density_grid_lo-radius_err)
R=min(oldhi,density_grid_hi+radius_err)
assert 0<=lo<=1<=R
aa0=eps+(lo+R)/2
S=sqrtb((eps+lo)*(eps+R),bits=40,upper=False);assert S>0
qrat=((R-lo)/2)/(aa0+S)
Q=F((qrat.numerator*(1<<24)+qrat.denominator-1)//qrat.denominator,1<<24);assert 0<=Q<1

def degree(poly):
    return max((abs(x) for k in poly.d for x in k),default=0)
rho_degree=degree(rho);assert rho_degree==2
def degrees(*polys):return max(map(degree,polys))
def analytic_bounds(N,nu,kind):
    # N>degree(numerator)+m*degree(rho) ensures exact shifted trapezoid for polynomial part.
    def tail(*polys):
        d=degrees(*polys);m=(N-1-d)//rho_degree;assert m>=0
        z=Q**(m+1);d0=1-Q;n=m+1
        T0=z/d0;T1=z*(n/d0+Q/d0**2);T2=z*(n*n/d0+2*n*Q/d0**2+Q*(1+Q)/d0**3)
        dl=2*T0/n;d1=2*T0/S;d2=2*aa0*T0/S**3+2*T1/S**2
        d3=(3*aa0*aa0/S**5+1/S**3)*T0+3*aa0*T1/S**4+T2/S**3
        return dl,d1,d2,d3
    hn=add([h,rho.scale(nu*m)]).sqnorm()
    c0=(1+eps) if kind=='Qsp' else F(2)
    return [
        2*c0*V*tail(a,rho)[0],
        4*hn*tail(h2,hr,r2)[1],
        4*nu*c0*sqrtb(M['divF2']/Z)*tail(md,rho)[0],
        4*nu*c0*abs(M['mixed'])/Z*tail(rho)[0],
        8*nu*sqrtb(M['d2']*Z)*tail(ws,rho)[0],
        2*nu*sqrtb(M['dr4']*Z/2)*tail(fs)[1],
        8*nu*nu*(M['Bv']/Z)*tail(hv,rho)[0],
        2*nu*nu*(M['Hrho2']*tail(H2)[1]+2*sqrtb(M['Hrho2']*M['dr4'])*tail(HC)[2]+M['dr4']*tail(R4)[3]),
        8*nu*nu*(max(sqrtb(M['d2']*M['laprho2']),sqrtb(M['gdens2']*M['dr2']))*tail(DL,GD)[1]+M['ddr2']*tail(DR)[2]),
        4*nu*nu*M['ddr2']*tail(DR)[2],
        4*nu*nu*M['d2']*tail(D2)[1]
    ]
NUS=[F(1,100),F(1,10000),F(1,1000000),F(1,100000000),F(0)]
tol=F(1,320000000000)
def all_bounds(N):return {kind+':'+str(nu):analytic_bounds(N,nu,kind) for kind in ('Qsp','QKsp') for nu in NUS}
def ok(N):return max(x for xs in all_bounds(N).values() for x in xs)<=tol
lowN,highN=16,257;assert ok(highN)
while highN-lowN>1:
    md0=(highN+lowN)//2
    if ok(md0):highN=md0
    else:lowN=md0
N=highN;E=all_bounds(N)
out=dict(id=row['id'],field_sha=row['field_sha'],old_sufficient_N=257,new_sufficient_N=N,volume=N**3,resource_cap=256**3,tolerance=str(tol),status='ANALYTIC_FEASIBLE' if N**3<=256**3 else 'ABSTAIN_RESOURCE',rho_degree=rho_degree,support={name:degree(poly) for name,poly,_,_ in items},rho_lower=str(lo),rho_upper=str(R),S_lower=str(S),q_upper=str(Q),density_range=dict(sample_N=NR,sampled_lower=str(density_grid_lo),sampled_upper=str(density_grid_hi),radius_error=str(radius_err),old_lower=str(oldlo),old_upper=str(oldhi)),bounds={k:[str(x) for x in xs] for k,xs in E.items()},max_bound=float(max(x for xs in E.values() for x in xs)))
# Print concise exact-gate conclusion; all rational values in artifact.
Path(sys.argv[1]).write_text(json.dumps(out,indent=2))
print('GRAM11_ANALYTIC '+json.dumps({k:v for k,v in out.items() if k!='bounds'}),flush=True)
