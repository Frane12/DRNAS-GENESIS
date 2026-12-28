#!/usr/bin/env python3
"""Same independently audited full12 direct route, frozen 56 original FAIL profiles K=1."""
import json,math,sys,hashlib,ctypes
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from core512_exact_moment_degree_gate_tight_density import P,add,mul,dotmean,sqsum,parse,moments,gates,sqrtb
LD=np.longdouble
assert np.finfo(LD).nmant>=63 and np.finfo(LD).minexp<=-16382 and np.finfo(LD).maxexp>=16384
assert ctypes.CDLL(None).fegetround()==0  # Linux FE_TONEAREST
assert np.longdouble(1)+np.longdouble(2)**(-60)!=np.longdouble(1)
root=Path(__file__).parent
manifest=json.loads((root/'core512_full12_feasible56_manifest.json').read_text())
sel=next(r for r in manifest['rows'] if r['id']==sys.argv[1]);assert sel['plan']=='FEASIBLE_EXISTING_AUDITED_WIDTH' and sel['original_status']=='FAIL_NUMERIC'
sh=json.loads((root/'core512_f4.json').read_text());assert sh['sha']==manifest['source_shard_sha']
assert hashlib.sha256(json.dumps([[f['id'],f['field_sha']] for f in sh['fields']],separators=(',',':'),ensure_ascii=False).encode()).hexdigest()==sh['sha']
row=next(r for r in sh['fields'] if r['id']==sel['id']);assert row['field_sha']==sel['field_sha'] and row['id']!='near_laplacian_gram_21'
assert row['K']==1 and row['epsilon']==0.0625 and row['nu_ladder']==[0.01,0.0001,0.000001,1e-8,0]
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
_,M=moments(row);g=gates(K,M);N=g['N_all'];assert K==1 and N==sel['isotropic_N_all'] and N**3<=manifest['resource_cap'] and N<=255
V=a.mean();assert V==M['V'] and h2.mean()==M['H0'] and hv.mean()==M['Bv']/Z and D2.mean()==M['d2'] and DR.mean()==M['ddr2']
eps=F(1,16);R=F(g['rho_upper']);Q=F(g['q_upper']);S=F(g['S_lower']);lo=F(g['rho_lower']);aa0=eps+(lo+R)/2
# name, exact polynomial, nonpolynomial factor log or inv^k, provably nonnegative numerator
items=[('B',rho,0,True),('ab',a,0,True),('mdb',md,0,False),('wsb',ws,0,False),('hvb',hv,0,True),
 ('h2',h2,1,True),('hr',hr,1,False),('rho2',r2,1,True),('fs',fs,1,False),('H2',H2,1,True),
 ('HC',HC,2,False),('R4',R4,3,True),('DL',DL,1,False),('DR',DR,2,True),('GD',GD,1,False),('D2',D2,1,True)]
def ld(f):
    f=F(f);assert abs(f.numerator).bit_length()<=4096 and f.denominator.bit_length()<=4096
    y=LD(str(f.numerator))/LD(str(f.denominator));assert np.isfinite(y) and (not f or y!=0)
    return y
pi=LD("3.141592653589793238462643383279502884")
def trig(fr):
    # reduced exact rational full-turn phase in [-1/2,1/2].
    fr=fr-F(math.floor(fr+F(1,2)));x=2*pi*ld(fr);x2=x*x
    v=LD(1);c=v;w=x;s=w
    for n in range(1,31):
        v=-v*x2/LD((2*n-1)*(2*n));c+=v
        w=-w*x2/LD((2*n)*(2*n+1));s+=w
    return c,s
def table(N,K,sh):
    return np.array([[trig(F(k,N)*(j+sh)) for k in range(-K,K+1)] for j in range(N)],dtype=LD)
class Direct:
    def __init__(self,poly,N,shift):
        K=max(abs(x) for k in poly.d for x in k) if poly.d else 0
        assert K<=8 and poly.l1()<=2**128
        self.K=K;D=2*K+1
        self.Re=np.zeros((D,D,D),dtype=LD);self.Im=self.Re.copy()
        for k,(a,b) in poly.d.items():
            idx=tuple(x+K for x in k);self.Re[idx]=ld(F(a,poly.den));self.Im[idx]=ld(F(b,poly.den))
        self.tx,self.ty,self.tz=[table(N,K,s) for s in shift]
    def slab(self,i):
        c,s=self.tx[i,:,0],self.tx[i,:,1]
        cr=np.einsum('i,ijk->jk',c,self.Re)-np.einsum('i,ijk->jk',s,self.Im)
        ci=np.einsum('i,ijk->jk',s,self.Re)+np.einsum('i,ijk->jk',c,self.Im)
        dc=self.ty[:,:,0]@cr-self.ty[:,:,1]@ci
        ds=self.ty[:,:,1]@cr+self.ty[:,:,0]@ci
        out=dc@self.tz[:,:,0].T-ds@self.tz[:,:,1].T
        assert all(x.dtype==np.dtype(LD) for x in (cr,ci,dc,ds,out))
        return out
def pairwise(x):
    x=np.ravel(x).copy()
    while len(x)>1:
        n=len(x);k=n//2
        y=x[:2*k:2]+x[1:2*k:2]
        x=np.concatenate((y,x[-1:])) if n%2 else y
    return x[0]
def log_series(z):
    z2=z*z;term=z.copy() if hasattr(z,'copy') else z
    out=term.copy() if hasattr(term,'copy') else term
    for n in range(1,26):
        term=term*z2;out=out+term/LD(2*n+1)
    return 2*out
ln2=log_series(LD(1)/3)
def log1p16(rho):
    x=1+16*rho;m,e=np.frexp(x);assert np.all(np.isfinite(x)) and np.min(e)>=1 and np.max(e)<=256
    y=2*m;z=(y-1)/(y+1)
    return log_series(z)+ln2*(e-1).astype(LD)

tau=F(1,10**15);rt=F(1,10**17)
drerr=tau*rho.l1();bm=F(math.ceil(math.log2(float(1+16*R)))+1);assert 2**int(bm)>=1+16*R and bm<=256
db=16*drerr+tau
def ar_product(poly,k):
    L=poly.l1();dP=tau*L
    if k==0:W=bm;dW=db
    else:W=eps**(-k);dW=k*drerr/eps**(k+1)+rt*(W+1)
    return dP*W+(L+dP)*dW+rt*(L+dP+1)*(W+dW+1)
def iv(c,e=F(0)):return (F(c),F(e))
def ivadd(*xs):return (sum(x[0] for x in xs),sum(x[1] for x in xs))
def sc(x,s):return (x[0]*s,x[1]*abs(s))
def sub(x,y):return ivadd(x,sc(y,-1))
def bounds(nu,kind):
    mm=(N-1-8*K)//(2*K);assert mm==g['m_all']
    z=Q**(mm+1);d0=1-Q;n=mm+1
    T0=z/d0;T1=z*(n/d0+Q/d0**2);T2=z*(n*n/d0+2*n*Q/d0**2+Q*(1+Q)/d0**3)
    dl=2*T0/n;d1=2*T0/S;d2=2*aa0*T0/S**3+2*T1/S**2
    d3=(3*aa0*aa0/S**5+1/S**3)*T0+3*aa0*T1/S**4+T2/S**3
    hn=add([h,rho.scale(nu*m)]).sqnorm()
    c0=(1+eps) if kind=='Qsp' else F(2)
    return [2*c0*V*dl,4*hn*d1,4*nu*c0*sqrtb(M['divF2']/Z)*dl,4*nu*c0*abs(M['mixed'])/Z*dl,8*nu*sqrtb(M['d2']*Z)*dl,2*nu*sqrtb(M['dr4']*Z/2)*d1,
          8*nu*nu*(M['Bv']/Z)*dl,2*nu*nu*(M['Hrho2']*d1+2*sqrtb(M['Hrho2']*M['dr4'])*d2+M['dr4']*d3),
          8*nu*nu*(max(sqrtb(M['d2']*M['laprho2']),sqrtb(M['gdens2']*M['dr2']))*d1+M['ddr2']*d2),4*nu*nu*M['ddr2']*d2,4*nu*nu*M['d2']*d1]
LEAF=['centered_stretching_variance','physical_directional','mixed_div_FJ','mixed_gradient_q','weighted_strain','Fisher_strain','weighted_vorticity_Hessian','Fisher_Hessian','density_gradient_cross','density_log_gradient','density_square']
NUS=[F(1,100),F(1,10000),F(1,1000000),F(1,100000000),F(0)]
def make(W,nu,kind):
    B=W['B'];C0=sub(iv(1),sc(W['b'],eps));C=C0 if kind=='Qsp' else B
    st=sub(W['ab'],sc(C,V))
    direction=sc(ivadd(W['h2'],sc(W['hr'],2*nu*m),sc(W['rho2'],nu*nu*m*m)),2)
    mixD=sc(sub(W['mdb'],sc(C,md.mean())),-2*nu)
    mixG=sc(ivadd(B,C0) if kind=='Qsp' else sc(B,2),2*nu*M['mixed']/Z)
    strain=sc(ivadd(W['wsb'],sc(B,ws.mean())),-2*nu)
    fstrain=sc(W['fs'],-nu)
    v1=sc(ivadd(W['hvb'],sc(B,hv.mean())),-2*nu*nu)
    v2=sc(ivadd(W['H2'],sc(W['HC'],-2),W['R4']),-nu*nu)
    v3=sc(sub(W['DL'],W['DR']),4*nu*nu)
    v3alt=sc(W['GD'],-4*nu*nu)
    v4=sc(W['DR'],2*nu*nu);v5=sc(W['D2'],-2*nu*nu)
    raw=[st,direction,mixD,mixG,strain,fstrain,v1,v2,v3,v4,v5]
    ae=bounds(nu,kind);assert max(ae)<=F(1,320000000000)
    def pack(x,e):return dict(c=str(x[0]),arithmetic=str(x[1]),analytic=str(e),lo=str(x[0]-x[1]-e),hi=str(x[0]+x[1]+e),preview=[float(x[0]),float(x[1]),float(e)])
    return dict(leaves=[pack(x,e) for x,e in zip(raw,ae)],V3_alt=pack(v3alt,ae[8]),raw7=[pack(x,e) for x,e in zip(raw[:6]+[ivadd(*raw[6:])],ae[:6]+[sum(ae[6:])])],total=pack(ivadd(*raw),sum(ae)))
out=[]
for shift in [(F(0),F(0),F(0)),(F(1,3),F(1,5),F(1,7))]:
    rD=Direct(rho,N,shift);ds=[Direct(x,N,shift) for name,x,k,nn in items]
    sums=np.zeros((len(items)+1,N),dtype=LD)
    for i in range(N):
        ro=np.maximum(0,rD.slab(i));assert np.all(np.isfinite(ro)) and np.max(ro)<=ld(R+drerr)
        b=log1p16(ro);r=ro+ld(eps);in1=1/r
        weights=[b,in1,in1*in1,in1*in1*in1]
        sums[0,i]=pairwise(b)
        for k0,((name,poly,k,nn),dd) in enumerate(zip(items,ds)):
            x=dd.slab(i)
            if nn:x=np.maximum(0,x)
            sums[k0+1,i]=pairwise(x*weights[k])
    means=[pairwise(sums[k])/LD(N**3) for k in range(len(sums))]
    W={'b':iv(str(means[0]),db+rt*(bm+db+1))}
    W.update({name:iv(str(x),ar_product(poly,k)) for (name,poly,k,nn),x in zip(items,means[1:])})
    vals={kind+':'+str(nu):make(W,nu,kind) for kind in ('Qsp','QKsp') for nu in NUS}
    one=dict(shift=[str(x) for x in shift],N=N,values=vals)
    out.append(one)
    Path(sys.argv[2]).write_text(json.dumps(dict(id=row['id'],field_sha=row['field_sha'],N=N,leaf_names=LEAF,rows=out),indent=2))
    print('CORE512_FULL12_SHIFT_COMPLETE',one['shift'],flush=True)
# Combine true continuum enclosures; sign mutation uses only intersection.
def intersect(x,y):
    lo=max(F(x['lo']),F(y['lo']));hi=min(F(x['hi']),F(y['hi']));assert lo<=hi
    return lo,hi
def absmin(x):return F(0) if x[0]<=0<=x[1] else min(abs(x[0]),abs(x[1]))
def absmax(x):return max(abs(x[0]),abs(x[1]))
certified={}
for key,v0 in out[0]['values'].items():
    v1=out[1]['values'][key];xx=[intersect(x,y) for x,y in zip(v0['leaves'],v1['leaves'])]
    # same full signed V3 direct/IBP must intersect both shifts.
    V3=intersect(v0['V3_alt'],v1['V3_alt']);assert max(xx[8][0],V3[0])<=min(xx[8][1],V3[1])
    for typ in ('leaves','raw7'):
        for x,y in zip(v0[typ],v1[typ]):
            assert abs(F(x['c'])-F(y['c']))+(F(x['hi'])-F(x['lo'])+F(y['hi'])-F(y['lo']))/2<F(1,10**10)
    certified[key]=xx
print('CORE512_FULL12_ALL_TEN_LEDGER_GATES_PASS '+row['id'],flush=True)
# Only after every field/viscosity/ledger gate passed, run any mutation.
summary={}
for key,xx in certified.items():
    mixed=pass_scalar=sign_caught=0;counts={str(r):0 for r in (10**6,10**9,10**12)}
    maxlower=F(0)
    for mask in range(1,1<<11):
        if mask.bit_count()<2:continue
        z=[x for i,x in enumerate(xx) if mask>>i&1]
        if not(any(x[0]>0 for x in z) and any(x[1]<0 for x in z)):continue
        mixed+=1;s=(sum(x[0] for x in z),sum(x[1] for x in z))
        den=absmax(s);num=sum(absmin(x) for x in z)
        if den:
            rr=num/den;maxlower=max(maxlower,rr)
            for r in counts:counts[r]+=rr>=int(r)
        elif num:
            for r in counts:counts[r]+=1
        if 2*den<=F(1,10**10):pass_scalar+=1;sign_caught+=1
    summary[key]=dict(signs=[1 if x[0]>0 else -1 if x[1]<0 else 0 for x in xx],maxwidth=max(float(x[1]-x[0]) for x in xx),mixed_masks=mixed,scalar_stealth_certified=pass_scalar,strict_sign_caught=sign_caught,ratio_counts=counts,max_ratio_lower=float(maxlower))
print('CORE512_FULL12_MUTATION_SUMMARY '+json.dumps(summary),flush=True)
Path(sys.argv[2]).write_text(json.dumps(dict(id=row['id'],field_sha=row['field_sha'],N=N,leaf_names=LEAF,rows=out,summary=summary,status='PASS_CONDITIONAL_IEEE_FULL12_RAW'),indent=2))
