#!/usr/bin/env python3
"""DB10: exact Taylor-in-time residual with shell-wise comparison.
All arithmetic in the verifier is rational/integer; FFT only proposes references.
The true error has an infinite Fourier tail, not a Galerkin cutoff.
"""
import argparse,json,math
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from ns_db06_restart import D,P,up,root_up
from ns_db07_shells import Shells
from ns_db08_taylor import Taylor
from ns_db09_harmonic import exp_upper,moment_upper,exact_run,exact_controls

class ShellTaylor(Taylor):
    def shell_residual(self,cs,H,L):
        s=self.s
        for c in cs:s.check(c)
        packed=[self.pack(cs,i) for i in range(3)]
        products={(i,j):self.product(packed[i],packed[j]) for i in range(3) for j in range(i,3)}
        full=[[[int(x) for x in v.ravel()] for v in np.pad(c,s.pad)] for c in cs]
        zero=[[0]*self.block for _ in range(3)]
        norms=[]; shell_rows=[]
        for d in range(2*self.p+1):
            tensors={}
            for ij,(words,bound) in products.items():
                vals=[int(lo)+((int(hi)-(1<<63))<<64) for lo,hi in words[d]]
                assert max(map(abs,vals),default=0)<=bound
                tensors[ij]=vals
            curr=full[d] if d<=self.p else zero
            nxt=full[d+1] if d<self.p else zero
            total=0;modes=0; bands=[0]*(L+1)
            for ix,(k,a) in enumerate(zip(s.coords,s.full_k2)):
                if not a:
                    assert all(curr[i][ix]==nxt[i][ix]==0 for i in range(3))
                    continue
                n=[sum(k[j]*tensors[min(i,j),max(i,j)][ix] for j in range(3)) for i in range(3)]
                dp=sum(k[i]*n[i] for i in range(3))
                sq=0
                for i in range(3):
                    derivative=D*H*(d+1)*nxt[i][ix]
                    viscous=D*a*curr[i][ix]
                    num=a*(derivative+viscous)-a*n[i]+k[i]*dp
                    assert type(num) is int
                    sq+=num*num
                if sq:
                    modes+=1
                    total+=root_up(sq,D**4*a**3)
                    bands[min(L,math.isqrt(a-1))]+=root_up(sq,D**4*a**2)
            norms.append((F(total,P),modes));shell_rows.append([F(v,P) for v in bands])
        V=sum(s.norms(c,D,False) for c in cs)
        return V,norms,shell_rows

    def weights(self,cs):
        # Exact power to Bernstein degree p. Convex hull bounds each mode.
        p=self.p
        den=math.lcm(*(math.comb(p,j) for j in range(p+1)))
        b=[]
        for i in range(p+1):
            v=sum((den//math.comb(p,j))*math.comb(i,j)*cs[j] for j in range(i+1))
            # Bounds from self.s.check and p<=6 imply int64 arithmetic is safe.
            assert np.max(abs(v))<10**16
            b.append(v)
        w=[]
        for modes in zip(*(zip(*(c.ravel() for c in v)) for v in b)):
            sq=max(sum(int(z)**2 for z in vec) for vec in modes)
            w.append(root_up(sq,(den*D)**2))
        assert w==w[::-1] and w[len(w)//2]==0
        return w

def neg_moment(x,j,n=12):
    # Taylor theorem: for x>=0 the even partial sum of exp(-x(1-theta))
    # is an upper bound and the preceding odd partial sum a lower bound.
    # Integrate each term against theta**j, exactly.
    assert x>=0 and j>=0 and n%2==0 and n>=2
    t=s=F(1,j+1);lo=F(0)
    for m in range(1,n+1):
        t=-t*x/(j+m+1);s+=t
        if m==n-1:lo=s
    upper=min(F(1,j+1),s);lower=max(F(0),lo)
    if j==0:
        # (1-exp(-x))/x >= 1/(1+x), including x=0.
        lower=max(lower,1/(1+x))
    assert 0<=lower<=upper
    return lower,upper

def enclosure(y,q,f,R,h):
    assert y>=0 and f>=0 and all(r>=0 for r in R) and h>0
    a=h*q
    if a>=0:
        if a>=1:return None
        e=up(y*exp_upper(a)+h*(f*moment_upper(a,0)+sum(r*moment_upper(a,j) for j,r in enumerate(R))))
        return e,e
    x=-a
    lo,hi=neg_moment(x,0)
    slope=f+q*y
    base=y+h*slope*(hi if slope>=0 else lo)
    end=up(base+h*sum(r*neg_moment(x,j)[1] for j,r in enumerate(R)))
    peak=up(max(y,base)+h*sum(r/(j+1) for j,r in enumerate(R)))
    assert 0<=end<=peak and peak>=y
    return end,peak

def shell_step(sh,Y,C,tail,V,W,R,h):
    eps=F(1,10**9);U=[y+eps for y in Y]
    zero=[F(0)]*len(Y)
    for it in range(40):
        q,f=sh.comparison(U,C,tail,V,W,zero)
        pair=[enclosure(y,a,b,[r[i] for r in R],h) for i,(y,a,b) in enumerate(zip(Y,q,f))]
        if any(v is None for v in pair):return None
        end=[v[0] for v in pair];peak=[v[1] for v in pair]
        if all(v<c for v,c in zip(peak,U)):
            assert all(y<c and e<c for y,e,c in zip(Y,end,U))
            return end,U,q,f,it+1
        U=[c if v<c else up(v+max(eps,(v-y)/10)) for v,c,y in zip(peak,U,Y)]
        if sum(U)>100:return None
    return None

def controls(m,sh):
    exact_controls()
    m.control()
    s=m.s
    u=s.initial(F(1,10),"shear")
    z=np.zeros_like(u)
    V,R,RR=m.shell_residual([u]+[z]*m.p,64,sh.L)
    assert V==F(1,10) and RR[0][0]==F(1,10)
    assert all(v==0 for v in RR[0][1:]) and all(v==0 for rr in RR[1:] for v in rr)
    assert [F(w,P) for w in m.weights([u]+[z]*m.p)]==[F(w,P) for w in sh.weights(u,u,u)]
    v=s.initial(F(1,2),"cyclic")
    sh.direct_control(v)
    cs,end=m.candidate(v,32)
    v0,r0=m.residual(cs,32)
    vv,rr,bands=m.shell_residual(cs,32,sh.L)
    assert v0==vv and rr==r0
    assert enclosure(F(0),F(0),F(0),[F(1,100),F(1,50)],F(1,64))[0]==F(1,3200)
    # Exact constant solution and decreasing homogeneous solution.
    assert enclosure(F(1),-F(3),F(3),[F(0)],F(1,64))==(F(1),F(1))
    e,peak=enclosure(F(1),-F(3),F(0),[F(0)],F(1,64))
    assert e<1 and peak==1
    print("DB10_CONTROLS PASS",flush=True)

def shell_run(a):
    orders=sorted(set(map(int,a.orders.split(","))))
    assert all(2<=p<=6 for p in orders)
    methods={p:ShellTaylor(a.K,p) for p in orders}
    sh=Shells(a.K,a.L)
    controls(methods[orders[0]],sh)
    s=methods[orders[0]].s;b=s.initial(F(a.ratio),a.case)
    Y=[F(0)]*(a.L+1);t=F(0);T=F(a.T);H=a.H
    best=s.norms(b,D,True);status="STRICT_ENTRY" if best<2 else "BOUND_INCONCLUSIVE"
    trace=[];reject=0;reason="NOT_ENTERED"
    while t<T and status!="STRICT_ENTRY" and len(trace)<a.maxsteps:
        while t+F(1,H)>T:H*=2
        accepted=False
        for _ in range(6):
            h=F(1,H);options=[]
            for p,m in methods.items():
                try:
                    cs,end=m.candidate(b,H)
                    _,R,RR=m.shell_residual(cs,H,sh.L)
                    C,tail,V,W=sh.coeff(m.weights(cs))
                    result=shell_step(sh,Y,C,tail,V,W,RR,h)
                except ArithmeticError:continue
                if result is not None:
                    e,U,q,f,it=result
                    options.append((sh.error_xminus(e),p,end,result,R,RR,V))
            if not options:
                H*=2;reject+=1;continue
            err,p,end,result,R,RR,V=min(options,key=lambda x:(x[0],x[1]))
            e,U,q,f,it=result
            t+=h;ref=s.norms(end,D,True);total=ref+err
            row=dict(t=str(t),h=str(h),order=p,reference_Xminus=str(ref),error_Xminus=str(err),
                total_Xminus=str(total),old=[str(y) for y in Y],end=[str(y) for y in e],
                caps=[str(y) for y in U],rates=[str(y) for y in q],forcing=[str(y) for y in f],
                residual_shell_coeff=[[str(v) for v in r] for r in RR],residual_integral=str(h*sum(v/(j+1) for j,(v,_) in enumerate(R))),
                reference_Xzero=str(V),iterations=it)
            trace.append(row);b=end;Y=e;best=min(best,total);accepted=True
            if len(trace)%8==0 or total<2:
                print("DB10_STEP",json.dumps({k:row[k] for k in ("t","h","order","reference_Xminus","error_Xminus","total_Xminus","residual_integral","end")}),flush=True)
            if total<2:status="STRICT_ENTRY";reason="SMALL_DATA_THRESHOLD"
            if H>a.H and len(trace)%8==0:H//=2
            break
        if not accepted:reason="CAP_REJECTED";break
    if status=="STRICT_ENTRY":reason="SMALL_DATA_THRESHOLD"
    elif len(trace)>=a.maxsteps:reason="STEP_BUDGET"
    elif t>=T:reason="TIME_HORIZON"
    return dict(summary=dict(method="shell",case=a.case,ratio=a.ratio,K=a.K,L=a.L,orders=orders,H=a.H,
        status=status,reason=reason,time=str(t),best_upper=str(best),best_decimal=float(best),
        error_Xminus=str(sh.error_xminus(Y)),accepted=len(trace),rejected=reject,
        universal_regularity="UNKNOWN",registered_nhc_certificate=False),trace=trace)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--method",choices=("scalar","shell"),required=True)
    p.add_argument("--case",choices=("cyclic","shear"),default="cyclic")
    p.add_argument("--ratio",required=True);p.add_argument("--K",type=int,required=True)
    p.add_argument("--L",type=int,default=8);p.add_argument("--orders",default="5")
    p.add_argument("--H",type=int,default=64);p.add_argument("--T",default="3")
    p.add_argument("--maxsteps",type=int,default=384)
    p.add_argument("--out",type=Path,default=Path("ns_db10.json"));a=p.parse_args()
    assert 2<=a.K<=8 and 2<=a.L<=12 and a.H>=32 and a.H&(a.H-1)==0
    assert F(a.T)>0 and F(a.T).denominator==1
    result=shell_run(a) if a.method=="shell" else exact_run(a)
    result["summary"]["method"]=a.method
    a.out.write_text(json.dumps(result,indent=2,allow_nan=False))
    print("DB10_SUMMARY",json.dumps(result["summary"],allow_nan=False),flush=True)

if __name__=="__main__":main()
