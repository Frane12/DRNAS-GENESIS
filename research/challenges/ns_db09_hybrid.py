#!/usr/bin/env python3
"""DB09: rigorous Taylor residual + relative L2 energy + Fourier shell tail.
All candidate FFTs are untrusted; bounds use exact integer/Fraction arithmetic.
"""
import argparse,json,math
from fractions import Fraction as F
from pathlib import Path
from ns_db06_restart import D,P,up,root_up
from ns_db07_shells import Shells,band
from ns_db08_taylor import Taylor

EPS=F(1,P)
def sqrtup(a):
    a=F(a);return F(root_up(a.numerator,a.denominator),P)

def bound_interval(y,q,f,R,h):
    """For y'<=q*y+f+sum R_n theta^n, nonnegative y,f,R."""
    assert y>=0 and f>=0 and all(r>=0 for r in R) and h>0
    I=h*sum(r/(n+1) for n,r in enumerate(R))
    if q>=0:
        if h*q>=1:return None
        U=up((y+h*f+I)/(1-h*q))
        return U,U
    d=-q
    sup=up(min(y+h*f+I,max(y,(f+sum(R))/d)))
    end=up(y/(1+d*h)+min(h,1/d)*f+sum(min(h/(n+1),1/d)*r for n,r in enumerate(R)))
    return sup,min(sup,end)

def bernstein(cs,K):
    """Exact power-to-Bernstein conversion. Bound |v_k| and strain."""
    p=len(cs)-1;L=math.lcm(*(math.comb(p,j) for j in range(p+1)))
    scale=D*L
    coeff=[[L*math.comb(i,j)//math.comb(p,j) for j in range(i+1)] for i in range(p+1)]
    assert all(F(coeff[i][j],L)==F(math.comb(i,j),math.comb(p,j)) for i in range(p+1) for j in range(i+1))
    fields=[tuple(tuple(map(int,c.ravel())) for c in x) for x in cs]
    weights=[];x1=0;strain=[[0]*3 for _ in range(3)]
    for ix,k in enumerate((i,j,l) for i in range(-K,K+1) for j in range(-K,K+1) for l in range(-K,K+1)):
        a=sum(x*x for x in k)
        controls=[tuple(sum(coeff[i][j]*fields[j][c][ix] for j in range(i+1)) for c in range(3)) for i in range(p+1)]
        if not a:assert not any(any(v) for v in controls)
        sq=max(sum(x*x for x in v) for v in controls)
        weights.append(root_up(sq,scale*scale))
        x1+=root_up(a*sq,scale*scale)
        for i in range(3):
            for j in range(3):
                strain[i][j]+=max(abs(k[i]*v[j]+k[j]*v[i]) for v in controls)
    assert weights==weights[::-1] and weights[len(weights)//2]==0
    S=min(F(x1,2*P),max(F(sum(row),2*scale) for row in strain))
    return weights,S

class Ledger:
    def __init__(self,K,L,mode):
        self.sh=Shells(K,L);self.L=L;self.mode=mode
        N=[0]*L;W=[0]*L;weighted=F(0)
        for i in range(-L,L+1):
            for j in range(-L,L+1):
                for k in range(-L,L+1):
                    a=i*i+j*j+k*k
                    if 0<a<=L*L:
                        b=band(a,L);N[b]+=1;W[b]+=a*a;weighted+=F(1,a)
        self.N=N;self.counts=[sqrtup(x) for x in N]
        self.count_all=sqrtup(sum(N));self.weight_all=sqrtup(sum(W));self.inv_all=sqrtup(weighted)
        self.pair_rows=[sum(F(i+j+2,2)*self.counts[i]*self.counts[j] for j in range(L) if i+j+2>L) for i in range(L)]
        assert all(n>0 for n in N)
    def tail_params(self,U,T,V,W,energy,cap):
        L=self.L
        lowV=min(sum(U),self.count_all*energy)
        lowW=min(sum((i+1)**2*y for i,y in enumerate(U)),self.weight_all*energy)
        A=V+lowV+cap;B=W+lowW
        q=(L*A-L*L if A<=2*L else A*A/4)+B/(2*L)
        lin=min(sum(c*y for c,y in zip(T,U)),sqrtup(sum(n*c*c for n,c in zip(self.N,T)))*energy)
        quad=min(sum(F(i+j+2,2)*U[i]*U[j] for i,j in self.sh.tail_pairs),max(self.pair_rows)*energy*energy)
        return q,lin+quad
    def tail(self,old,U,T,V,W,energy,R,h,known=None):
        # If known is provided it is an already valid cap, not a new assumption.
        cap=up(old+max(EPS,old/100))
        if known is not None:cap=min(cap,known)
        for _ in range(40):
            q,f=self.tail_params(U,T,V,W,energy,cap)
            v=bound_interval(old,q,f,R,h)
            if v is None:return None
            sup,end=v
            if sup<cap:return cap,end,q,f
            need=up(sup+max(EPS,(sup-old)/10))
            if known is not None:
                if need>=known:
                    q,f=self.tail_params(U,T,V,W,energy,known)
                    v=bound_interval(old,q,f,R,h)
                    if v is None:return None
                    return known,min(known,v[1]),q,f
            if need<=cap:need=cap+EPS
            cap=need
            if cap>20:return None
        return None
    def low_update(self,Y,U,tailcap,C,R,h,Ecap,Eend):
        L=self.L;caps=list(U)+[tailcap]
        new=[];ends=[]
        for k in range(L):
            q=-F(self.sh.lam[k])+(k+1)*C[k][k]
            linear=sum(C[k][j]*caps[j] for j in range(L+1) if j!=k)
            quad=sum(caps[i]*caps[j] for i,j in self.sh.eligible[k])/2
            val=bound_interval(Y[k],q,(k+1)*(linear+quad),R[k],h)
            safe_sup=min(U[k],self.counts[k]*Ecap)
            safe_end=min(safe_sup,self.counts[k]*Eend)
            if val is not None:
                safe_sup=min(safe_sup,val[0]);safe_end=min(safe_end,val[1])
            new.append(safe_sup);ends.append(safe_end)
        return new,ends
    def advance(self,E,Y,weights,S,Rrows,Renergy,h):
        L=self.L;R=list(zip(*Rrows))
        energy=bound_interval(E,S-1,F(0),Renergy,h)
        if energy is None:return None
        Ecap,Eend=energy
        if Ecap>2:return None
        # These low caps are unconditional within the local smooth interval.
        U=[c*Ecap for c in self.counts]
        C,T,V,W=self.sh.coeff(weights)
        result=self.tail(Y[-1],U,T,V,W,Ecap,R[-1],h)
        if result is None:return None
        tailcap,tailend,q,f=result
        lowend=[c*Eend for c in self.counts]
        if self.mode=='hybrid':
            # Tighten only using bounds already established on the whole slab.
            # Thus no circular shrink of a trial cap can be accepted.
            for _ in range(2):
                U,lowend=self.low_update(Y,U,tailcap,C,R,h,Ecap,Eend)
                result=self.tail(Y[-1],U,T,V,W,Ecap,R[-1],h,known=tailcap)
                if result is None:return None
                tailcap,newend,q,f=result;tailend=min(tailend,newend)
            U,lowend=self.low_update(Y,U,tailcap,C,R,h,Ecap,Eend)
        yout=lowend+[tailend]
        lowminus=min(self.inv_all*Eend,sum(y/r for y,r in zip(lowend,self.sh.rmin[:-1])))
        err=up(lowminus+tailend/L)
        assert tailend<=tailcap and all(y>=0 for y in yout)
        return Eend,yout,err,dict(Ecap=str(Ecap),Eend=str(Eend),strain=str(S),tailcap=str(tailcap),tailend=str(tailend),tail_rate=str(q),tail_forcing=str(f),low_caps=[str(y) for y in U],low_end=[str(y) for y in lowend])
    def control(self):
        # Closed-form checks: zero source, zero rate, pure decay, growth.
        assert bound_interval(F(1),F(0),F(0),[F(0),F(2)],F(1,2))==(F(3,2),F(3,2))
        u,e=bound_interval(F(1),-F(1),F(0),[F(0)],F(1,2))
        assert u==1 and e>=F(2,3) and e<F(1)
        assert bound_interval(F(1),F(1),F(0),[F(0)],F(1,2))==(F(2),F(2))
        assert self.inv_all>0 and self.N[0]==6

def run(a):
    s=Taylor(a.K,a.order);s.control()
    led=Ledger(a.K,a.L,a.mode);led.control()
    test=s.s.initial(F(1,2),'cyclic');zero=[test*0 for _ in range(a.order)]
    weights,S=bernstein([test]+zero,a.K)
    assert S==F(1,2) and sum(weights)==3*P//2
    led.sh.direct_control(test)
    # Exact L2 residual check on a constant shear.
    shear=s.s.initial(F(1,10),'shear')
    _,_,R,R2=s.residual([shear]+zero,64,shell_cut=a.L)
    assert R[0][0]==F(1,10) and sum(R[0][1:])==0
    assert R2[0]==sqrtup(F(1,200)) and all(x==0 for x in R2[1:])
    print('NS_DB09_CONTROL exact Taylor, shell, strain, L2 residual and integral comparison: PASS',flush=True)
    b=s.s.initial(F(a.ratio),a.case);E=F(0);Y=[F(0)]*(a.L+1);t=F(0);T=F(a.T)
    best=s.s.norms(b,D,True);status='STRICT_ENTRY' if best<2 else 'BOUND_INCONCLUSIVE'
    H=a.H;trace=[];reject=0;reason='INITIAL_ENTRY' if status=='STRICT_ENTRY' else 'HORIZON_OR_STEP_LIMIT'
    while t<T and status!='STRICT_ENTRY' and len(trace)<a.maxsteps:
        while t+F(1,H)>T:H*=2
        accepted=False
        for _ in range(6):
            h=F(1,H)
            try:
                cs,end=s.candidate(b,H)
                _,rows,R,R2=s.residual(cs,H,shell_cut=a.L)
                weights,S=bernstein(cs,a.K)
                val=led.advance(E,Y,weights,S,R,R2,h)
            except ArithmeticError:
                val=None
            if val is None:
                H*=2;reject+=1;continue
            E2,Y2,err,meta=val;t+=h;x=s.s.norms(end,D,True)+err
            row=dict(t=str(t),h=str(h),old_energy=str(E),old_shells=[str(y) for y in Y],
                new_energy=str(E2),new_shells=[str(y) for y in Y2],error_Xminus=str(err),
                total_Xminus=str(x),residual_Xminus_integral=str(h*sum(v/(i+1) for i,(v,n) in enumerate(rows))),
                residual_L2_integral=str(h*sum(v/(i+1) for i,v in enumerate(R2))),**meta)
            trace.append(row);E=E2;Y=Y2;b=end;best=min(best,x);accepted=True
            if len(trace)%8==0 or x<2:print('NS_DB09_STEP',json.dumps(row),flush=True)
            if x<2:status='STRICT_ENTRY';reason='STRICT_WIENER_ENTRY'
            if H>a.H and len(trace)%8==0:H//=2
            break
        if not accepted:reason='SLAB_CAP_INCONCLUSIVE';break
    return dict(case=a.case,ratio=a.ratio,K=a.K,L=a.L,order=a.order,H=a.H,mode=a.mode,status=status,reason=reason,time=str(t),best_upper=str(best),best_decimal=float(best),energy_error=str(E),tail_error=str(Y[-1]),rejected=reject,accepted=len(trace),trace=trace,universal_regularity='UNKNOWN',registered_nhc_certificate=False)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--case',choices=('shear','cyclic'),default='cyclic');p.add_argument('--ratio',required=True)
    p.add_argument('--K',type=int,required=True);p.add_argument('--L',type=int,required=True)
    p.add_argument('--order',type=int,required=True);p.add_argument('--H',type=int,required=True)
    p.add_argument('--mode',choices=('hybrid','energy-tail'),default='hybrid')
    p.add_argument('--T',default='3');p.add_argument('--maxsteps',type=int,default=512)
    p.add_argument('--out',type=Path,default=Path('ns_db09.json'));a=p.parse_args()
    assert 2<=a.K<=8 and 2<=a.L<=12 and 2<=a.order<=5 and a.H>=32 and a.H&(a.H-1)==0 and F(a.T).denominator==1
    r=run(a);a.out.write_text(json.dumps(r,indent=2));print('NS_DB09_SUMMARY',json.dumps({k:v for k,v in r.items() if k!='trace'}),flush=True)
