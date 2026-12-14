"""SEGMENT28: dissipative error propagation and divergence-free lattice bound.
Reproduce SEGMENT27; retest its unresolved fixed-panel cases on T^3.
A failed bootstrap is not a singularity. No R^3 inference.
"""
from pathlib import Path
import sys, json, hashlib
from collections import Counter
HERE=Path(__file__).resolve().parent
P=HERE.parent
sys.path.insert(0,str(P/'RAW-SIGNED-SEGMENT27'))
from check27 import (F, up, rt, expup, q2, weight, initial, conv, picard, mul, verify, coeffnorms, sigint, c, rho, threshold, product, group_modes, modal_boxes, key)
from check26 import exint

C=F(7,2)
def lattice_certificate():
    # Normalized T^3, mean zero. For any unit vector x:
    # sum |Pi_q x|^2 / |q|^4 = (2/3) sum |q|^-4 by cube symmetry.
    # Sup norm via Cauchy-Schwarz <= C ||Delta e||_2.
    N=8
    counts=Counter(i*i+j*j+k*k for i in range(-N,N+1)
                   for j in range(-N,N+1) for k in range(-N,N+1)
                   if i or j or k)
    partial=sum(up(F(n,q*q)) for q,n in counts.items())
    # max-coordinate shell m has 24m^2+2 points, |q|>=m.
    tail=F(24,N)+F(2,3*N**3)
    U=up(F(2,3)*(partial+tail))
    assert U<C*C
    return dict(N=N,partial=str(partial),tail=str(tail),C2_upper=str(U),C=str(C))

def sexp(x):
    return expup(x) if x>=0 else exint(-x)[1]

def advance(y,theta,forcing):
    # Constant-coefficient scalar comparison on a cell of normalized length 1.
    # Convexity yields integral_0^1 exp(theta*s) ds <= (1+exp(theta))/2
    # for EITHER sign. Exact comparison trajectory is monotone on the cell.
    assert y>=0 and forcing>=0
    E=sexp(theta)
    end=up(y*E+forcing*(1+E)/2)
    return end,max(y,end)

def cells(prm,M):
    geo,A,h,K,nu=prm;T=1/(nu*K*K)
    a=initial(geo,A,h,K);n=conv(a,a);b=picard(a,n)
    v={**a,**b};assert len(v)==len(a)+len(b)
    f={key:mul(-1,x) for key,x in conv(v,v).items() if key[0][1]};verify(f)
    fm,vm=group_modes(f),group_modes(v)
    cs=[coeffnorms(f,0),coeffnorms(f,1),coeffnorms(v,1,True),coeffnorms(v,2,True)]
    sigs=set().union(*(set(x) for x in cs))
    out=[]
    e0=F(0)
    for j in range(M):
        l,r=T*j/M,T*(j+1)/M;dt=r-l
        iv={s:sigint(s,nu,l,r) for s in sigs}
        fa,va=modal_boxes(fm,iv),modal_boxes(vm,iv)
        bx=[rt(sum(x*x for x in fa.values())),
            rt(sum(q2(q)*x*x for q,x in fa.items())),
            sum(rt(q2(q))*x for q,x in va.items()),
            sum(q2(q)*x for q,x in va.items())]
        r0,r1,g,H=[up(min(x,sum(y*iv[s][1] for s,y in co.items()))) for x,co in zip(bx,cs)]
        # 1/2 d||e||^2/dt + nu||grad e||^2 <= g||e||^2 + r0||e||.
        # Poincare on mean-zero normalized torus gives a' <= (g-nu)a+r0.
        e0,Acell=advance(e0,(g-nu)*dt,r0*dt)
        # Split f into low-H1 forcing and high-L2 forcing. Include all-high.
        splits=[]
        for cutoff in (0,K*K,4*K*K):
            low=rt(sum(q2(q)*x*x for q,x in fa.items() if q2(q)<=cutoff))
            high=rt(sum(x*x for q,x in fa.items() if q2(q)>cutoff))
            splits.append((low,high))
        amps=[]
        for soft in (False,True):
            BU=rt(sum(weight(q,K,soft)[0]*x*x for q,x in va.items()))
            VU=rt(sum(abs(weight(q,K,soft)[1])*x*x for q,x in va.items()))
            amps.append((BU,VU))
        out.append(dict(dt=dt,r0=r0,r1=r1,g=g,H=H,A=Acell,splits=splits,amps=amps))
    return out

def run_radius(prm,data,R,old,Av):
    geo,A,h,K,nu=prm
    eta=nu-C*R;assert eta>0
    B=F(0); peak=F(0); peakA=F(0);delta=[F(0),F(0)]
    wins=0
    for j,z in enumerate(data):
        dt,g,H,Acell=z['dt'],z['g'],z['H'],z['A']
        peakA=max(peakA,Acell)
        # On b<R, self-interaction <= C*b*||Delta e||^2.
        # b' <= (2g-eta)b + H*a + ||grad f||.
        end,local=advance(B,(2*g-eta)*dt,(H*Acell+z['r1'])*dt)
        candidates=[(end,local,'norm')]
        # Square-energy alternative:
        # (b^2)' <= (4g-2eta+mu)b^2
        #       +2(H*a+r1_low)*b + r0_high^2/mu.
        # Use b<=R on bootstrap prefix and the independent norm cell bound.
        cap=min(R,local)
        for low,high in z['splits']:
            for mu in (eta/2,eta):
                src=2*(H*Acell+low)*cap+high*high/mu
                sq,sqloc=advance(B*B,(4*g-2*eta+mu)*dt,src*dt)
                candidates.append((rt(sq),rt(sqloc),'square'))
        best=min(candidates,key=lambda x:x[0])
        B=best[0]; local=min(x[1] for x in candidates)
        wins+=best[2]=='square'
        peak=max(peak,local)
        # Must hold for the WHOLE cell, not merely its right endpoint.
        if local>=R:
            return dict(certified=False,failed_cell=j,ratio=str(local/R),R=str(R),square_wins=wins)
        for i,soft in enumerate((False,True)):
            BU,VU=z['amps'][i];CU=1 if soft else 4
            EU=min(Acell,rt(CU)*local/K)
            HA=min(rt(c)*EU,rt(max(c/4,rho*CU))*local/K)
            dd=min(c*(BU*EU+EU*EU/2),VU*HA+HA*HA/2)
            delta[i]=max(delta[i],dd)
    assert peak<R
    ss=[up(Av[i]+2*delta[i]/F(old[i]['B0'])) for i in range(2)]
    return dict(certified=True,R=str(R),eta=str(eta),E0=str(peakA),E1=str(peak),
                terminal_E1=str(B),S=[str(x) for x in ss],passed=[x<threshold for x in ss],
                square_wins=wins)

def main():
    lat=lattice_certificate();print('lattice',lat,flush=True)
    p=P/'RAW-SIGNED-SEGMENT27'/'results27.json'
    assert hashlib.sha256(p.read_bytes()).hexdigest()=='73432e3bd17e61079371bc0bb358d583e21206011768e6a2fb918d596fdd8cae'
    q=P/'RAW-NONRESONANT-WINDOW25'/'results25.json'
    assert hashlib.sha256(q.read_bytes()).hexdigest()=='26ce6f827f410d6750b9df0fc3a80e9fe09ec51376aaacba911bdfacb03c20c9'
    base={key(r):r for r in json.loads(p.read_text())['rows']}
    old={key(r):r for r in json.loads(q.read_text())['rows'] if r['method']=='picard'}
    params=list(product((1,2,3),(F(1,100),F(1,10)),(F(1,1000),F(1,20)),(4,8),(F(1,50),F(2,25))))
    results=[];ledger=[]
    for prm in params:
        bb=[base[(*prm,s)] for s in (False,True)]
        oo=[old[(*prm,s)] for s in (False,True)]
        assert bb[0]['boot']==bb[1]['boot']
        assert all(F(x['Av'])==0 for x in bb)
        result=dict(geo=prm[0],A=str(prm[1]),h=str(prm[2]),K=prm[3],nu=str(prm[4]),
                    old_boot=bb[0]['boot'],old_pass=[x['passed'] for x in bb],
                    boot=bb[0]['boot'],passed=[x['passed'] for x in bb],inherited=bb[0]['boot'])
        if result['old_boot'] and all(result['old_pass']):
            results.append(result);continue
        # The old failed-bootstrap error bounds are NOT used in this new tube.
        # Only the independent signed reference action is inherited.
        certs=[];attempts=[]
        for M in (64,128):
            data=cells(prm,M)
            for ratio in (F(1,2),F(2,3),F(3,4),F(7,8),F(15,16),F(31,32)):
                R=ratio*prm[4]/C
                tr=run_radius(prm,data,R,oo,[F(x['Av']) for x in bb])
                tr['M']=M;attempts.append(tr)
                if tr['certified']:certs.append(tr)
            if any(all(t['passed']) for t in certs):break
        if certs:
            result['boot']=True
            for i in range(2):
                result['passed'][i]=result['passed'][i] or any(t['passed'][i] for t in certs)
            result['best_E1']=str(min(F(t['E1']) for t in certs))
            result['best_S']=[str(min(F(t['S'][i]) for t in certs)) for i in range(2)]
        result['attempts']=len(attempts)
        ledger.append(dict(params=[str(x) for x in prm],attempts=attempts))
        results.append(result)
        print('target',result,flush=True)
    assert len(results)==48
    assert all(not x['old_boot'] or x['boot'] for x in results)
    assert all(not x['old_pass'][i] or x['passed'][i] for x in results for i in range(2))
    stats=dict(parameters=48,old_boot=sum(x['old_boot'] for x in results),boot=sum(x['boot'] for x in results),
               old_pass=[sum(x['old_pass'][i] for x in results) for i in range(2)],
               passed=[sum(x['passed'][i] for x in results) for i in range(2)],
               targeted=len(ledger),attempts=sum(len(x['attempts']) for x in ledger))
    print('summary',stats,flush=True)
    out=dict(scope='T3 finite windows, R3 OPEN',lattice=lat,stats=stats,rows=results,ledger=ledger)
    p=HERE/'results28.json';p.write_text(json.dumps(out,indent=2)+'\n')
    print('sha256',hashlib.sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
