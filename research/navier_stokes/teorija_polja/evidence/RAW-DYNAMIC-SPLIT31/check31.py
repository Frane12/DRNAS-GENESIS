"""SEGMENT31: local moving error radii and low/high error self-interaction.
Continuous SEGMENT30 reference, full residual. T^3 only; R^3 OPEN.
Independent frozen SEGMENT29 ledger, no dependence on pending SEGMENT30 output.
"""
from pathlib import Path
import sys,json,hashlib
from collections import Counter
HERE=Path(__file__).resolve().parent
P=HERE.parent
sys.path.insert(0,str(P/'RAW-RESTARTED-SEGMENT30'))
from check30 import F,up,rt,q2,dot,weight,initial,references,make_cells,threshold,neg
from check28 import C,advance,run_radius,lattice_certificate

def split_constants():
    # Normalized T^3, divergence-free; fixed cube cutoff max_i |k_i|<=N.
    # Cube symmetry gives sum |Pi_k xi|^2 w(k)=(2/3) sum w(k) for unit xi.
    # Low: ||e_L||inf <= sqrt(L2)*||grad e||2.
    # High: ||e_H||inf <= Hc*||Delta e||2.
    out=[]
    for N in (1,2,4,8,16,32,64,128):
        if N<=16:
            counts=Counter(i*i+j*j+k*k for i in range(-N,N+1)
               for j in range(-N,N+1) for k in range(-N,N+1) if i or j or k)
            L2=up(F(2,3)*sum(up(F(n,m)) for m,n in counts.items()))
        else:
            # shell count 24m^2+2; sum_{m>=1} m^-2 <= 2.
            L2=up(F(2,3)*(24*N+4))
        H2=up(F(2,3)*(F(24,N)+F(2,3*N**3)))
        out.append((N,L2,rt(H2)))
    assert all(out[i][2]>out[i+1][2] and out[i][1]<out[i+1][1] for i in range(len(out)-1))
    return out

SPLITS=split_constants()

def branches(R,nu,allow_split):
    # On a bootstrap prefix b<R:
    # nonlinear term <= Hc*R*D2^2 + sqrt(L2)*b^2*D2.
    # Young with mu>0 leaves eta_rem=nu-Hc*R-mu and
    # adds L2*R^2/(4mu) to the growth coefficient of b.
    out=[]
    eta=nu-C*R
    if eta>0:out.append((-eta,eta,0))
    if allow_split:
        for N,L2,Hc in SPLITS:
            eta=nu-Hc*R
            if eta<=0:continue
            for frac in (F(1,4),F(1,2),F(3,4)):
                mu=eta*frac;rem=eta-mu
                out.append((-rem+L2*R*R/(4*mu),rem,N))
    # Keep a few best norm-growth branches and pure branch.
    # Discarded branches are merely unused sufficient estimates.
    out.sort()
    keep=out[:3]
    pure=next((x for x in out if x[2]==0),None)
    if pure is not None and pure not in keep:keep.append(pure)
    return keep

def cell_candidate(B,R,z,nu,allow_split):
    dt,g,H,A=z['dt'],z['g'],z['H'],z['A']
    force=H*A+z['r1'];allbounds=[]
    for shift,rem,N in branches(R,nu,allow_split):
        theta=(2*g+shift)*dt
        if theta>4:continue
        end,local=advance(B,theta,force*dt)
        allbounds.append((end,local,N,'norm'))
        cap=min(R,local)
        # Square-energy alternative: reserve mu2 of remaining dissipation
        # for high-frequency L2 residual. Retain the rest via Poincare.
        for low,high in z['splits']:
            for mu2 in (rem/2,rem):
                theta2=(4*g+2*shift+mu2)*dt
                if theta2>4:continue
                src=2*(H*A+low)*cap+high*high/mu2
                y,loc=advance(B*B,theta2,src*dt)
                allbounds.append((rt(y),rt(loc),N,'square'))
    if not allbounds:return None
    local=min(x[1] for x in allbounds)
    if local>=R:return None
    end,_,N,route=min(allbounds,key=lambda x:x[0])
    return end,local,N,route

def choose_caps(B,z,nu):
    unit=nu/C
    approx=B+z['dt']*(z['H']*z['A']+z['r1'])
    # Candidate caps chosen deterministically using incoming bound and forcing.
    # The proof is the strict whole-cell inequality, not the cap heuristic.
    caps={up(unit*x) for x in (F(1,16),F(1,8),F(1,4),F(3,8),F(1,2),F(5,8),F(3,4),F(7,8),F(15,16),F(31,32),F(1),F(5,4),F(3,2),F(2),F(3),F(4),F(8))}
    caps.update(up(approx*x+unit/10**6) for x in (F(101,100),F(11,10),F(5,4),F(3,2),F(2),F(4)))
    return sorted(x for x in caps if x>B)

def dynamic(prm,data,old,Av,allow_split):
    geo,A,h,K,nu=prm
    B=F(0);peak=F(0);peakA=F(0);delta=[F(0),F(0)]
    trace=[];split_wins=above=0;cap_peak=F(0)
    for j,z in enumerate(data):
        prior=B;success=[];after=0
        for R in choose_caps(B,z,nu):
            q=cell_candidate(B,R,z,nu,allow_split)
            if q is not None:success.append((*q,R))
            if success:
                after+=1
                if after>=3:break
        if not success:
            return dict(certified=False,failed_cell=j,completed_cells=j,
                        incoming_E1=str(B),peak_E1=str(peak),split_wins=split_wins,
                        above_old_radius_cells=above,trace=trace)
        B,_,N,route,R=min(success,key=lambda x:x[0])
        local=min(x[1] for x in success)
        assert B<=R and local<R and prior<R and local>=prior
        cap_peak=max(cap_peak,R);peak=max(peak,local);peakA=max(peakA,z['A'])
        split_wins+=N>0;above+=local>=nu/C
        trace.append(dict(j=j,incoming=str(prior),end=str(B),local=str(local),cap=str(R),
                          split=N,route=route))
        for i,soft in enumerate((False,True)):
            BU,VU=z['amps'][i];CU=1 if soft else 4
            # Same weighted contrast bound as SEGMENT28.
            rho=F(1,16);c=1-rho
            EU=min(z['A'],rt(CU)*local/K)
            HA=min(rt(c)*EU,rt(max(c/4,rho*CU))*local/K)
            dd=min(c*(BU*EU+EU*EU/2),VU*HA+HA*HA/2)
            delta[i]=max(delta[i],dd)
    ss=[up(Av[i]+2*delta[i]/F(old[i]['B0'])) for i in range(2)]
    return dict(certified=True,E0=str(peakA),E1=str(peak),terminal_E1=str(B),
                cap_peak=str(cap_peak),S=list(map(str,ss)),passed=[x<threshold for x in ss],
                split_wins=split_wins,above_old_radius_cells=above,trace=trace)

def donor(prm):
    geo,A,h,K,nu=prm
    a=initial(geo,A,h,K)
    out=[]
    for s in (False,True):
        b=sum(weight(q,K,s)[0]*dot(v,v)/2 for (_,q),v in a.items())
        assert b>0
        out.append(dict(B0=str(b)))
    return out

def key(r):return(r['geo'],F(r['A']),F(r['h']),r['K'],F(r['nu']))

def controls():
    assert advance(F(1,10),F(0),F(1,20))==(F(3,20),F(3,20))
    nu=F(1,50)
    # A radius larger than nu/C is forbidden for the pure bound but
    # admits a split inequality. This checks availability, not stability.
    R=F(5,4)*nu/C
    assert not branches(R,nu,False) and branches(R,nu,True)
    # Verify a rational form of Young's inequality on representative values.
    for b,D2,mu,L in ((F(1,10),F(3,2),F(1,50),F(7,3)),
                      (F(1,4),F(1,2),F(1,100),F(2))):
        assert L*b*b*D2<=mu*D2*D2+L*L*b**4/(4*mu)
    print('Local comparison and split-bound controls passed.',flush=True)

def main():
    controls();lat=lattice_certificate()
    p=P/'RAW-PICARD2-SEGMENT29'/'results29.json'
    assert hashlib.sha256(p.read_bytes()).hexdigest()=='e2481bed68fc80f9a8532dd71265fc5415f967ff82ab4c797d32330fea90014f'
    base=json.loads(p.read_text())['rows']
    assert len(base)==48 and sum(r['boot'] for r in base)==42 and sum(r['passed'][0] for r in base)==40
    out=[];ledger=[]
    for bb in base:
        prm=key(bb);geo,A,h,K,nu=prm;r=dict(bb)
        if bb['boot'] and all(bb['passed']):
            out.append(r);continue
        oo=donor(prm);support={q for _,q in references(prm)[1]}
        certs=[];attempts=[]
        for M in (64,128):
            data,act,pos,omitted,nm=make_cells(prm,M,support)
            Av=[up(act[i]/F(oo[i]['B0'])) for i in range(2)]
            dg=dict(M=M,reference_modes=len(support),full_residual_modes=nm,
                    Av=list(map(str,Av)),positive_cells=pos,
                    I1=str(up(sum(z['dt']*z['r1'] for z in data))))
            print('reference',tuple(map(str,prm)),dg,flush=True)
            # Matched controls on exactly the same reference.
            static=[]
            for ratio in (F(1,2),F(2,3),F(3,4),F(7,8),F(15,16),F(31,32)):
                tr=run_radius(prm,data,ratio*nu/C,oo,Av)
                static.append(tr)
            pure=dynamic(prm,data,oo,Av,False)
            split=dynamic(prm,data,oo,Av,True)
            for tag,z in [('static',x) for x in static]+[('moving-pure',pure),('moving-split',split)]:
                if z['certified']:certs.append((tag,z))
            attempts.append(dict(reference=dg,static=static,moving_pure=pure,moving_split=split))
            print('comparison',dict(M=M,static_boot=any(t['certified'] for t in static),
              static_pass=[any(t['certified'] and t['passed'][i] for t in static) for i in range(2)],
              pure={k:v for k,v in pure.items() if k!='trace'},
              split={k:v for k,v in split.items() if k!='trace'}),flush=True)
            if any(all(t['passed']) for _,t in certs):break
            pairs=sorted((q for q in omitted if q>neg(q) and omitted[q]>0),
                         key=lambda q:(-omitted[q],q))[:16]
            for q in pairs:support.add(q);support.add(neg(q))
        if certs:
            r['boot']=True
            r['passed']=[bb['passed'][i] or any(t['passed'][i] for _,t in certs) for i in range(2)]
            r['new_best_E1']=str(min(F(t['E1']) for _,t in certs))
            r['new_best_S']=[str(min(F(t['S'][i]) for _,t in certs)) for i in range(2)]
        r['dynamic_boot']=any(tag.startswith('moving') for tag,_ in certs)
        r['dynamic_pass']=[any(tag.startswith('moving') and t['passed'][i] for tag,t in certs) for i in range(2)]
        r['static_same_ref_boot']=any(tag=='static' for tag,_ in certs)
        r['static_same_ref_pass']=[any(tag=='static' and t['passed'][i] for tag,t in certs) for i in range(2)]
        out.append(r);ledger.append(dict(params=list(map(str,prm)),attempts=attempts))
        print('target',r,flush=True)
    assert len(out)==48 and len(ledger)==8
    assert all(not a['boot'] or b['boot'] for a,b in zip(base,out))
    assert all(not a['passed'][i] or b['passed'][i] for a,b in zip(base,out) for i in range(2))
    stats=dict(parameters=48,targeted=len(ledger),old_boot=42,boot=sum(x['boot'] for x in out),
               old_pass=[40,40],passed=[sum(x['passed'][i] for x in out) for i in range(2)],
               dynamic_boot=sum(x.get('dynamic_boot',False) for x in out),
               static_same_ref_boot=sum(x.get('static_same_ref_boot',False) for x in out),
               dynamic_pass=[sum(x.get('dynamic_pass',[False,False])[i] for x in out) for i in range(2)],
               static_same_ref_pass=[sum(x.get('static_same_ref_pass',[False,False])[i] for x in out) for i in range(2)])
    print('summary',stats,flush=True)
    r=dict(scope='T3 finite windows, R3 OPEN',lattice=lat,
           split_constants=[dict(N=N,L2=str(l),Hc=str(h)) for N,l,h in SPLITS],
           stats=stats,rows=out,ledger=ledger)
    p=HERE/'results31.json';p.write_text(json.dumps(r,indent=2)+'\n')
    print('sha256',hashlib.sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
