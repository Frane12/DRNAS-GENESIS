"""Physical-lag memories and admissible storage replay; requires no solver."""
import argparse,csv,json
from pathlib import Path
from fractions import Fraction as F

def load(p):
    with p.open() as f:return [{k:float(v) for k,v in r.items() if v not in ('',None)} for r in csv.DictReader(f)]

def integ(t,v):
    a=[0.]
    for x,y,p,q in zip(t,t[1:],v,v[1:]):
        if not y>x:raise ValueError('nonincreasing sample time')
        a.append(a[-1]+(y-x)*(p+q)/2)
    return a

def primitive(t,v):
    # ∫(t_i−s)v(s)ds, analytically integrating each linear source.
    a=[0.];b=[0.]
    for l,r,x,y in zip(t,t[1:],v,v[1:]):
        h=r-l
        b.append(b[-1]+h*a[-1]+h*h*(2*x+y)/6)
        a.append(a[-1]+h*(x+y)/2)
    return b,a

def delays(t,v):
    b,a=t[-1],t[0]
    dat=[]
    for l,r,x,y in zip(t,t[1:],v,v[1:]):
        h=r-l
        w=(b-r)*h*(x+y)/2+h*h*(2*x+y)/6
        dat.append((b-r,b-l,w))
    total=sum(x[2] for x in dat)
    if total<=0:return None
    def quantile(p):
        c=0.
        for lo,hi,w in reversed(dat):
            if w and c+w>=total*p:return [lo,hi]
            c+=w
        return [0.,b-a]
    return dict(bin_bracket_ages_t={str(p):quantile(p) for p in (.1,.5,.9)},total_weight=total)

def intervals(t,q,p,source):
    out=[]
    for i,(l,r) in enumerate(zip(q,q[1:])):
        cuts=[0.,-l/(r-l),1.] if l*r<0 else [0.,1.]
        for a,b in zip(cuts,cuts[1:]):
            dt=t[i+1]-t[i]
            on=l+(r-l)*(a+b)/2>0
            tm0=t[i]+a*dt;tm1=t[i]+b*dt
            p0=p[i]+a*(p[i+1]-p[i]);p1=p[i]+b*(p[i+1]-p[i])
            s=dt*(b-a)*(source[i]+(a+b)*(source[i+1]-source[i])/2)
            if out and out[-1]['active']==on:
                z=out[-1];z['t1']=tm1;z['P1']=p1;z['input']+=s
                z['debit_change']=p1-z['P0']
            else:out.append(dict(active=on,t0=tm0,t1=tm1,P0=p0,P1=p1,input=s,debit_change=p1-p0))
    return out

def exact(path,out):
    old=json.loads(path.read_text())['rows']; assert len(old)==13
    rows=[]
    for r in old:
        rate=F(r['rate']); stock=F(r['X'])
        subtract=rate-stock;add=rate+stock
        assert stock>0 and rate>0 and subtract>0
        rows.append(dict(index=r['index'],zero_memory=str(rate),physical_preload_plus=str(add),
                         physical_preload_clipped_minus=str(subtract)))
    (out/'memory-exact.json').write_text(json.dumps(dict(scope='ARCHIVED_13_EXACT_PERIODIC_JETS',rows=rows,
        statement='All 13 remain strictly positive for zero memory and both signs of physical preload. Not a statement about later dissipation.'),indent=2)+'\n')
    print('MEMORY07 exact 13/13 positive for all three initializations')

def replay(moment,coupled,causal,out):
    m=load(moment/'moments.csv'); c=load(coupled/'coupled.csv'); h=load(causal/'causal.csv')
    prior=json.loads((moment/'moment-summary.json').read_text())
    assert len(m)==len(c)==len(h)==prior['spec']['steps']+1
    nu=float(F(prior['spec']['nu']))
    t=[r['t'] for r in m]; z=[r['Z'] for r in m];q=[r['Q'] for r in m]
    for a,b,d in zip(m,c,h):
        assert max(abs(a['t']-b['t']),abs(a['t']-d['t']),abs(a['tau']-b['tau']),abs(a['Q']-b['Q']))<1e-8
    n2=[r['N2'] for r in m];M3=[r['M3'] for r in m];M2=[r['M2'] for r in m]
    npos=[max(a,0.) for a in n2];nneg=[min(a,0.) for a in n2]
    xp,rp=primitive(t,npos);xn,_=primitive(t,nneg);yp,_=primitive(t,M3)
    im=integ(t,M2);ns=integ(t,[r['N1'] for r in m])
    rows=[]
    for i,(a,b,d) in enumerate(zip(m,c,h)):
        Z=z[i];Q=q[i];L=b['L'];X=b['X'];G=b['G']; R=nu**2*rp[i]/Z**3;P=2*nu**2*xp[i]/Z**2
        residual=2*nu**2*((t[i]-t[0])*M2[0]+xp[i]+xn[i]-2*nu*yp[i]-im[i])/Z**2
        paired=-2*nu**2*im[i]/Z**2
        direct=(nu*m[0]['M1']+nu*ns[i])/Z**2
        Ltau=b['Ltau'];Ptau=2*R-2*Q*P
        preP=2*nu**2*M2[0]*(t[i]-t[0])/Z**2
        preR=nu**2*M2[0]/Z**3
        base=(G/2 if Q>0 or (Q==0 and G>0) else 0.)
        gate=(Ltau-Ptau) if L>P else (max(0.,Ltau-Ptau) if L==P else 0.)
        zrow=dict(t=t[i],tau=a['tau'],Q=Q,L=L,X=X,R=R,P=P,P_with_stock=P+preP,R_with_stock=R+preR,
                  P_tau=Ptau,preload_memory_derivative=2*preR-2*Q*preP,
                  physical_lag_Tminus=2*nu**2*xn[i]/Z**2,physical_lag_M3=4*nu**3*yp[i]/Z**2,
                  paired_raw_M2_loss=paired,paired_ibp_residual=residual,L_direct_plus_loss_residual=direct+paired-L,
                  causal06_P_difference=P+d['L_delayed_T_pos'],clipped_storage=(max(Q,0.)+max(0.,L-P))/2,
                  clipped_rate=base+gate/2, saturated=int(P>=L),M3_tail_fraction=a['M3_tail_fraction'],
                  N2_tail_abs_fraction=a['N2_tail_abs_fraction'])
        rows.append(zrow)
    P=[r['P'] for r in rows]
    seg=intervals(t,q,P,npos)
    sat_tick=next((r['t'] for r in rows if r['saturated']),None)
    rat=dict(scope='ARCHIVED_PERIODIC_FIXED_TRAJECTORY',quality=prior,sample_count=len(rows),
        delays_positive_N2=delays(t,npos),delays_M3=delays(t,M3),phases=seg,
        first_sample_saturation=sat_tick,saturated_sample_fraction=sum(r['saturated'] for r in rows)/len(rows),
        terminal=rows[-1],max_paired_ibp_defect=max(abs(r['paired_ibp_residual']) for r in rows),
        max_L_direct_defect=max(abs(r['L_direct_plus_loss_residual']) for r in rows),
        max_cross_clock_memory_defect=max(abs(r['causal06_P_difference']) for r in rows))
    with (out/'memory.csv').open('w',newline='') as fp:
        w=csv.DictWriter(fp,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    (out/'memory-summary.json').write_text(json.dumps(rat,indent=2,allow_nan=False)+'\n')
    print('MEMORY07',json.dumps({k:v for k,v in rat.items() if k not in ('quality','phases')},allow_nan=False))

def selftest():
    v,a=primitive([0.,.5,1.],[0.,.5,1.])
    assert abs(v[-1]-1/6)<1e-15 and abs(a[-1]-.5)<1e-15
    p=intervals([0.,1.,2.,3.],[-1.,1.,-1.,1.],[0.,1.,2.,3.],[1.]*4)
    assert sum(x['input'] for x in p)==3 and len(p)==4
    assert delays([0.,.5,1.],[1.]*3)['total_weight']==.5
    print('MEMORY07 exact synthetic kernel/split selftest OK')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('out','exact','moment','coupled','causal'):p.add_argument('--'+k,type=Path)
    p.add_argument('--selftest',action='store_true'); a=p.parse_args()
    if a.selftest:selftest()
    else:
        a.out.mkdir(parents=True,exist_ok=False)
        if a.exact:exact(a.exact,a.out)
        else:replay(a.moment,a.coupled,a.causal,a.out)
