"""Archive-only projected and exact untruncated rational joint geometry audit."""
import argparse,csv,json,sys
from fractions import Fraction as F
from pathlib import Path

def read(p):
    with p.open() as f:return [{k:float(v) for k,v in x.items() if v not in ('',None)} for x in csv.DictReader(f)]

def cross(a,b):return tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3))
def plus(a,b):return tuple(x+y for x,y in zip(a,b))
def conv(a,b,f):
    out={}
    for k,v in a.items():
        for l,w in b.items():
            n=plus(k,l);x=f(v,w)
            out[n]=plus(out[n],x) if n in out else x
    return out

def jets(path,out):
    sys.path.insert(0,str(Path(__file__).parent/'engine'));import exact as X
    old=json.loads(path.read_text())['rows']; records=[]
    def pair(a,v):return tuple(X.dot(a[i:i+3],v) for i in (0,3,6))
    def strain(u):return {k:tuple((k[i]*v[j]+k[j]*v[i])/2 for i in range(3) for j in range(3)) for k,v in u.items()}
    def curl(u):return {k:cross(k,v) for k,v in u.items()}
    def one(u,nu):
        n=X.bilinear(u,u); velv={k:X.scale(nu,v) for k,v in X.lap(u).items()}
        ut=X.add(n,velv);w=curl(u);wt=curl(ut);wv=curl(velv)
        S=strain(u);Sw=conv(S,w,pair); Z=X.ip(w,w,0)/2;B=X.ip(w,Sw,0)
        stretch=X.ip(Sw,Sw,0);a=B/(2*Z);Dg=stretch-B*B/(2*Z)
        assert Dg==X.ip(X.add(Sw,{k:X.scale(-a,v) for k,v in w.items()}),X.add(Sw,{k:X.scale(-a,v) for k,v in w.items()}),0)>=0
        # Unprojected advective RHS in uhat=−i v representation.
        un=conv(u,u,lambda v,w:(F(0),F(0),F(0)))
        for k,v in u.items():
            for l,w2 in u.items():
                m=plus(k,l);un[m]=plus(un[m],X.scale(-X.dot(v,l),w2))
        H={k:tuple(k[i]*(v[j]-n.get(k,X.zero)[j]) for i in range(3) for j in range(3)) for k,v in un.items()}
        assert all(v[3*i+j]==v[3*j+i] for v in H.values() for i in range(3) for j in range(3))
        P=-X.ip(w,conv(H,w,pair),0)
        V=2*X.ip(wv,Sw,0)+X.ip(w,conv(strain(velv),w,pair),0)
        Bt=2*X.ip(wt,Sw,0)+X.ip(w,conv(strain(ut),w,pair),0)
        assert Bt==stretch+P+V
        D=nu*X.ip(w,w,1); Dt=2*nu*X.ip(w,wt,1)
        L=D/Z**2;Q=(B-D)/Z**2
        qd=(Bt-Dt)/Z**3-2*Q*Q; ld=Dt/Z**3-2*Q*L
        rate=max(Q,0)**2+((qd if Q>0 else max(qd,0) if Q==0 else 0)+ld)/2
        geom=(Q-L)**2/4+(Dg+P+V)/(2*Z**3)
        assert rate==(geom if Q>0 or (Q==0 and qd>0) else ld/2)
        return locals()
    for i,r in enumerate(old):
        if r['kind']!='FULL_NS_INITIAL_JET' or F(r['H'])<0 or F(r['residuals']['4,4'])<=0:continue
        d,amp,nu=map(F,(r['d'],r['amplitude'],r['nu']))
        u={k:X.scale(amp,v) for k,v in X.family(d).items()}
        x=one(u,nu);y=one({k:X.scale(-1,v) for k,v in u.items()},nu)
        assert x['B']-x['D']==F(r['H']) and x['ld']==F(r['Ltau'])
        assert all(x[k]==y[k] for k in ('D','Z','Dg','P','stretch')) and x['B']==-y['B'] and x['V']==-y['V']
        assert y['Q']<0
        keep=('Q','L','qd','ld','Dg','P','V','rate')
        records.append(dict(index=i,original={k:str(x[k]) for k in keep},reversed={k:str(y[k]) for k in keep}))
    assert len(records)==13
    report=dict(scope='FINITE_EXACT_RATIONAL_T3_JETS_NO_NEW_SAT_SEARCH',rows=records,
            original_positive=sum(F(r['original']['rate'])>0 for r in records),
            reversed_positive=sum(F(r['reversed']['rate'])>0 for r in records))
    (out/'joint-exact.json').write_text(json.dumps(report,indent=2)+'\n')
    print('JOINT08', {k:v for k,v in report.items() if k!='rows'})

def segments(t,q,fields):
    blocks=[]
    for i,(l,r) in enumerate(zip(q,q[1:])):
        assert t[i+1]>t[i]
        cuts=[0.,-l/(r-l),1.] if l*r<0 else [0.,1.]
        for a,b in zip(cuts,cuts[1:]):
            dt=t[i+1]-t[i]; qa=l+a*(r-l);qb=l+b*(r-l)
            on=qa+qb>0
            pieces={k:dt*(b-a)*(v[i]+(a+b)/2*(v[i+1]-v[i])) for k,v in fields.items()}
            pieces['J']=dt*(b-a)*(qa*qa+qa*qb+qb*qb)/3 if on else 0.
            p=(t[i]+a*dt,t[i]+b*dt,on,qa,qb,fields['L'][i]+a*(fields['L'][i+1]-fields['L'][i]),
                 fields['L'][i]+b*(fields['L'][i+1]-fields['L'][i]),pieces)
            if blocks and blocks[-1][2]==on:
                z=blocks.pop()
                p=(z[0],p[1],on,z[3],qb,z[5],p[6],{k:z[-1][k]+pieces[k] for k in pieces})
            blocks.append(p)
    return blocks

def combined(p):
    sums={}
    for r in p:
        for k,v in r[-1].items():sums[k]=sums.get(k,0.)+v
    deltaF=(max(p[-1][4],0)-max(p[0][3],0)+p[-1][6]-p[0][5])/2
    active=sum(sum(r[-1][k] for k in ('free_load','alignment','pressure_trace','pressure_deviator','viscosity','deform_projection','transport','projection_unassigned')) for r in p if r[2])
    recharge=sum((r[6]-r[5])/2 for r in p if not r[2])
    total=sums['J']+deltaF
    return dict(tau0=p[0][0],tau1=p[-1][1],parts=sums,jplus_delta_F=total,active_geometric_surplus=active,
                inactive_L_endpoint_charge=recharge,balance_defect=total-active-recharge)

def replay(moment,coupled,out):
    m=read(moment/'trajectory/history.csv');c=read(coupled/'coupled.csv')
    prior=json.loads((moment/'moment-summary.json').read_text())
    assert len(m)==len(c)==prior['spec']['steps']+1
    t=[r['tau'] for r in c]; q=[r['Q'] for r in c];rows=[]; f={}
    for r,h in zip(c,m):
        Z=h['Z']; assert abs(r['tau']-h['tau'])<1e-10
        Q=r['Q'];L=r['L'];U=h['Pdot']/Z**3; SD=r['transfer_S']-2*r['X']
        R=(Q+L)/L;Rt=(U-R*SD)/L
        assert abs(R-h['P_over_D'])<1e-9 and abs(Rt-h['ratio_dot']/Z)<2e-8*(1+abs(Rt))
        g=dict(L=L,free_load=(Q-L)**2/4,alignment=h['U_alignment_variance'],pressure_trace=h['U_pressure_iso'],
            pressure_deviator=h['U_pressure_aniso'],viscosity=h['U_visc'],transport=h['U_transport'],
            deform_projection=h['U_deform_projection'],projection_unassigned=h['projected_Pdot_residual']/(2*Z**3))
        g['projection_unassigned']+=h['U_alignment_residual']+h['U_pressure_split_residual']
        ch=sum(v for k,v in g.items() if k!='L')
        target=U/2-Q*L
        assert abs(ch-target)<2e-8*(1+abs(target))
        g.update(U=U,ratio_tau=Rt,Ltau=r['Ltau'],
                 trace_stretch_continuum_proxy=h['stretch2']/(2*Z**3)+h['U_pressure_iso_strain']+h['U_pressure_iso_vorticity'],
                 trace_projection_residual=h['U_pressure_iso_projection'])
        for k,v in g.items():f.setdefault(k,[]).append(v)
        rows.append(dict(t=r['t'],tau=r['tau'],Q=Q,R=R,active_rate=target,archive_pressure_full=h['pressure']/Z**3,
            geometry_defect=ch-target,**g))
    b=segments(t,q,f)
    ups=[i for i,z in enumerate(b) if i and z[2] and
        any(x<0 and b[i-1][0]<=u<=b[i-1][1] for u,x in zip(t,q))]
    whole=combined(b);cycles=[combined(b[i:j]) for i,j in zip(ups,ups[1:])]
    with (out/'joint.csv').open('w',newline='') as fp:
        w=csv.DictWriter(fp,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    report=dict(scope='ARCHIVED_PROJECTED_T3_NO_NEW_DNS',whole=whole,
        cycles=cycles,active=[combined([z]) for z in b if z[2]],inactive=[combined([z]) for z in b if not z[2]],
        largest_algebra_defect=max(abs(r['geometry_defect']) for r in rows),quality=prior)
    (out/'joint-summary.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print('JOINT08',json.dumps({k:report[k] for k in ('scope','whole','largest_algebra_defect')}))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('out','catalog','moment','coupled'):p.add_argument('--'+k,type=Path)
    p.add_argument('--selftest',action='store_true'); a=p.parse_args()
    if a.selftest:
        b=segments([0,1,2],[-1,1,-1],{k:[0.,0.,0.] for k in ('L','free_load','alignment','pressure_trace','pressure_deviator','viscosity','deform_projection','transport','projection_unassigned')})
        assert [x[2] for x in b]==[False,True,False] and abs(combined(b)['parts']['J']-1/3)<1e-15
    else:
        a.out.mkdir(parents=True,exist_ok=False)
        if a.catalog:jets(a.catalog,a.out)
        else:replay(a.moment,a.coupled,a.out)
