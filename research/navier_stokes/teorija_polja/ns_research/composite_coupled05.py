"""Archive-only signed coupling audit of MOMENT04 (standard library)."""
import argparse, csv, json, math
from pathlib import Path
from fractions import Fraction

U = {
 'stretch':'U_stretch', 'transport':'U_transport','deform':'U_deform',
 'pressure_iso':'U_pressure_iso','pressure_aniso':'U_pressure_aniso',
 'viscous_stretch':'U_visc'
}
D = {'minus_D_nl':'Ddot_nl','minus_D_visc':'Ddot_visc'}
SHELLS=(0,2,4,8)

def read(path):
    with path.open() as f:
        return [{k:float(v) for k,v in row.items() if v not in (None,'')} for row in csv.DictReader(f)]

def integrate(t,q,fields):
    """Piecewise linear q and fields; separate exactly at interpolated zeroes."""
    blocks=[]
    for i,(l,r) in enumerate(zip(q,q[1:])):
        if not t[i+1]>t[i]: raise ValueError('nonincreasing energy clock')
        cuts=[0.,-l/(r-l),1.] if l*r<0 else [0.,1.]
        for a,b in zip(cuts,cuts[1:]):
            dt=t[i+1]-t[i]
            qa=l+(r-l)*a;qb=l+(r-l)*b
            on=qa+qb>0
            area={k:dt*(b-a)*(v[i]+(v[i+1]-v[i])*(a+b)/2) for k,v in fields.items()}
            j=dt*(b-a)*(qa*qa+qa*qb+qb*qb)/3 if on else 0.
            p=(t[i]+a*dt,t[i]+b*dt,on,qa,qb,j,area)
            if blocks and blocks[-1][2]==on:
                tl,tr,_,ql,qr,j0,old=blocks.pop()
                p=(tl,p[1],on,ql,qb,j0+j,{k:old[k]+area[k] for k in area})
            blocks.append(p)
    return blocks

def budget(blocks):
    acc={key:0. for key in blocks[0][6]}
    full=acc.copy()
    off=acc.copy()
    for _,_,on,_,_,_,area in blocks:
        target=acc if on else off
        for k,v in area.items():target[k]+=v;full[k]+=v
    j=sum(p[5] for p in blocks)
    dq=max(0.,blocks[-1][4])-max(0.,blocks[0][3])
    return dict(tau0=blocks[0][0],tau1=blocks[-1][1],Jplus=j,Qplus_change=dq,
        active=acc,inactive=off,whole=full,riccati_defect=dq+2*j-acc['G'])

def sign_areas(t,v,on=None):
    if len(t)<2:return [0.,0.]
    p=integrate(t,v,{'v':v})
    return [sum(x[6]['v'] for x in p if x[2]),sum(x[6]['v'] for x in p if not x[2])]

def corr(a,b):
    x=sum(a)/len(a);y=sum(b)/len(b)
    dx=[u-x for u in a];dy=[u-y for u in b]
    d=math.sqrt(sum(u*u for u in dx)*sum(v*v for v in dy))
    return sum(u*v for u,v in zip(dx,dy))/d if d else None

def selftest():
    t=[0.,1.,2.,3.,4.,5.,6.];q=[-1.,1.,-1.,1.,0.,0.,1.]
    p=integrate(t,q,{'G':[1.]*7})
    assert [r[2] for r in p]==[False,True,False,True,False,True]
    assert p[1][:2]==(.5,1.5) and p[3][0]==2.5
    assert abs(p[1][5]-1/3)<1e-14 and abs(p[1][6]['G']-1)<1e-14
    p=integrate([0.,1.],[2.,2.],{'G':[8.,8.]})
    assert budget(p)['riccati_defect']==0.
    print('COUPLED05 self-test OK')

def record_blocks(t,q,f,z):
    # First reach of 2^k Z0. Include ALL elapsed time, not just record instants.
    marks=[t[0]]; target=2*z[0]
    for i,(l,r) in enumerate(zip(z,z[1:])):
        while l<target<=r:
            a=(target-l)/(r-l)
            marks.append(t[i]+a*(t[i+1]-t[i]))
            target*=2
    from bisect import bisect_right
    def at(v,x):
        i=min(len(t)-2,bisect_right(t,x)-1)
        return v[i]+(v[i+1]-v[i])*(x-t[i])/(t[i+1]-t[i])
    answer=[]
    for a,b in zip(marks,marks[1:]):
        sub=[a]+[u for u in t if a<u<b]+[b]
        answer.append(budget(integrate(sub,[at(q,u) for u in sub],{k:[at(v,u) for u in sub] for k,v in f.items()})))
    return answer

def run(path,out):
    m=read(path/'moments.csv');h=read(path/'trajectory/history.csv')
    metadata=json.loads((path/'moment-summary.json').read_text())
    assert len(m)==len(h)==metadata['spec']['steps']+1
    nu=float(Fraction(metadata['spec']['nu']))
    t=[x['tau'] for x in m];q=[x['Q'] for x in m]
    f={}
    rows=[]
    for x,y in zip(m,h):
        Z=x['Z'];Q=x['Q'];assert Z>0 and abs(x['tau']-y['tau'])<1e-12
        vals={k:2*y[v] for k,v in U.items()}
        vals['Bdot_unassigned']=y['Pdot']/Z**3-sum(vals.values())
        vals.update((k,-y[v]/Z**3) for k,v in D.items())
        vals['minus_Ddot_unassigned']=(-y['Ddot']+y['Ddot_nl']+y['Ddot_visc'])/Z**3
        vals['G']=(y['Pdot']-y['Ddot'])/Z**3
        assert abs(sum(v for k,v in vals.items() if k!='G')-vals['G'])<1e-8*(1+abs(vals['G']))
        L=nu*x['M1']/Z**2;X=nu**2*x['M2']/Z**3;Y=nu**3*x['M3']/Z**4
        S=nu*x['N1']/Z**3;T=nu**2*x['N2']/Z**4;C=X/L
        assert min(L,X,Y)>0 and Y>=X*X/L-5e-9*(1+abs(Y)) and X>=L*L/2-5e-9*(1+abs(X))
        ldot=S-2*X-2*Q*L;xdot=T-2*Y-3*Q*X
        cov=(T-C*S)/L;visc=-2*(Y/L-C*C);norm=-Q*C
        assert abs((xdot-C*ldot)/L-(cov+visc+norm))<1e-8*(1+abs(cov)+abs(visc)+abs(norm))
        vals.update(transfer_S=S,transfer_T=T,loss_2Y=-2*Y,X_norm=-3*Q*X,
             covariance=cov,C_visc=visc,C_norm=norm,Ltau=ldot,Xtau=xdot,Ctau=cov+visc+norm)
        assert abs(sum(x[f'N2_shell{lo}'] for lo in SHELLS)-x['N2'])<1e-7*(1+abs(x['N2']))
        vals.update({f'transfer_T_shell{lo}':nu**2*x[f'N2_shell{lo}']/Z**4 for lo in SHELLS})
        for k,v in vals.items():f.setdefault(k,[]).append(v)
        rows.append(dict(t=x['t'],tau=x['tau'],Q=Q,L=L,X=X,Y=Y,C=C,
            M3_tail_fraction=x['M3_tail_fraction'],N2_tail_abs_fraction=x['N2_tail_abs_fraction'],**vals))
    blocks=integrate(t,q,f)
    # A stretch that begins active is left-censored. A strict negative
    # excursion between active blocks starts an actual recharge cycle.
    # Recover strict negative history from nodes in each inactive block.
    ups=[i for i,p in enumerate(blocks) if i and p[2] and
        any(z<0 and blocks[i-1][0]<=u<=blocks[i-1][1] for u,z in zip(t,q))]
    cycles=[budget(blocks[i:j]) for i,j in zip(ups,ups[1:])]
    episodes=[budget([p]) for p in blocks if p[2]]
    inactive=[budget([p]) for p in blocks if not p[2]]
    whole=budget(blocks)
    signed={}
    for key in ('transfer_T','loss_2Y','covariance','C_visc','C_norm'):
        pos,neg=sign_areas(t,f[key]);signed[key]={'positive':pos,'negative':neg}
    cov_shell={str(lo):corr(f['covariance'],f[f'transfer_T_shell{lo}']) for lo in SHELLS}
    with (out/'coupled.csv').open('w',newline='') as fp:
        w=csv.DictWriter(fp,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    report=dict(scope='ARCHIVE_T3_SAMPLED_NO_DNS',whole=whole,episodes=episodes,inactive_gaps=inactive,cycles=cycles,
        upward_crossings=[blocks[i][0] for i in ups],signed_moment_areas=signed,covariance_n2_shell_correlations=cov_shell,
        record_blocks=record_blocks(t,q,f,[x['Z'] for x in m]),prior=metadata,warning='Riccati defect is a sampled consistency check, not an interval certificate. Do not combine moment-channel sums with G.')
    (out/'coupled-summary.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print('COUPLED05 '+json.dumps(dict(scope=report['scope'],J_plus=whole['Jplus'],riccati_defect=whole['riccati_defect'],cycles=len(cycles),episodes=len(episodes),record_blocks=len(report['record_blocks']),active=whole['active'],inactive=whole['inactive'],signed_moment_areas=signed,tail_M3=metadata['max_M3_tail_fraction'],tail_N2=metadata['max_N2_tail_abs_fraction']),allow_nan=False))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--previous',type=Path);p.add_argument('--out',type=Path);p.add_argument('--selftest',action='store_true')
    a=p.parse_args()
    if a.selftest:selftest()
    else:
        a.out.mkdir(parents=True,exist_ok=False)
        run(a.previous,a.out)

