"""Material-geometry witnesses and first-hit signed energy budgets, archive only."""
import argparse,csv,json,math,sys
from bisect import bisect_right
from fractions import Fraction as F
from pathlib import Path

def read(p):
    with p.open() as f:return [{k:float(v) for k,v in x.items() if v not in ('',None)} for x in csv.DictReader(f)]

def local_witness():
    M=((0,1,0),(0,0,0),(1,1,0))
    w=(M[2][1]-M[1][2],M[0][2]-M[2][0],M[1][0]-M[0][1])
    S=tuple(tuple(F(M[i][j]+M[j][i],2) for j in range(3)) for i in range(3))
    Sw=tuple(sum(x*y for x,y in zip(row,w)) for row in S)
    r2=sum(x*x for x in w); alpha=sum(x*y for x,y in zip(w,Sw))/r2
    orth=tuple(v-alpha*x for v,x in zip(Sw,w))
    turn2=sum(x*x for x in orth)/r2
    assert w==(1,-1,-1) and Sw==(-1,0,0) and turn2==F(2,9)
    return dict(omega=w,stretch=list(map(str,Sw)),alpha=str(alpha),turning_squared=str(turn2),direction_diffusion='0')

def exact(catalog,out):
    sys.path.insert(0,str(Path(__file__).parent/'engine'));import exact as X
    old=json.loads(catalog.read_text())['rows']; rows=[]
    for i,r in enumerate(old):
        if r['kind']!='FULL_NS_INITIAL_JET' or F(r['H'])<0 or F(r['residuals']['4,4'])<=0:continue
        d,amp,nu=map(F,(r['d'],r['amplitude'],r['nu']));base=X.family(d)
        variants={}
        for sign in (-1,1):
            u={k:X.scale(sign*amp,v) for k,v in base.items()}
            n=X.bilinear(u,u);visc={k:X.scale(nu,v) for k,v in X.lap(u).items()}
            r1=X.add(n,visc);rt=X.add(X.bilinear(r1,u),X.bilinear(u,r1),
                    {k:X.scale(nu,v) for k,v in X.lap(r1).items()})
            Z=X.ip(u,u)/2;B=X.ip(u,n);D=nu*X.ip(u,u,2)
            H=B-D;Q=H/Z**2;L=D/Z**2
            Dp=2*nu*X.ip(u,r1,2)
            Hp=X.ip(r1,r1)+X.ip(u,rt);Bp=Hp+Dp
            # Analytically differentiate B=<u,n(u)>_H1 independently.
            dn=X.add(X.bilinear(r1,u),X.bilinear(u,r1))
            assert Bp==X.ip(r1,n)+X.ip(u,dn)
            Lt=Dp/Z**3-2*Q*L;R=B/D
            Rt=(Bp-R*Dp)/(Z**3*L)
            assert Rt==(Bp*D-B*Dp)/(D**2*Z)
            if sign>0:assert H==F(r['H']) and Lt==F(r['Ltau'])
            variants['original' if sign>0 else 'reversed']={k:str(v) for k,v in dict(B=B,Bprime=Bp,L=L,Ltau=Lt,Q=Q,R=R,Rtau=Rt).items()}
        assert F(variants['reversed']['Q'])<0
        rows.append(dict(index=i,**variants))
    assert len(rows)==13
    recharge=[r for r in rows if F(r['reversed']['Ltau'])>0]
    assert len(recharge)==11
    status=dict(total_reversed_recharge=len(recharge),recharge_with_Bprime_positive=sum(F(r['reversed']['Bprime'])>0 for r in recharge),
         recharge_with_Rtau_positive=sum(F(r['reversed']['Rtau'])>0 for r in recharge))
    witness=local_witness()
    report=dict(scope='FINITE_EXACT_RATIONAL_T3_JETS_NO_NEW_SAT_SEARCH',rows=rows,summary=status,
        local_counterexample=witness,scaling_R3=dict(r='lambda^2',xi='lambda^0',alpha='lambda^2',Hessian='lambda^4',
        B_density='lambda^6',B='lambda^3',Bprime='lambda^5',Z='lambda',tau='lambda^-1',Jplus='lambda'))
    (out/'geometric-exact.json').write_text(json.dumps(report,indent=2)+'\n');print('GEOMETRIC09 exact',status,witness)

def interp(t,v,at):
    i=min(len(t)-2,bisect_right(t,at)-1)
    a=(at-t[i])/(t[i+1]-t[i]);return v[i]+a*(v[i+1]-v[i])

def segment(t,f):
    acc={k:0. for k in ('J','Q_signed','active_geometry','inactive_L','active_tau','frontier_J','frontier_tau','frontier_Q','stretch','stock')}
    running=f['Z'][0]
    for i,(l,r) in enumerate(zip(f['Q'],f['Q'][1:])):
        dt=t[i+1]-t[i]; assert dt>0
        z0,z1=f['Z'][i:i+2]
        cuts=[0.,-l/(r-l),1.] if l*r<0 else [0.,1.]
        if z1>running and z1>z0: frontier=max(0.,(running-z0)/(z1-z0))
        else: frontier=1.
        cuts=sorted(set(cuts+[frontier]))
        for a,b in zip(cuts,cuts[1:]):
            w=dt*(b-a);qa=l+a*(r-l);qb=l+b*(r-l)
            acc['Q_signed']+=w*(qa+qb)/2
            mid=(a+b)/2
            for k,vals in [('stretch',f['Bnorm']),('stock',f['L'])]:
                acc[k]+=w*(vals[i]+mid*(vals[i+1]-vals[i]))
            if qa+qb>0:
                jj=w*(qa*qa+qa*qb+qb*qb)/3
                acc['J']+=jj;acc['active_tau']+=w
                acc['active_geometry']+=w*(f['active_rate'][i]+mid*(f['active_rate'][i+1]-f['active_rate'][i]))
                if a>=frontier and frontier<1:
                    acc['frontier_J']+=jj;acc['frontier_tau']+=w;acc['frontier_Q']+=w*(qa+qb)/2
            else:
                acc['inactive_L']+=(b-a)*(f['L'][i+1]-f['L'][i])/2
        running=max(running,z1)
    return acc

def replay(moment,joint,out):
    m=read(moment/'trajectory/history.csv');g=read(joint/'joint.csv')
    metadata=json.loads((moment/'moment-summary.json').read_text())
    nu=float(F(metadata['spec']['nu']))
    assert len(m)==len(g)==metadata['spec']['steps']+1
    t=[r['tau'] for r in g]
    f={k:[r[k] for r in g] for k in ('Q','L','active_rate')}
    f.update(Z=[r['Z'] for r in m], E=[r['E'] for r in m], physical_t=[r['t'] for r in m])
    f['Bnorm']=[q+l for q,l in zip(f['Q'],f['L'])]
    assert max(abs(x['tau']-y['tau']) for x,y in zip(m,g))<1e-10
    def budget(a,b,is_first_hit):
        sub=[a]+[u for u in t if a<u<b]+[b]
        vals={k:[interp(t,x,u) for u in sub] for k,x in f.items()}
        s=segment(sub,vals)
        deltaE=vals['E'][0]-vals['E'][-1];deltaF=(max(vals['Q'][-1],0)-max(vals['Q'][0],0)+vals['L'][-1]-vals['L'][0])/2
        logZ=math.log(vals['Z'][-1]/vals['Z'][0])
        return dict(clock0=a,clock1=b,t0=vals['physical_t'][0],t1=vals['physical_t'][-1],
            logZ=logZ,deltaE=deltaE,deltaF=deltaF,energy_clock_defect=deltaE-2*nu*(b-a),
            sampled_Q_log_defect=s['Q_signed']-logZ,frontier_log_defect=s['frontier_Q']-logZ if is_first_hit else None,
            cauchy_floor=2*nu*logZ**2/s['J'] if is_first_hit and s['J'] else None,
            frontier_cauchy_floor=2*nu*logZ**2/s['frontier_J'] if is_first_hit and s['frontier_J'] else None,
            joint_defect=deltaF+s['J']-s['active_geometry']-s['inactive_L'],**s)
    marks=[t[0]];target=2*f['Z'][0]
    for i,(x,y) in enumerate(zip(f['Z'],f['Z'][1:])):
        while x<target<=y:
            marks.append(t[i]+(target-x)/(y-x)*(t[i+1]-t[i]))
            target*=2
    blocks=[budget(a,b,True) for a,b in zip(marks,marks[1:])]
    report=dict(scope='ARCHIVED_PROJECTED_PERIODIC_SAMPLED_FIRST_HITS',quality=metadata,
        first_hits=blocks,open_terminal=budget(marks[-1],t[-1],False) if marks[-1]<t[-1] else None,
        note='Frontier set approximates the growing record from linearly reconstructed Z and Q; these quadrature checks are not interval certificates.')
    (out/'geometric-summary.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print('GEOMETRIC09',json.dumps({'first_hits':blocks,'total_blocks':len(blocks)},allow_nan=False))

def selftest():
    witness=local_witness(); assert witness['turning_squared']=='2/9'
    s=segment([0.,1.],dict(Q=[1.,1.],Z=[1.,2.],L=[1.,1.],Bnorm=[2.,2.],active_rate=[1.,1.]))
    assert s['J']==s['frontier_J']==s['frontier_Q']==1
    print('GEOMETRIC09 local/record selftest OK')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('out','catalog','moment','joint'):p.add_argument('--'+k,type=Path)
    p.add_argument('--selftest',action='store_true'); a=p.parse_args()
    if a.selftest:selftest()
    else:
        a.out.mkdir(parents=True,exist_ok=False)
        if a.catalog:exact(a.catalog,a.out)
        else:replay(a.moment,a.joint,a.out)

