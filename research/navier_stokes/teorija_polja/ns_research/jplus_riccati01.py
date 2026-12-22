"""Research-only adapter: reuse VISCOUS-ENTRY01 / CAPTURE exact and DNS paths."""
import argparse,csv,json,math,sys
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import active_g_audit as active
import viscous_entry01 as entry

HERE=Path(__file__).resolve().parent
def emit(path,data):
    s=json.dumps(data,allow_nan=False)
    path.write_text(s+"\n");print("JPLUS_RICCATI01",s,flush=True)

def riccati(rows,nu):
    # Existing CAPTURE H = user's Q/2, existing P = user's B, D = user's nu P.
    arr=lambda k:np.array([r[k] for r in rows],dtype=float)
    t,z,tau=map(arr,('t','Z','tau'))
    b,d,bp,dp=map(arr,('P','D','Pdot','Ddot'))
    if np.min(z)<=0 or not np.all(np.diff(tau)>0):raise ValueError("unresolved Z or clock")
    h=b-d;q=h/z**2;g=(bp-dp)/z**3
    err=float(np.max(abs(q-2*arr('H'))/(1+abs(q))))
    ge=float(np.max(abs(g-2*arr('G'))/(1+abs(g))))
    assert max(err,ge)<1e-8
    audit,_=active.audit(rows,nu)
    j=0.;sg=0.;signed_parts={k:2*v for k,v in audit['signed_components'].items()}
    eps=(0.,.25,.5,1.); ledger={e:dict(signed=0.,max_prefix=0.,node_max=0.) for e in eps}
    episodes=[];running=None; max_coeff=None; coeff_min=None
    # Ratio is diagnostic only away from zero. Never use as a universal bound.
    threshold=max(1e-14,1e-6*float(np.max(abs(q))))
    valid=q>threshold
    if np.any(valid):
        r=g[valid]/q[valid]**2;max_coeff=float(max(r));coeff_min=float(min(r))
    near=(q>=0)&(q<=threshold)
    for i in range(len(t)-1):
        x,y=q[i],q[i+1];span=tau[i+1]-tau[i]
        if max(x,y)<=0:continue
        lo=0. if x>=0 else -x/(y-x)
        hi=1. if y>=0 else -x/(y-x)
        if hi<=lo:continue
        v,w=x+lo*(y-x),x+hi*(y-x)
        a,c=g[i]+lo*(g[i+1]-g[i]),g[i]+hi*(g[i+1]-g[i])
        width=span*(hi-lo)
        jj=width*(v*v+v*w+w*w)/3
        gg=width*(a+c)/2;j+=jj;sg+=gg
        if running is None:running=dict(start=float(t[i]+lo*(t[i+1]-t[i])),J_plus=0.,signed_G=0.)
        running['J_plus']+=float(jj);running['signed_G']+=float(gg)
        for e,l in ledger.items():
            l['signed']+=float(gg-(2-e)*jj)
            l['max_prefix']=max(l['max_prefix'],l['signed'])
            l['node_max']=max(l['node_max'],float(a-(2-e)*v*v),float(c-(2-e)*w*w))
            # G-(2-e)Q^2 is a concave quadratic along each linear interpolant.
            if w!=v:
                s=((c-a)-2*(2-e)*v*(w-v))/(2*(2-e)*(w-v)**2)
                if 0<s<1:
                    l['node_max']=max(l['node_max'],float(a+s*(c-a)-(2-e)*(v+s*(w-v))**2))
        if y<=0:
            running['end']=float(t[i]+hi*(t[i+1]-t[i]));running['closed']=True
            episodes.append(running);running=None
    if running is not None:
        running['end']=float(t[-1]);running['closed']=False;episodes.append(running)
    peak=int(np.argmax(arr('omega_max')))
    iQ=int(np.argmax(q))
    iH=int(np.argmax(h))
    result=dict(scope="SAMPLED_GALERKIN_ONLY",universal_bound="OPEN",eps_ledger=ledger,
        J_plus=float(j),active_G=float(sg),Q_initial=float(q[0]),Q_final=float(q[-1]),
        Q_max=float(max(q)),Z_min=float(min(z)),Z_max=float(max(z)),
        identity_residual=float(abs(max(q[-1],0)-max(q[0],0)-sg+2*j)),
        active_audit_J_difference=float(abs(j-audit['J_plus'])),
        source_split_relative_error=audit['max_normalized_source_split_error'],
        signed_components=signed_parts,ratio_threshold=threshold,
        ratio_min=coeff_min,ratio_max=max_coeff,ratio_samples=int(np.sum(valid)),
        near_zero_samples=int(np.sum(near)),near_zero_G_max=float(max(g[near])) if np.any(near) else None,
        max_vorticity=dict(t=float(t[peak]),Z=float(z[peak]),Q=float(q[peak]),G=float(g[peak])),
        fastest_relative_Q=dict(t=float(t[iQ]),Z=float(z[iQ]),Q=float(q[iQ]),G=float(g[iQ])),
        fastest_absolute_growth=dict(t=float(t[iH]),H=float(h[iH]),Z=float(z[iH]),Q=float(q[iH])),
        episodes=episodes,clock_used=float(tau[-1]-tau[0]),clock_budget=float(rows[0]['E']/(2*nu)),
        note="All C estimates are finite-window sampled interpolants, not bounds on the exact PDE.")
    return result,zip(t,tau,z,b,d,h,q,g,bp,dp)

def exact_controls(out):
    sys.path.insert(0,str(HERE/'engine'))
    import exact
    rows=[]
    for d in (F(0),F(1,2),F(1),F(2),F(4)):
        c=exact.coefficients(d);nu=c['P']/c['X'];r=exact.evaluate(c,nu)
        yy,yyp=exact.independent(d,nu);assert yy==0 and yyp==r['Ydot']>0
        # Vary amplitude about the exact boundary, holding viscosity fixed.
        for a in (F(1),F(1001,1000),F(10001,10000),F(100001,100000)):
            scaled={k:v*a**({'E':2,'Z':2,'P':3,'X':2,'A':4,'B':3,'C':2}[k]) for k,v in c.items()}
            x=exact.evaluate(scaled,nu);q=x['Y']/x['Z']**2;g=x['Ydot']/x['Z']**3
            rows.append(dict(d=str(d),nu=str(nu),amplitude=str(a),Z=str(x['Z']),Q=str(q),G=str(g),
                    ratio=str(g/q**2) if q else None,required_C_eps_half=str(g-F(3,2)*q*q)))
    # Uniform small-amplitude control: negative H at fixed positive viscosity;
    # small-Z scaling on the R3 full-norm convention is a different question.
    c=exact.coefficients(F(1));nu=F(1,10)
    small=[]
    for a in (F(1,10),F(1,100),F(1,1000)):
        s={k:v*a**({'E':2,'Z':2,'P':3,'X':2,'A':4,'B':3,'C':2}[k]) for k,v in c.items()}
        x=exact.evaluate(s,nu);assert x['Y']<0
        small.append(dict(amplitude=str(a),Z=str(x['Z']),H=str(x['Y'])))
    dss=[]
    for lam in (F(6,5),F(2),F(4)):
        for n in range(12):
            L=lam**n
            row=dict(lam=str(lam),cycle=n,Z=str(L),H=str(L**3),Q=str(L),G=str(L**2),clock=str(1/L),J=str(L))
            assert F(row['G'])*F(row['clock'])==F(row['J'])
            dss.append(row)
    emit(out/'exact.json',dict(scope="EXACT_INITIAL_JETS_AND_CONDITIONAL_DSS_SCALING",boundary=rows,small_Z=small,DSS=dss,
               conclusion="H=0 with Hprime>0 is exact initial-data obstruction to invariance; no Q^2-only bound. DSS assumes finite whole-space norms and exact scaling; profile not reconstructed."))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=Path);p.add_argument('--spec');p.add_argument('--exact',action='store_true');p.add_argument('--from-history',type=Path)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    if a.exact:exact_controls(a.out)
    else:
        if a.from_history:
            folder=a.from_history
            spec=json.loads((folder/'spec.json').read_text())
        else:
            spec=json.loads(a.spec)
            case=a.out/'capture';case.mkdir();entry.dns(case,spec);folder=case/'trajectory'
        with (folder/'history.csv').open() as f:rows=[{k:float(v) for k,v in r.items()} for r in csv.DictReader(f)]
        result,trace=riccati(rows,float(F(spec['nu'])))
        result['spec']=spec
        if not a.from_history:result['spatial_audit']=json.loads((a.out/'capture'/'result.json').read_text())['quality']
        with (a.out/'riccati.csv').open('w',newline='') as f:
            w=csv.writer(f);w.writerow(['t','tau','Z','B','nuP','H','Q','G','Bprime','nuPprime']);w.writerows(trace)
        emit(a.out/'riccati.json',result)
