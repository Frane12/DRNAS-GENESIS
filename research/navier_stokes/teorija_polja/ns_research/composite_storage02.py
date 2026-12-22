"""Replayed CAPTURE storage and exact spectral moment algebra. No new DNS."""
import argparse,csv,json,math,sys
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import composite_feedback01 as feedback
import active_g_audit as active
HERE=Path(__file__).resolve().parent

def emit(path,obj):
    data=json.dumps(obj,allow_nan=False);path.write_text(data+"\n");print("COMPOSITE_STORAGE02",data,flush=True)

def moments(u,n,nu,x):
    M=[x.ip(u,u,j+1) for j in range(4)]
    N=[2*x.ip(u,n,j+1) for j in range(3)]
    d=[N[j]-2*nu*M[j+1] for j in range(3)]
    m=[v/M[0] for v in M];a=m[1];b=m[2];V=b-a*a;c3=m[3]-3*a*b+2*a**3
    dm=[(d[j]*M[0]-M[j]*d[0])/M[0]**2 for j in (1,2)]
    Vnl=(N[2]-2*a*N[1]+(2*a*a-b)*N[0])/M[0]
    Vvisc=-2*nu*c3
    assert c3+a*V>=0 and m[3]-a*b>=0 # E[X(X-E X)^2] and monotone covariance
    assert V>=0 and dm[1]-2*a*dm[0]==Vnl+Vvisc
    assert 2*dm[0]==2*(N[1]-a*N[0])/M[0]-4*nu*V
    z=M[0]/2;H=d[0]/2;Q=H/z**2;L=nu*M[1]/z**2;W=nu**2*V/z**2
    Lt=nu*d[1]/z**3-2*Q*L
    Wt=nu**2*(Vnl+Vvisc)/z**3-2*Q*W
    U=W+L*L/4;Ut=Wt+L*Lt/2 # normalized raw second spectral moment
    return locals()

def exact(out):
    sys.path.insert(0,str(HERE/'engine'))
    import exact as x
    import finite as sat
    import sympy as sp
    # Algebra independent of catalogue. m_j derivative quotient plus two-sample
    # shear third central moment and scaling identities.
    m0,m1,m2,m3,n0,n1,n2,nu=sp.symbols('M0 M1 M2 M3 N0 N1 N2 nu',positive=True)
    v=m2/m0-(m1/m0)**2
    deriv=sum(sp.diff(v,z)*d for z,d in zip((m0,m1,m2),(n0-2*nu*m1,n1-2*nu*m2,n2-2*nu*m3)))
    a=m1/m0;b=m2/m0
    target=(n2-2*a*n1+(2*a*a-b)*n0)/m0-2*nu*(m3/m0-3*a*b+2*a**3)
    assert sp.cancel(deriv-target)==0
    rows=[]
    for d in (F(0),F(1,2),F(1),F(2),F(4)):
        base=x.family(d);coeff=x.coefficients(d);nu=coeff['P']/coeff['X']
        for amp in (F(999,1000),F(1),F(1001,1000),F(2)):
            u={k:x.scale(amp,v) for k,v in base.items()};nl=x.bilinear(u,u);q=moments(u,nl,nu,x)
            scaled={k:v*amp**({'E':2,'Z':2,'P':3,'X':2,'A':4,'B':3,'C':2}[k]) for k,v in coeff.items()}
            y=x.evaluate(scaled,nu);assert q['H']==y['Y'];G=y['Ydot']/q['z']**3
            Q,L,W=q['Q'],q['L'],q['W'];Qdot=G-2*Q**2
            # Initial L0=L>0. At an active boundary, use right positive-part derivative.
            Qpprime=Qdot if Q>0 or (Q==0 and Qdot>0) else F(0)
            res={}
            for alpha,beta in ((a,b) for a in (0,1,4) for b in (0,1,4)):
                rr=Qpprime+F(1,2)*max(Q,F(0))**2-F(alpha)*q['Lt']/4-F(beta)*L**3*q['Wt']/(L**2+W)**2
                res[f'{alpha},{beta}']=str(rr)
            res['rawM2:4,4']=str(Qpprime+F(1,2)*max(Q,F(0))**2-q['Lt']-4*L**3*q['Ut']/(L**2+q['U'])**2)
            rows.append(dict(kind='FULL_NS_INITIAL_JET',d=str(d),nu=str(nu),amplitude=str(amp),H=str(q['H']),Q=str(Q),V=str(q['V']),central3=str(q['c3']),
                  Vdot_NL=str(q['Vnl']),Vdot_visc=str(q['Vvisc']),Kdot_visc=str(-4*nu*q['V']),Ltau=str(q['Lt']),Wtau=str(q['Wt']),residuals=res))
    # Exact unforced shear solutions u=(a sin y+b sin 2y,0,0), pressure constant.
    # No nonlinear term. Ongoing variance can rise even as K and Z fall.
    for low,high in ((F(1),F(1)),(F(4),F(1)),(F(1),F(0)),(F(0),F(1))):
        u={}
        for k,amp in ((1,low),(2,high)):
            if amp:
                for s in (-1,1):u[(0,s*k,0)]=(F(s)*amp/2,F(0),F(0))
        n=x.bilinear(u,u);assert not n
        q=moments(u,n,F(1,10),x);assert q['Vnl']==0
        rows.append(dict(kind='EXACT_UNFORCED_SHEAR',low=str(low),high=str(high),H=str(q['H']),V=str(q['V']),
                  central3=str(q['c3']),Vdot_NL=str(q['Vnl']),Vdot_visc=str(q['Vvisc']),Kdot_visc=str(-F(2,5)*q['V']),Ltau=str(q['Lt']),Wtau=str(q['Wt']),residuals={}))
    gen=[(a,b) for a in (0,1,4) for b in (0,1,4)]
    tests=[]
    def catalog_query(name,p,q):
        n,cs,w=sat.encode(p,q);r=sat.semantics(n,cs,w,p,q)
        (out/(name+'.cnf')).write_text(sat.source(n,cs))
        tests.append(dict(name=name,scope="FINITE_EXACT_CATALOG_ONLY",status=r['DRNAS_SAT'],indices=r['indices']))
        return r['indices']
    assert not catalog_query('visc_K_positive',[True]*len(rows),[F(r['Kdot_visc'])>0 for r in rows])
    assert catalog_query('visc_variance_grows_in_shear',[r['kind']=='EXACT_UNFORCED_SHEAR' for r in rows],[F(r['Vdot_visc'])>0 for r in rows])
    assert catalog_query('positive_residual_raw_second_moment',[r['kind']=='FULL_NS_INITIAL_JET' and F(r['H'])>=0 for r in rows],[F(r['residuals'].get('rawM2:4,4','0'))>0 for r in rows])
    assert catalog_query('positive_residual_alpha4_beta4',[r['kind']=='FULL_NS_INITIAL_JET' and F(r['H'])>=0 for r in rows],[F(r['residuals'].get('4,4','0'))>0 for r in rows])
    dss=[]
    for lam in (F(6,5),F(2),F(4)):
        for i in range(12):
            L=lam**i
            # Whole-space finite-norm scaling, not normalized torus means.
            r=dict(lambda_ratio=str(lam),cycle=i,Z=str(L),K=str(L**2),variance=str(L**4),
                Q=str(L),L=str(L),W=str(L**2),F_storage=str(L),g=str(L**2),clock=str(1/L))
            assert F(r['g'])*F(r['clock'])==F(r['F_storage']);dss.append(r)
    emit(out/'exact-storage.json',dict(scope="EXACT_MOMENT_IDENTITIES_AND_FINITE_INITIAL_CATALOG",symbolic_identity="VERIFIED",rows=rows,sat=tests,
        generated_weight_grid=gen,DSS=dss,open="No a priori bound of signed cumulative g or ∫g+; exact variance derivative can have either sign even for unforced shear."))

def bounded_memory(tau,source,ell):
    # Piecewise-linear input represented by midpoint average held over step.
    # Exact exponential update for that held source, no raw divergent memory.
    target=source/np.sqrt(ell**4+source**2)
    m=np.zeros(len(tau))
    for i,dt in enumerate(np.diff(tau)):
        a=math.exp(-ell*dt);m[i+1]=a*m[i]+(1-a)*(target[i]+target[i+1])/2
    assert max(abs(m))<=1+1e-12
    return m

def catalog(q,L,W,shape,align,pressure,tau,ell,J):
    # GENESIS fixed bounded ingredients and weight grid, not a learned theorem.
    # geometry and alignment are sample-based endpoint storage only.
    shape0=max(float(shape[0]),1e-12)
    l=ell**2/(ell+L)
    w=ell**3/(ell**2+W) if W is not None else np.zeros(len(q))
    k=ell/(1+shape/shape0)
    al=ell*align
    m=bounded_memory(tau,pressure,ell);mem=ell*(1-m)
    out=[];traces={}
    for alpha,beta,gamma,eta,delta in ((0,0,0,0,0),(4,0,0,0,0),(4,1,0,0,0),(4,4,0,0,0),(4,4,1,1,1),(4,0,1,1,1),(0,0,1,1,1)):
        if W is None and beta:continue
        name=f'{alpha},{beta},{gamma},{eta},{delta}'
        V=np.maximum(q,0)+alpha*l+beta*w+gamma*k+eta*al+delta*mem
        assert min(V)>=-1e-10
        prefix=V-V[0]+.5*J
        # Signed prefix debit vs absolutely positive increments on saved nodes;
        # latter is not an interval bound or proof continuous g is integrable.
        positive=float(np.sum(np.maximum(np.diff(prefix),0.)))
        out.append(dict(weights=name,F_min=float(min(V)),F_initial=float(V[0]),
            max_sampled_signed_prefix=float(max(prefix)),sampled_positive_increment_sum=positive,
            final_debit=float(prefix[-1]),memory_max=float(max(abs(m))),
            bounded_storage_top=float(ell*(alpha+beta+gamma+eta+2*delta)),
            memory_derivative_integral_bound=float(2*delta*ell**2*(tau[-1]-tau[0]))))
        traces[name]=prefix
    if W is not None:
        U=W+L*L/4;V=np.maximum(q,0)+4*l+4*ell**3/(ell**2+U)
        prefix=V-V[0]+.5*J;name='rawM2:4,4';traces[name]=prefix
        out.append(dict(weights=name,F_min=float(min(V)),F_initial=float(V[0]),max_sampled_signed_prefix=float(max(prefix)),sampled_positive_increment_sum=float(np.sum(np.maximum(np.diff(prefix),0.))),final_debit=float(prefix[-1]),memory_max=0.,bounded_storage_top=8*ell,memory_derivative_integral_bound=0.))
    return out,traces

def replay(out,previous,source):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    folder=previous/'trajectory';rows=feedback.read(folder/'history.csv');spec=json.loads((folder/'spec.json').read_text())
    nu=float(F(spec['nu']));A=lambda k:np.array([r[k] for r in rows],float)
    t,z,b,D,dp,Ddot,tau,variance=[A(k) for k in ('t','Z','P','D','Pdot','Ddot','tau','Q_variance')]
    assert len(rows)==spec['steps']+1
    Q=(b-D)/z**2;L=D/z**2;W=nu**2*variance/z**2
    # Reconstruct variance from Ddot_visc independently and check consistency.
    v2=-A('Ddot_visc')/(4*nu**2*z)-(D/(2*nu*z))**2
    err=float(max(abs(variance-v2)/(1+abs(variance))))
    assert err<1e-8 and min(variance)>-1e-10
    G=(dp-Ddot)/z**3;J=feedback.positive_clock_j(Q,tau)
    if (previous/'geometry.csv').exists():
        geo=np.genfromtxt(previous/'geometry.csv',delimiter=',',names=True);shape=geo['K']
    else:
        geo=np.genfromtxt(previous/'entry-trace.csv',delimiter=',',names=True,usecols=(8,9),dtype=float);shape=geo['K']
    # Alignment fraction is regularized Cauchy ratio of omega and S omega. No independent sign inference.
    den=A('stretch2')*2*z+z**4*float(L[0])**2
    rawalign=np.divide(b*b,den,out=np.zeros_like(b),where=den>0);align=np.clip(rawalign,0,1)
    alignment_clip=float(max(abs(align-rawalign)))
    pressure=2*(A('U_pressure_iso')+A('U_pressure_aniso'))
    values,traces=catalog(Q,L,W,shape,align,pressure,tau,float(L[0]),J)
    with (out/'storage.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['t','tau','Q','L','W','variance','J_plus','flatness','alignment','pressure_G']+list(traces))
        w.writerows(zip(t,tau,Q,L,W,variance,J,shape,align,pressure,*traces.values()))
    fig,ax=plt.subplots(2,1,figsize=(10,7),sharex=True)
    ax[0].plot(t,L,label='L');ax[0].plot(t,np.sqrt(np.maximum(W,0)),label='sqrt(W)');ax[0].legend()
    for name,p in traces.items():ax[1].plot(t,p,label=name)
    ax[1].legend(fontsize=7);ax[1].set_xlabel('t');fig.tight_layout();fig.savefig(out/'storage.png',dpi=150);plt.close(fig)
    emit(out/'storage-summary.json',dict(scope='SAMPLED_REPLAY_ONLY',source=source,spec=spec,J=float(J[-1]),variance_agreement=err,alignment_clip=alignment_clip,
        Var_max=float(max(variance)),Kdot_visc_max=float(max(-4*nu*variance)),coordinate_L_initial=float(L[0]),storage=values,
        note="M3 and N2 are not present in the archive; no claim of measured full variance derivative. Endpoint finite increments and fixed bounded memory are not a priori g bounds."))

def mobile(out,previous):
    results=[]
    for n in (48,96):
        p=previous/str(n);rows=feedback.read(p/'mobile-trace.csv');s=json.loads((p/'mobile-summary.json').read_text())
        A=lambda k:np.array([r[k] for r in rows],float)
        t,z,b,D,Q,L,J,shape=(A(k) for k in ('t','Z','B_mac','D_solver','Q','R','J_recomputed','flatness'))
        L=D/z**2
        # Integrate Z from saved samples; no hidden variance or exact alignment invented.
        tau=np.r_[0,np.cumsum(np.diff(t)*(z[:-1]+z[1:])/2)]
        pressure=A('pressure_iso')+A('pressure_aniso')
        # No alignment magnitude in composite trace, omit its storage by using zero.
        values,_=catalog(Q,L,None,shape,np.zeros_like(Q),pressure,tau,float(L[0]),J)
        results.append(dict(N=n,J=float(J[-1]),storage=values,D_split_residual=s['max_D_split_relative_residual'],
            source=s['source_sha256'],note="W/variance unavailable in this mobile CSV; bounded storage screen omits it and alignment. No duplicate simulation."))
    emit(out/'mobile-storage.json',dict(scope='MOBILE_SAMPLED_REPLAY_ONLY',rows=results))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=Path);p.add_argument('--exact',action='store_true');p.add_argument('--previous',type=Path);p.add_argument('--source',default='');p.add_argument('--mobile',type=Path)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    if a.exact:exact(a.out)
    elif a.mobile:mobile(a.out,a.mobile)
    else:replay(a.out,a.previous,a.source)
