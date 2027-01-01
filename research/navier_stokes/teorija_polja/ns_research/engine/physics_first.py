"""NEMESIS physics-first policy for the periodic unforced NS research route.

Finite algebraic witnesses are not dynamic counterexamples. A dynamic numerical
witness needs a same-field replay, two independent refinements, a stated null
claim, and an actual observed violation. No verdict is a continuum proof.
"""
import math
import sys
from common import require, read, save, sha
from fluid3d import POLICY as JOINT_POLICY, nhc as joint_nhc
from fluid3d.trajectory import Observer, three_time
import numpy as np
from shell_balance import FIELDS

POLICY = {
    "schema": "DRNAS_NEMESIS_PHYSICS_FIRST_V1",
    "categories": ["ALGEBARSKI PROTUPRIMJER", "PROTUPRIMJER ANALITIČKOJ LEMI",
                   "DINAMIČKI OSTVARIV NS PROTUPRIMJER", "KANDIDAT SINGULARNOSTI"],
    "scope": "unforced incompressible periodic T3, dealiased Fourier Galerkin",
    "trajectory": "one velocity field; independent FFT and same-field physics replay",
    "required": ["incompressibility", "energy", "vorticity", "pressure",
                 "viscous dissipation", "signed captured U budget"],
    "refinement": ["spatial_at_fixed_dt", "temporal_at_fixed_grid"],
    "max_relative_error": 1e-8, "initial_match_tolerance": 1e-10,
    "witness_margin": 1e-7, "refinement_relative_tolerance": .05,
    "proof_promotion": False, "R3": "UNKNOWN",
    "K_YOYO_signed_residual":"NOT_EVALUATED",
    "forcing":"NONE", "dimension":3, "projection":"Galerkin; continuum not certified",
    "legacy": "old receipts retain their original scope; absent evidence never earns a dynamic label",
}
AXES=(-3,-2,-1)
def fft(a): return np.fft.fftn(a,axes=AXES,norm="forward")
def inv(a): return np.fft.ifftn(a,axes=AXES,norm="forward").real
def cross(a,b): return np.cross(a,b,axisa=0,axisb=0,axisc=0)
def dot(a,b): return float(np.mean(np.sum(a*b,axis=0)))
def err(a,b):
    return float(np.max(np.abs(a-b)) / max(1., float(np.max(np.abs(a))),float(np.max(np.abs(b)))))
def grid(n):
    k=np.array(np.meshgrid(*[np.rint(np.fft.fftfreq(n,1/n))]*3,indexing='ij'))
    q=(k*k).sum(0); mask=np.max(abs(k),axis=0)<n/3
    return k,q,mask
def project(a,k,q,mask):
    return (a-k*(k*a).sum(0)/np.where(q,q,1))*mask
def initial(spec,k,q,mask):
    n=spec['n']; x,y,z=np.meshgrid(*[2*np.pi*np.arange(n)/n]*3,indexing='ij')
    case=spec['case']; a=spec.get('amplitude',1.); seed=spec.get('seed',17)
    if case=='tg': v=np.array([np.sin(x)*np.cos(y)*np.cos(z),-np.cos(x)*np.sin(y)*np.cos(z),0*z])
    elif case=='jet':
        from fractions import Fraction
        v=np.array([np.sin(y),float(Fraction(spec.get('d','1')))*np.sin(z),np.sin(x)-np.cos(x)*np.sin(y)])
    elif case=='recovery': v=np.array([np.sin(y),0*y,np.sin(x)-np.cos(x)*np.sin(y)+seed**(-2.5)*np.sin(seed*y)])
    elif case=='shear': v=np.array([np.sin(y)+.5*np.sin(3*y),0*y,0*y])
    elif case=='mixed': v=np.array([np.sin(z)+np.cos(y)+.8*np.sin(3*y)*np.cos(2*z),np.sin(x)+np.cos(z)+.8*np.sin(3*z)*np.cos(2*x),np.sin(y)+np.cos(x)+.8*np.sin(3*x)*np.cos(2*y)])
    elif case=='beltrami': v=np.array([np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)])
    elif case=='random':
        rng=np.random.default_rng(seed); v=np.zeros((3,n,n,n))
        for _ in range(32):
            m=rng.integers(-3,4,3); phase=rng.uniform(0,2*np.pi); amp=rng.normal(size=3)
            if np.any(m): v+=amp[:,None,None,None]*np.cos(m[0]*x+m[1]*y+m[2]*z+phase)
    else: raise ValueError('unknown initial field')
    v=project(fft(v),k,q,mask); v[:,0,0,0]=0
    if case not in ('jet','recovery'): v/=np.sqrt(np.sum(abs(v)**2))
    if case not in ('recovery','shear','beltrami'): v*=a
    return v
def rhs(a,k,q,mask,nu):
    w=inv(1j*cross(k,a))
    return project(fft(cross(inv(a),w)),k,q,mask)-nu*q*a
def step(a,k,q,mask,nu,h):
    r=rhs(a,k,q,mask,nu)
    b=rhs(a+.5*h*r,k,q,mask,nu); c=rhs(a+.5*h*b,k,q,mask,nu)
    d=rhs(a+h*c,k,q,mask,nu)
    return project(a+h*(r+2*b+2*c+d)/6,k,q,mask)
def modes(a,k):
    # Sparse initial physical Fourier modes, compared numerically across resolutions.
    return [[*map(int,k[:,i,j,l]),*map(float,a[:,i,j,l].real),*map(float,a[:,i,j,l].imag)]
            for i,j,l in np.argwhere(np.max(abs(a),axis=0)>1e-13)]
def initial_match(a,b):
    x={tuple(r[:3]):np.array(r[3:]) for r in a}; y={tuple(r[:3]):np.array(r[3:]) for r in b}
    return bool(x and y and max(err(x.get(k,np.zeros(6)),y.get(k,np.zeros(6))) for k in x.keys()|y.keys()) <= POLICY['initial_match_tolerance'])
def acceleration_terms(k,q,nu,wh,w,sw,R):
    """Signed time derivatives from the full projected velocity RHS at this node."""
    whd=1j*cross(k,R)
    wd=inv(whd)
    gd=inv(1j*R[:,None]*k[None])
    sd=(gd+gd.swapaxes(0,1))/2
    Pd=2*dot(wd,sw)+dot(w,np.einsum('ij...,j...->i...',sd,w))
    Dd=float(2*nu*np.real(np.sum(q*np.conj(wh)*whd)))
    return wd,Pd,Dd

def initial_response(a,k,q,mask,nu):
    """Evaluate the physical baseline for an unintegrated candidate field."""
    wh=1j*cross(k,a)
    w=inv(wh)
    g=inv(1j*a[:,None]*k[None])
    sw=np.einsum('ij...,j...->i...',(g+g.swapaxes(0,1))/2,w)
    _,Pd,Dd=acceleration_terms(k,q,nu,wh,w,sw,rhs(a,k,q,mask,nu))
    return (Pd-Dd)/dot(w,w)**2

def sample(a,k,q,mask,nu,row,observed=None):
    """Reconstruct every coupled field from Fourier velocity, independently of row."""
    u=inv(a); wh=1j*cross(k,a); w=inv(wh)
    grad=lambda x: inv(1j*x[:,None]*k[None])
    g=grad(a); S=(g+g.swapaxes(0,1))/2; sw=np.einsum('ij...,j...->i...',S,w)
    lap=inv(-q*wh)
    adv=-fft(np.einsum('j...,ij...->i...',u,g))*mask
    source=fft(np.einsum('ij...,ji...->...',g,g))*mask; source[0,0,0]=0
    ph=source/np.where(q,q,1)
    ph2=-1j*(k*adv).sum(0)/np.where(q,q,1); ph2[0,0,0]=0
    N=project(fft(cross(u,w)),k,q,mask)
    R=N-nu*q*a
    P=dot(w,sw); D=float(nu*np.sum(q*abs(wh)**2)); Z=dot(w,w)/2; E=dot(u,u)/2
    wd,Pd,Dd=acceleration_terms(k,q,nu,wh,w,sw,R)
    checks=dict(incompressibility=err((k*a).sum(0),0),spectral_support=err(a*~mask,0),
                real_field=err(fft(u),a),pressure_poisson=err(source,q*ph2),
                pressure_momentum=err(N,adv-1j*k*ph),
                vorticity_equation=err(inv(1j*cross(k,N)),
                    inv(fft(sw-np.einsum('j...,ij...->i...',u,grad(wh)))*mask)),
                energy=err(float(np.real(np.conj(a)*R).sum()),-2*nu*Z),
                enstrophy=err(dot(w,wd),P-D),
                **{f'field_{name}':err(row[name],value) for name,value in
                   dict(E=E,Z=Z,P=P,D=D,Pdot=Pd,Ddot=Dd).items()})
    wg=grad(wh); wstr=inv(fft(sw)*mask)
    wtr=inv(-fft(np.einsum('j...,ij...->i...',u,wg))*mask)
    gad=grad(adv); sad=(gad+gad.swapaxes(0,1))/2
    gg=np.einsum('il...,lj...->ij...',g,g)
    s_def=inv(-fft((gg+gg.swapaxes(0,1))/2)*mask)
    s_tr=sad-s_def; s_pr=inv(k[:,None]*k[None]*ph)
    contraction=lambda x:dot(w,np.einsum('ij...,j...->i...',x,w))
    values=dict(U_stretch=2*dot(wstr,sw),U_transport=2*dot(wtr,sw)+contraction(s_tr),
                U_deform=contraction(s_def),U_pressure=contraction(s_pr),
                U_visc=2*nu*dot(lap,sw)+nu*contraction(inv(-q*fft(S))))
    values={key:value/(2*Z**3) for key,value in values.items()}
    for key,value in values.items():checks['signed_'+key]=err(row[key],value)
    total=sum(values.values())
    checks['signed_composite']=err(total,Pd/(2*Z**3))
    if observed is not None:
        checks.update({f'observed_{name}':err(x,y) for name,x,y in
                       zip(('u','omega','stretch','laplace_omega'),observed,(u,w,sw,lap))})
    require(all(math.isfinite(x) and x<=POLICY['max_relative_error'] for x in checks.values()),'NEMESIS physics mismatch: '+str(checks))
    r2=np.sum(w*w,axis=0); alpha=np.divide(np.sum(w*sw,axis=0),r2,out=np.zeros_like(r2),where=r2>0)
    positive=np.maximum(alpha,0); turning=np.sum(sw*sw,axis=0)-alpha**2*r2
    H=(P-D)/(2*Z**2); drive=(Pd-Dd)/(2*Z**3)
    mass=np.sum(abs(a)**2,axis=0); work=np.real(np.sum(np.conj(a)*N,axis=0))
    bands={}
    for cutoff in (2,4,6,8,10,12):
        band=(q>=cutoff**2)&mask
        Eband=float(mass[band].sum()/2); Zband=float((q*mass)[band].sum()/2)
        pi_z=float((q*work)[band].sum())
        loss_z=float(nu*(q*q*mass)[band].sum())
        bands[str(cutoff)]=dict(E=Eband,Z=Zband,Pi=float(work[band].sum()),D=2*nu*Zband,
            PiZ=pi_z,DZ=loss_z,netZ=pi_z-loss_z,active=bool(Eband>1e-10*E and Zband>1e-10*Z))
    checks.update(H=err(row['H'],H),Htau=err(row['Htau'],drive-4*H*H),G=err(row['G'],drive))
    require(all(math.isfinite(x) and x<=POLICY['max_relative_error'] for x in checks.values()),'NEMESIS normalized balance mismatch')
    edge=mask & (np.max(abs(k),axis=0)>=.8*np.max(abs(k[:,mask])))
    return dict(checks=checks,H=H,Htau=drive-4*H*H,R0=(Pd-Dd)/(2*Z)**2,
                Z=Z,E=E,P=P,D=D,bands=bands,
                tail_Z=float((q*mass)[edge].sum()/(2*Z)),
                adv_rate=float(np.max(np.sum(abs(u),axis=0))*u.shape[-1]/(2*np.pi)),
                visc_rate=float(nu*np.max(q[mask])),
                W3=float(np.mean(r2*positive**3)),W4=float(np.mean(r2*positive**4)),
                rotation=float(np.mean(r2*r2*positive**2)),turning=float(np.mean(np.maximum(turning,0))),
                concentration=float(np.mean(r2*r2)),joint_signed_U=total)
class Audit:
    def __init__(self,spec):
        require(set(spec)<={'case','n','nu','T','steps','seed','amplitude','d','snapshots'},'NEMESIS requires unforced velocity-only specification')
        require(spec['case'] in ('tg','mixed','random','jet','beltrami','shear','recovery'),'unsupported NS field')
        from fractions import Fraction
        require(type(spec['n']) is int and 12<=spec['n']<=96 and spec['n']%2==0 and
                type(spec['steps']) is int and 1<=spec['steps']<=10000 and
                type(spec['T']) in (int,float) and math.isfinite(spec['T']) and spec['T']>0,
                'invalid forward trajectory grid, time or steps')
        self.spec=dict(spec); self.nu=float(Fraction(spec['nu']))
        require(math.isfinite(self.nu) and self.nu>0,'nonpositive viscosity')
        self.rows=[]; self.modes=None; self.grid=grid(spec['n'])
        self.observer = Observer(spec, self.grid, self.nu, sys.modules[__name__])
    def add(self,a,k,q,mask,nu,row,observed=None):
        expected=len(self.rows)*self.spec['T']/self.spec['steps']
        require(len(self.rows)<=self.spec['steps'] and math.isfinite(row['t']) and row['t']>=0 and
                abs(row['t']-expected)<=1e-10*max(1.,self.spec['T']), 'invalid forward sample time')
        require(float(nu)==self.nu and a.shape==(3,self.spec['n'],self.spec['n'],self.spec['n']) and
                all(np.array_equal(x,y) for x,y in zip((k,q,mask),self.grid)), 'field grid or viscosity mismatch')
        if self.modes is None:
            require(err(a,initial(self.spec,k,q,mask))<=POLICY['initial_match_tolerance'],'initial velocity provenance')
            self.modes=modes(a,k)
        s=sample(a,k,q,mask,nu,row,observed)
        s['joint'] = self.observer.add(len(self.rows), a, row)
        self.rows.append(dict(t=float(row['t']),**s))
    def receipt(self):
        require(len(self.rows)==self.spec['steps']+1,'incomplete physics history')
        rows=self.rows
        peaks=[r['Z'] for r in rows]; peak=max(peaks); first=peaks[0]
        returns=[]; seen_negative=False
        for r in rows:
            if r['H']<0:seen_negative=True
            if r['H']>0 and seen_negative:returns.append(r['t'])
        refeeding=[dict(t=r['t'],band=k,netZ=b['netZ']) for r in rows if r['H']<=0
                   for k,b in r['bands'].items() if b['active'] and b['netZ']>0]
        events=dict(high_band_refeeding_during_global_decline=refeeding,
            last_H=rows[-1]['H'],peak_H=max(r['H'] for r in rows),
            peak_turning_t=max(rows,key=lambda r:r['turning'])['t'],
            peak_W3_t=max(rows,key=lambda r:r['W3'])['t'],
            delayed_response='SAMPLED_PRECEDENCE_ONLY',
            K_YOYO_signed_residual='NOT_EVALUATED')
        return dict(joint_policy=JOINT_POLICY, three_time=three_time(rows),
                    policy=POLICY['schema'],scope=POLICY['scope'],initial_modes=self.modes,
                    rows=rows,record_factor=peak/first,global_reactivation_times=returns,physical_observations=events,
                    verdict='SAMPLED_ONLY',regularity_R3='UNKNOWN',proof=False)

def matching_bands(reference, measured):
    return reference.keys()==measured.keys() and all(
        v['active'] is measured[k]['active'] and
        all(err(v[key],measured[k][key])<=POLICY['max_relative_error']
            for key in (*FIELDS,'netZ'))
        for k,v in reference.items())


def replay(path,spec,history,receipt):
    """Reconstruct the initial field and complete evolution; compare each row."""
    from fractions import Fraction
    require(receipt.get('spec_sha256')==sha(path/'spec.json') and
            receipt.get('history_sha256')==sha(path/'history.csv') and
            receipt.get('second_solver_sha256')==sha(path/'second_solver.json'),'physics provenance hashes')
    k,q,mask=grid(spec['n']); a=initial(spec,k,q,mask)
    nu=float(Fraction(spec['nu'])); h=spec['T']/spec['steps']
    audit=Audit(spec)
    for i,row in enumerate(history):
        audit.add(a,k,q,mask,nu,row)
        if i<spec['steps']: a=step(a,k,q,mask,nu,h)
    actual=audit.receipt()
    require(receipt['policy']==POLICY['schema'] and initial_match(actual['initial_modes'],receipt['initial_modes']),'physics receipt provenance')
    require(len(actual['rows'])==len(receipt['rows']),'physics replay length')
    joint_nhc.replay(JOINT_POLICY, receipt.get('joint_policy'))
    joint_nhc.replay(actual['three_time'], receipt.get('three_time'))
    for x,y in zip(actual['rows'],receipt['rows']):
        joint_nhc.replay(x['joint'], y.get('joint'))
        joint_nhc.verify_frame(y['joint'], y)
        require(all(err(x[key],y[key])<=1e-8 for key in x if key not in ('checks','bands','joint')),'same-field replay changed')
        require(matching_bands(x['bands'],y['bands']),'scale replay changed')
        require(set(x['checks'])|{'observed_u','observed_omega','observed_stretch','observed_laplace_omega'}==set(y['checks']) and
                all(math.isfinite(z) and z<=POLICY['max_relative_error'] for z in y['checks'].values()),'stored physics failure')
    return True

def candidates(folder,todo,reports,comparisons,queries,theory):
    """Classify actual evidence; no finite SAT result promotes to dynamics."""
    algebraic=[dict(kind='ALGEBARSKI PROTUPRIMJER',name=q['name'],scope=q['scope'])
               for q in queries if q['name'].startswith('lambda_') and q['core']['status']=='SAT']
    analytic=[]
    for f in theory['families']:
        for a in f['barriers']:
            if a['candidate']['status']=='CERTIFIED_COUNTEREXAMPLE':
                analytic.append(dict(kind='PROTUPRIMJER ANALITIČKOJ LEMI',d=f['d'],lambda_=a['lam'],
                                     scope='exact T3 initial derivative, pointwise barrier only'))
    from plan import read_stream
    def receipt(name):
        p=folder/name/'physics_first.json'
        return read(p) if p.is_file() else None
    def refined(base,tm,sp):
        if any(name not in todo or name not in reports for name in (base,tm,sp)):
            return None
        names=(base,tm,sp)
        if any(reports[x].get('warning') or reports[x].get('physics_first',{}).get('status')!='SAME_FIELD_CHECKED' for x in names):
            return None
        a,b,c=(todo[x] for x in names)
        identity=lambda s:{k:v for k,v in s.items() if k not in ('n','steps','snapshots')}
        if not (identity(a)==identity(b)==identity(c) and a['n']==b['n'] and b['steps']>a['steps']
                and c['n']>a['n'] and c['steps'] in (a['steps'],b['steps'])):return None
        rr=[receipt(x) for x in names]
        if any(reports[x]['physics_first'].get('receipt_sha256')!=sha(folder/x/'physics_first.json') for x in names if rr[names.index(x)] is not None):return None
        if any(r is None or r['policy']!=POLICY['schema'] for r in rr):return None
        if not all(initial_match(rr[0]['initial_modes'],r['initial_modes']) for r in rr[1:]):return None
        seq=[read_stream(folder/x) for x in names]
        if any(len(r['rows'])!=len(v) or any(err(x['H'],y['H'])>1e-8 or any(err(b['netZ'],y['bands'][k]['netZ'])>1e-8 or b['active']!=y['bands'][k]['active'] for k,b in x['bands'].items()) for x,y in zip(r['rows'],v)) for r,v in zip(rr,seq)):return None
        def verified():
            # No caller-supplied checklist earns a dynamic promotion.
            import csv
            for name,r in zip(names,rr):
                with (folder/name/'history.csv').open() as stream:
                    history=[{k:float(v) for k,v in row.items()} for row in csv.DictReader(stream)]
                replay(folder/name,todo[name],history,r)
        stride=[(len(v)-1)//(len(seq[0])-1) for v in seq]
        if any((len(v)-1)%(len(seq[0])-1) for v in seq):return None
        normalized=[[r for r in v[::k]] for v,k in zip(seq,stride)]
        if any(any(abs(x['t']-y['t'])>1e-10 for x,y in zip(normalized[0],v)) for v in normalized[1:]):return None
        # Both predicates are explicit finite numerical null claims.
        # Neither is a counterexample to global regularity or the full K/YOYO budget.
        margin=POLICY['witness_margin']; before=None
        for i,rs in enumerate(zip(*normalized)):
            if any(r['warning'] for r in rs):continue
            if all(r['H']<-margin for r in rs):before=rs[0]['t']
            for cutoff in rs[0]['bands']:
                bs=[r['bands'][cutoff] for r in rs]
                if all(r['H']<-margin for r in rs) and all(b['active'] and b['netZ']>margin for b in bs):
                    values=[b['netZ'] for b in bs]
                    if max(values)-min(values)<=POLICY['refinement_relative_tolerance']*max(values):
                        verified()
                        return dict(kind='DINAMIČKI OSTVARIV NS PROTUPRIMJER',scope='numerical projected periodic T3 only',
                                    claim='global enstrophy decline forbids positive net enstrophy refeeding above a fixed cutoff',
                                    witness=[rs[0]['t']],cutoff=cutoff,trajectories=[base,tm,sp],
                                    refinement=['time','space'],proof=False,K_YOYO_signed_residual='NOT_EVALUATED')
            if before is not None and all(r['H']>margin for r in rs):
                values=[r['H'] for r in rs]
                if max(values)-min(values)>POLICY['refinement_relative_tolerance']*max(abs(v) for v in values):continue
                verified()
                return dict(kind='DINAMIČKI OSTVARIV NS PROTUPRIMJER',scope='numerical projected periodic T3 only',
                            claim='H<0 remains nonpositive',witness=[before,rs[0]['t']],trajectories=[base,tm,sp],
                            refinement=['time','space'],proof=False,K_YOYO_signed_residual='NOT_EVALUATED')
        return None
    analytic.extend(dict(kind='PROTUPRIMJER ANALITIČKOJ LEMI',name=q['name'],
                         scope='exact T3 initial derivative: H=0,Hdot>0 excludes invariant nonpositive H')
                    for q in queries if q['name']=='balance' and q['core']['status']=='SAT')
    dyn=[]; unresolved=[]
    groups=[('coarse','half_dt','fine')]+[(name,name+'_time',name+'_space') for name in todo if name.startswith('stress_') and not name.endswith(('_space','_time'))]
    for base,tm,sp in groups:
        d=refined(base,tm,sp)
        if d:dyn.append(d)
        else:unresolved.append(dict(case=base,status='UNRESOLVED_OR_NO_REPLICATED_VIOLATION',required=['time','space','same-field','observed violation']))
    return dict(policy=POLICY,algebraic=algebraic,analytic=analytic,dynamic=dyn,unresolved=unresolved,
                singularity=dict(kind='KANDIDAT SINGULARNOSTI',status='NOT_CERTIFIED',proof=False),
                scope='RESEARCH_ONLY',proof=False)
