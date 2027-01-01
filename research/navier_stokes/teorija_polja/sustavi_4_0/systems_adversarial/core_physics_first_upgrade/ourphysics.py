"""Test the unmodified CORE 0.41.26 discovery on DRNAS oblique full 3D fields.
The new feature experiment is separate, not a change to the native CORE.
"""
import argparse,json,os,sys,time
from pathlib import Path
for e in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[e]='1'
import numpy as np
from scipy import fft
REPO=Path(os.environ.get("DRNAS_REPO","/tmp/drnas_core_discovery"))
ENGINE=REPO/"research/navier_stokes/teorija_polja/ns_research/engine"
sys.path.insert(0,str(ENGINE));sys.path.insert(0,str(REPO/"runtime/core/integration"))
from fluid3d import discovery
from fluid3d.core import Field,real,sym,curl
import physics_first as physics
def dot(a,b):return float(np.mean(np.sum(a*b,axis=0)))
def vpoint(a,k,x):return np.einsum("iabc,abc->i",a,np.exp(1j*np.einsum("iabc,i->abc",k,x))).real
def initial(n,eps,k,q,mask):
    x,y,z=np.meshgrid(*[2*np.pi*np.arange(n)/n]*3,indexing='ij')
    X=x+y+z;Y=x-y;Z=x+y-2*z
    E=np.array([[1,1,1],[1,-1,0],[1,1,-2]],float)/np.sqrt([3,2,6])[:,None]
    u=np.einsum("ji,j...->i...",E,np.array([np.sin(Y)+eps*np.cos(Z),eps*(np.sin(X)+np.sin(Z)),np.sin(X)]))
    a=physics.project(physics.fft(u),k,q,mask);a[:,0,0,0]=0
    return a
def step(a,x,k,q,mask,nu,h):
    r=physics.rhs(a,k,q,mask,nu);v0=vpoint(a,k,x)
    b=a+.5*h*r;v1=vpoint(b,k,x+.5*h*v0);b1=physics.rhs(b,k,q,mask,nu)
    c=a+.5*h*b1;v2=vpoint(c,k,x+.5*h*v1);c1=physics.rhs(c,k,q,mask,nu)
    d=a+h*c1;v3=vpoint(d,k,x+h*v2);d1=physics.rhs(d,k,q,mask,nu)
    return physics.project(a+h*(r+2*b1+2*c1+d1)/6,k,q,mask),(x+h*(v0+2*v1+2*v2+v3)/6)%(2*np.pi)
def row(a,k,q,mask,nu,field,particle,t,h):
    joint=field.observe(a,k,nu,particle)
    u=physics.inv(a);wh=1j*physics.cross(k,a);w=physics.inv(wh);R=physics.rhs(a,k,q,mask,nu);wd=physics.inv(1j*physics.cross(k,R))
    grad=lambda x:physics.inv(1j*x[:,None]*k[None])
    A=grad(a);S=(A+A.swapaxes(0,1))*.5;Sd=grad(R);Sd=(Sd+Sd.swapaxes(0,1))*.5;Sw=np.einsum('ij...,j...->i...',S,w)
    Z=dot(w,w)/2;E=dot(u,u)/2;P=dot(w,Sw);D=float(nu*np.sum(q*abs(wh)**2));Pd=2*dot(wd,Sw)+dot(w,np.einsum('ij...,j...->i...',Sd,w))
    Dd=float(2*nu*np.real(np.sum(q*np.conj(wh)*(1j*physics.cross(k,R)))))
    H=(P-D)/(2*Z**2);Htau=(Pd-Dd)/(2*Z**3)-4*H*H;wscale=np.sqrt(2*Z)
    # Independent momentum/Poisson and the two physical scalar budgets.
    adv=-physics.fft(np.einsum('j...,ij...->i...',u,A))*mask
    qq=physics.fft(np.einsum('ij...,ji...->...',A,A))*mask;qq[0,0,0]=0
    ph=qq/np.where(q,q,1)
    N=R+nu*q*a
    checks=dict(energy=abs(float(np.real(np.conj(a)*R).sum())+2*nu*Z),
                enstrophy=abs(dot(w,wd)-P+D),pressure_momentum=physics.err(N,adv-1j*k*ph),
                Z=physics.err(Z,joint['Z']),E=physics.err(E,joint['E']),P=physics.err(P,joint['P']),
                poisson=joint['poisson_error'],trace=joint['trace_error'])
    # Additional DRNAS geometry features, no future information.
    ah=field.pad(a);AA=real(1j*ah[:,None]*field.k)
    SS=sym(AA);ww=curl(AA);m=np.sum(ww*ww,axis=0);rr=np.sqrt(np.sum(AA*AA,axis=(0,1)))
    lam=np.linalg.eigvalsh(np.moveaxis(SS,(0,1),(-2,-1)))[...,-1]
    PP=np.einsum('i...,ij...,j...->...',ww,SS,ww)
    gap_shape=2*(lam-rr/np.sqrt(6))**2*(lam+2*rr/np.sqrt(6))
    gap_align=(lam*m-PP)/2
    checks['geometry_deficit']=abs(float((2/(3*np.sqrt(6)))*np.mean(rr**3)-np.mean(gap_shape)-np.mean(gap_align))-P)
    gram=np.array(joint['gram']);pidx=[0,1,3];pressure_drive2=float(gram[np.ix_(pidx,pidx)].sum()/wscale**6)
    peak=joint['peak'];mat=joint['material'];migration=(peak['alpha']-mat['alpha'])/wscale if peak['alpha'] is not None and mat['alpha'] is not None else 0.
    extra=dict(shape_gap=float(gap_shape.mean()/wscale**3),alignment_gap=float(gap_align.mean()/wscale**3),viscous_rate=float(D/wscale**3),pressure_drive2=pressure_drive2,material_peak_difference=float(migration))
    tail=mask&(np.max(abs(k),axis=0)>=.8*np.max(abs(k[:,mask])))
    tailz=float(np.sum((q*np.sum(abs(a)**2,axis=0))[tail])/(2*Z))
    cfl=float(h*k.shape[-1]*np.max(abs(u).sum(axis=0))/(2*np.pi))
    # Compact but complete fields required by original discovery.features.
    j={key:joint[key] for key in ('Z','P','Q','E','overlap','total_work','work','helicity','principal')}
    return dict(t=t,Z=Z,P=P,D=D,H=H,Htau=Htau,E=E,joint=j,extra=extra,checks=checks,tail_Z=tailz,cfl=cfl,visc_cfl=float(h*nu*q[mask].max()),peak=peak,material=mat)
def run(n,eps,nu,steps,T,out):
    k,q,mask=physics.grid(n);a=initial(n,eps,k,q,mask);field=Field(n);h=T/steps
    j=field.observe(a,k,nu,None);particle=np.array(j['peak']['x']);rows=[];start=time.time()
    for i in range(steps+1):
        rows.append(row(a,k,q,mask,nu,field,particle,i*h,h))
        if i%10==0 or i==steps:
            print(n,eps,nu,i,steps,"Z/Z0",rows[-1]['Z']/rows[0]['Z'],"seconds",time.time()-start,flush=True)
        if i<steps:a,particle=step(a,particle,k,q,mask,nu,h)
    data=dict(n=n,eps=eps,nu=nu,steps=steps,T=T,initial_modes=physics.modes(initial(n,eps,k,q,mask),k),rows=rows)
    Path(out).write_text(json.dumps(data,separators=(',',':'),allow_nan=False)+"\n")
    return data
def add_features(rows,variant):
    xx,y=discovery.intervals(rows)
    if variant in ("geometry","geometry_plus"):
        names=['shape_gap','alignment_gap','viscous_rate']
        if variant=="geometry_plus":names+=['pressure_drive2','material_peak_difference']
        xx.update({n:np.array([r['extra'][n] for r in rows[:-1]]) for n in names})
    return xx,y
def train(rows,variant):
    cut=3*(len(rows)-1)//5
    return discovery.synthesize(*add_features(rows[:cut+1],variant))
def evaluate(frozen,rows,variant):
    xx,y=add_features(rows,variant);norm=np.linalg.norm(y)
    if norm<discovery.EPS:return dict(status='NO_SIGNAL',intervals=len(y))
    rhs=np.array([r['Z']*(r['Htau']+4*r['H']**2)/2 for r in rows[:-1]])
    checks={}
    for fam,model in frozen['models'].items():
        pred=discovery.predict(model,xx);err=float(np.linalg.norm(pred-y)/norm)
        misses=np.flatnonzero((y*pred<0)&(abs(y)>discovery.EPS)&(abs(pred)>discovery.EPS))
        witness=None
        if len(misses):
            i=int(misses[0]);witness=dict(start=rows[i]['t'],end=rows[i+1]['t'],observed=float(y[i]),predicted=float(pred[i]))
        checks[fam]=dict(relative_l2=err,first_opposite_sign=witness,first_prediction=float(pred[0]),status='CONTRADICTED' if witness or err>discovery.LIMIT else 'WITHIN_TOLERANCE')
    return dict(status='EVALUATED',intervals=len(y),first_observed=float(y[0]),rhs_relative_l2=float(np.linalg.norm(rhs-y)/norm),models=checks)
def warnings(rows):
    err=max(max(r['checks'].values()) for r in rows);tail=max(r['tail_Z'] for r in rows);cfl=max(r['cfl'] for r in rows);visc=max(r['visc_cfl'] for r in rows)
    # Same conservative public CORE thresholds; explicit tail caution >=1%.
    w=[]
    if err>1e-8:w.append("PHYSICS_RESIDUAL")
    if tail>.01:w.append("SPECTRAL_TAIL_CAUTION")
    if tail>.05:w.append("SPECTRAL_TAIL")
    if cfl>.5:w.append("ADV_CFL")
    if visc>2:w.append("VISC_CFL")
    return w,dict(error=err,max_tail=tail,adv_cfl=cfl,visc_cfl=visc)
def assess(folder):
    folder=Path(folder);groups={}
    for group in ('base','strong','visc'):
        data={}
        for role in ('base','time','space'):
            p=folder/f'{group}_{role}.json'
            if p.exists():data[role]=json.loads(p.read_bytes())
        if data:groups[group]=data
    assert 'base' in groups
    output=dict(scope='periodic full 3DNS numerical Galerkin replay',core_version='0.41.26',groups={},models={})
    for group,g in groups.items():
        data={role:v['rows'] if role=='base' else v['rows'][::2] for role,v in g.items()}
        for rr in data.values():assert np.allclose([r['t'] for r in rr],[r['t'] for r in data['base']])
        for role,v in g.items():assert physics.initial_match(g['base']['initial_modes'],v['initial_modes'])
        quality={role:warnings(g[role]['rows']) for role in data}
        out=dict(quality=quality,initial_E=data['base'][0]['E'],Z0=data['base'][0]['Z'],Zratio={k:v[-1]['Z']/v[0]['Z'] for k,v in data.items()},response_errors={})
        for role,rr in data.items():
            ref=discovery.response(data['base']);e=float(np.linalg.norm(discovery.response(rr)-ref)/max(discovery.EPS,np.linalg.norm(ref)))
            out['response_errors'][role]=e
            if e>.05:quality[role][0].append("ACCELERATION_MISMATCH")
        output['groups'][group]=out
    for variant in ('native','geometry','geometry_plus'):
        frozen=train(groups['base']['base']['rows'],variant)
        info=dict(frozen=frozen,checks={})
        if frozen is None:output['models'][variant]=info;continue
        for group,g in groups.items():
            data={role:v['rows'] if role=='base' else v['rows'][::2] for role,v in g.items()}
            if group=='base':data={role:r[frozen['split']:] for role,r in data.items()}
            checks={role:evaluate(frozen,r,variant) for role,r in data.items()}
            warn={role:output['groups'][group]['quality'][role][0] for role in data}
            info['checks'][group]=dict(checks=checks,verdict=discovery.verdict(checks,warn))
        output['models'][variant]=info
    (folder/'summary.json').write_text(json.dumps(output,indent=2,allow_nan=False)+'\n')
    print(json.dumps(output,indent=2,allow_nan=False))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument('--n',type=int,default=24);p.add_argument('--eps',type=float,default=.002);p.add_argument('--nu',type=float,default=1e-5);p.add_argument('--T',type=float,default=1.4);p.add_argument('--steps',type=int,default=40);p.add_argument('--out');p.add_argument('--assess');a=p.parse_args()
    if a.assess:assess(a.assess)
    else:run(a.n,a.eps,a.nu,a.steps,a.T,a.out)
