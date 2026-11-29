"""Independent contraction-based replay and rational nonlinear witness check."""
import hashlib,math
from fractions import Fraction as F
import numpy as np

def witness_valid(c):
    if c['epsilon']!='3/4':return False
    eps=F(c['epsilon']);out=[]
    for x,y,z in [(0,0,1),(0,0,-1),(1,0,0),(-1,0,0)]:
        v=[F(x),F(y),F(z)+eps];square=sum(a*a for a in v)
        nr,dr=math.isqrt(square.numerator),math.isqrt(square.denominator)
        if nr*nr!=square.numerator or dr*dr!=square.denominator:return False
        norm=F(nr,dr);out.append([a/norm for a in v])
    mean_z=[(a+b)/2 for a,b in zip(out[0],out[1])];mean_x=[(a+b)/2 for a,b in zip(out[2],out[3])]
    return (c['ensemble_Z_mean_before']==c['ensemble_X_mean_before']==['0']*3 and
      c['Z_transformed_states']==[[str(v) for v in p] for p in out[:2]] and
      c['X_transformed_states']==[[str(v) for v in p] for p in out[2:]] and
      F(c['probability_zero_after_Z'])==(1+mean_z[2])/2 and F(c['probability_zero_after_X'])==(1+mean_x[2])/2 and
      mean_z[:2]==mean_x[:2]==[F(0),F(0)] and F(c['trace_distance'])==abs(mean_x[2]-mean_z[2])/2)

def check(spec,result,work):
    c=result['certificate'];p=work/c['file'];z=np.load(p,allow_pickle=False);checks=[]
    n=spec.get('cases',4096);na=spec.get('axes',64);seed=spec.get('seed',2026112705);rho=z['states'];K=z['channels'];claimed=z['outputs']
    checks += [c['cases']==n,c['axes']==na,c['seed']==seed,hashlib.sha256(p.read_bytes()).hexdigest()==c['sha256'],result['status']=='NUMERICAL_CHECK',rho.shape==(n,4,4),K.shape==(n,4,2,2)]
    # Indices: n=case, a/c=Alice, b/d=Bob input, e/f=Bob output, k=Kraus.
    recomputed=np.einsum('nkeb,nabcd,nkfd->naecf',K,rho.reshape(n,2,2,2,2),K.conj(),optimize=True).reshape(n,4,4)
    completeness=np.einsum('nkeb,nked->nbd',K.conj(),K,optimize=True)
    ra=rho[:,::2,::2]+rho[:,1::2,1::2];rb=recomputed[:,::2,::2]+recomputed[:,1::2,1::2]
    delta=rb-ra;dist=np.sum(abs(np.linalg.eigvalsh((delta+delta.conj().transpose(0,2,1))/2)),axis=1)/2
    checks += [np.max(abs(completeness-np.eye(2)))<1e-12,np.max(abs(recomputed-claimed))<1e-12,np.max(abs(dist-z['distances']))<1e-13,
      np.max(abs(rho-rho.conj().transpose(0,2,1)))<1e-12,np.min(np.linalg.eigvalsh(rho))>-1e-12,
      np.max(abs(np.trace(rho,axis1=1,axis2=2)-1))<1e-12,np.min(np.linalg.eigvalsh(recomputed))>-1e-12,np.max(dist)<1e-12]
    axes=z['axes'];checks += [axes.shape==(na,3),np.max(abs(np.linalg.norm(axes,axis=1)-1))<1e-12,np.array_equal(axes[:3],np.eye(3)),c['epsilons']==[0.,.01,.1,.25,.5,.75]]
    scan=[]
    for ei,eps in enumerate(c['epsilons']):
        # Analytic norm of the shifted unit Bloch vector, independent of stored means.
        plus=np.sqrt(1+eps*eps+2*eps*axes[:,2]);minus=np.sqrt(1+eps*eps-2*eps*axes[:,2]);mean=np.zeros_like(axes)
        mean[:,:2]=axes[:,:2]*(1/plus-1/minus)[:,None]/2
        mean[:,2]=((axes[:,2]+eps)/plus+(-axes[:,2]+eps)/minus)/2
        ii,jj=np.triu_indices(na,1);ds=np.linalg.norm(mean[ii]-mean[jj],axis=1)/2;idx=int(np.argmax(ds));row=c['nonlinear'][ei]
        checks += [np.max(abs(mean-z['nonlinear_means'][ei]))<1e-12,row['epsilon']==eps,row['pairs']==len(ds),row['positive_above_1e_minus12']==int(np.sum(ds>1e-12)),
          abs(row['max_distance']-float(ds[idx]))<1e-12,abs(row['xz_distance']-abs(eps)/(2*math.sqrt(1+eps*eps)))<1e-12]
        i,j=row['best_axes'];checks.append(0<=i<j<na and abs(np.linalg.norm(mean[i]-mean[j])/2-row['max_distance'])<1e-12);scan.append(float(ds[idx]))
    post=c['postselection'];checks += [np.max(abs(np.array(post['outcome_probabilities'])-.5))<1e-12,np.max(abs(np.array(post['conditional_trace_distances'])-.5))<1e-12,post['unconditional_trace_distance']<1e-12,post['classical_outcome_label_required'] is True,witness_valid(c['exact_witness'])]
    m=result['metrics'];checks += [m['standard_cases']==n,abs(m['standard_max_trace_distance']-max(dist))<1e-13,m['standard_violations_above_1e_minus12']==int(np.sum(dist>1e-12)),m['nonlinear_basis_pairs']==len(scan)*na*(na-1)//2,abs(m['nonlinear_largest_distance']-max(scan))<1e-12,abs(m['postselected_apparent_distance']-.5)<1e-12,m['postselected_unconditional_distance']<1e-12]
    # Additional high-precision replay of the exact X/Z test at the smallest deformation.
    import mpmath as mp
    with mp.workdps(60):
        q=mp.mpf(1)/100;d=q/(2*mp.sqrt(1+q*q));checks.append(abs(float(d)-c['nonlinear'][1]['xz_distance'])<1e-14)
    return dict(accepted=bool(all(checks)),checks=len(checks),failed_indices=[i for i,x in enumerate(checks) if not x],
      scope='Independent tensor contraction on saved panel, exact Fraction witness, 60-digit analytic control; conditional mathematics, not laboratory evidence')
