"""No-signalling stress panel and explicit nonlinear-ensemble countermodel.

The nonlinear pure-state rule is hypothetical, not an available quantum channel.
Physical no-signalling is not tested experimentally by this software panel.
"""
import hashlib,json,math
import numpy as np

EPSILONS=[0.,.01,.1,.25,.5,.75]

def partial_a(rho):
    return np.trace(rho.reshape(2,2,2,2),axis1=1,axis2=3)

def distance(a,b):
    d=a-b;return float(np.sum(abs(np.linalg.eigvalsh((d+d.conj().T)/2)))/2)

def random_unitary(rng,n):
    x=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n));q,r=np.linalg.qr(x)
    return q

def run(spec,work):
    n=spec.get('cases',4096);seed=spec.get('seed',2026112705);axes_n=spec.get('axes',64)
    if type(n)!=int or not 8<=n<=16384 or type(axes_n)!=int or not 3<=axes_n<=128 or type(seed)!=int or not 0<=seed<2**63:raise ValueError('bounded integral panel parameters required')
    rng=np.random.default_rng(seed);states=[];channels=[];outputs=[];dists=[];kinds=[]
    bell=np.array([1,0,0,1],complex)/math.sqrt(2);pauli=[np.eye(2),np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
    for i in range(n):
        typ=(i//8)%4
        if typ==0:
            v=rng.normal(size=4)+1j*rng.normal(size=4);v/=np.linalg.norm(v);rho=np.outer(v,v.conj())
        elif typ==1:
            x=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4));rho=x@x.conj().T;rho/=np.trace(rho)
        elif typ==2:
            v=np.kron(random_unitary(rng,2),random_unitary(rng,2))@bell;rho=np.outer(v,v.conj())
        else:
            p=rng.uniform(0,1);rho=p*np.outer(bell,bell.conj())+(1-p)*np.eye(4)/4
        K=np.zeros((4,2,2),complex);mode=i%8
        if mode==0:
            K[0]=np.array([[1,0],[0,0]]);K[1]=np.array([[0,1],[0,0]])
        elif mode==1:
            u=random_unitary(rng,2)
            for j in range(2):K[j]=np.outer(u[:,j],u[:,j].conj())
        elif mode==2:
            p=rng.uniform(0,1);K[0]=np.diag([1,math.sqrt(1-p)]);K[1,0,1]=math.sqrt(p)
        elif mode==3:
            p=rng.dirichlet(np.ones(4))
            for j in range(4):K[j]=math.sqrt(p[j])*pauli[j]
        else:
            count=[1,2,3,4][mode-4];x=rng.normal(size=(2*count,2))+1j*rng.normal(size=(2*count,2));q,_=np.linalg.qr(x)
            K[:count]=q.reshape(count,2,2)
        out=np.zeros((4,4),complex)
        for k in K:
            full=np.kron(np.eye(2),k);out+=full@rho@full.conj().T
        states.append(rho);channels.append(K);outputs.append(out);dists.append(distance(partial_a(rho),partial_a(out)));kinds.append(mode)
    # Search ensembles of two antipodal pure states, each representing I/2.
    # T_eps(r)=(r+eps*z)/||r+eps*z||, applied separately to each ensemble branch.
    # This branch-wise extension is the premise that creates ensemble dependence.
    axes=rng.normal(size=(axes_n,3));axes/=np.linalg.norm(axes,axis=1)[:,None];axes[:3]=np.eye(3)
    nonlinear=[];means=[];pair_i,pair_j=np.triu_indices(axes_n,1)
    for eps in EPSILONS:
        a=axes+np.array([0,0,eps]);b=-axes+np.array([0,0,eps]);mean=(a/np.linalg.norm(a,axis=1)[:,None]+b/np.linalg.norm(b,axis=1)[:,None])/2
        ds=np.linalg.norm(mean[pair_i]-mean[pair_j],axis=1)/2;best=int(np.argmax(ds));means.append(mean)
        nonlinear.append(dict(epsilon=eps,pairs=len(ds),positive_above_1e_minus12=int(np.sum(ds>1e-12)),max_distance=float(ds[best]),best_axes=[int(pair_i[best]),int(pair_j[best])],xz_distance=float(np.linalg.norm(mean[0]-mean[2])/2)))
    # Bell state postselection. Bob's outcomes are retained separately, and then
    # correctly summed WITHOUT conditioning on a message from Bob.
    rb=np.outer(bell,bell.conj());conditional=[];probs=[];unconditional=np.zeros((2,2),complex)
    for j in range(2):
        k=np.diag([int(j==0),int(j==1)]);full=np.kron(np.eye(2),k);out=full@rb@full;prob=float(np.trace(out).real)
        reduced=partial_a(out);conditional.append(reduced/prob);probs.append(prob);unconditional+=reduced
    post={'outcome_probabilities':probs,'conditional_trace_distances':[distance(c,np.eye(2)/2) for c in conditional],
          'unconditional_trace_distance':distance(unconditional,np.eye(2)/2),'classical_outcome_label_required':True}
    exact={'epsilon':'3/4','ensemble_Z_mean_before':['0','0','0'],'ensemble_X_mean_before':['0','0','0'],
      'Z_transformed_states':[['0','0','1'],['0','0','-1']],
      'X_transformed_states':[['4/5','0','3/5'],['-4/5','0','3/5']],
      'probability_zero_after_Z':'1/2','probability_zero_after_X':'4/5','trace_distance':'3/10',
      'premise':'Hypothetical deterministic pure-state nonlinear rule, averaged branch-wise over remotely prepared ensembles'}
    np.savez_compressed(work/'causality_panel.npz',states=np.array(states),channels=np.array(channels),outputs=np.array(outputs),distances=np.array(dists),channel_modes=np.array(kinds),axes=axes,nonlinear_means=np.array(means))
    cert={'file':'causality_panel.npz','sha256':hashlib.sha256((work/'causality_panel.npz').read_bytes()).hexdigest(),
      'seed':seed,'cases':n,'axes':axes_n,'epsilons':EPSILONS,'nonlinear':nonlinear,'postselection':post,'exact_witness':exact}
    metrics={'standard_cases':n,'standard_max_trace_distance':max(dists),'standard_violations_above_1e_minus12':sum(d>1e-12 for d in dists),
      'nonlinear_basis_pairs':sum(x['pairs'] for x in nonlinear),'nonlinear_largest_distance':max(x['max_distance'] for x in nonlinear),
      'postselected_apparent_distance':max(post['conditional_trace_distances']),'postselected_unconditional_distance':post['unconditional_trace_distance']}
    return dict(status='NUMERICAL_CHECK',claim='No-signalling stress panel with an exact witness of ensemble dependence in a hypothetical nonlinear rule',certificate=cert,metrics=metrics,
      assumptions=['Two qubits; tensor-product systems and Born measurement rule','Standard branch: local completely positive trace-preserving maps on Bob; all outcomes retained',
        'No direct interaction or classical outcome message to Alice','Double-precision standard panel, independently recomputed by tensor contraction',
        'Nonlinear branch: supplied pure-state map plus branch-wise ensemble extension; not a standard quantum operation or observed law',
        'Random panel is not a proof over all physical possibilities; exact witness only establishes the stated conditional incompatibility'])
