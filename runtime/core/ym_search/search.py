"""Adaptive operator search and native CORE checks of fitted quadratic forms."""
import itertools
import json
import sys
from fractions import Fraction
from pathlib import Path
import numpy as np
from scipy.linalg import eigh, qr

ROOT = Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent))
from run import run

NAMES = ["character_1","character_2","character_3","character_4",
         "pair_distance_1","pair_distance_2","pair_distance_3","mixed_cubic_pair"]

def load(L,start):
    rows=np.loadtxt(ROOT/f'L{L}_{start}.csv',delimiter=',')
    assert rows.shape==(64,192)
    return rows.reshape(-1,4,3,8,8).mean(axis=1)

def energy(a,coeff,channel):
    S=a[...,channel,:,:]
    D=a[...,2,:,:]
    return np.einsum('i,...ij,j->...',coeff,D,coeff)/np.einsum('i,...ij,j->...',coeff,S,coeff)

def optimize(mean,channel,selected):
    S=mean[channel][np.ix_(selected,selected)]
    D=mean[2][np.ix_(selected,selected)]
    scale=np.sqrt(np.diag(S))
    if np.min(scale)<1e-7:
        return None
    scaled=S/np.outer(scale,scale)
    if np.linalg.eigvalsh(scaled)[0]<1e-7:
        return None
    val,vec=eigh(D/np.outer(scale,scale),scaled,subset_by_index=(0,0))
    coeff=np.zeros(8)
    coeff[selected]=vec[:,0]/scale
    coeff/=np.max(np.abs(coeff))
    return float(val[0]),coeff

def estimate(blocks,coeff,channel):
    n=len(blocks)
    m=blocks.mean(axis=0)
    loo=(n*m-blocks)/(n-1)
    return float(energy(m,coeff,channel)),float(energy(loo,coeff,channel).std()*np.sqrt(n-1))

def prove(matrix,label):
    q=[[Fraction(round(float(x)*10**9),10**9) for x in row] for row in matrix]
    path=ROOT/'certificates'/f'{label}.op'
    cert=path.with_suffix('.cert')
    path.parent.mkdir(exist_ok=True)
    path.write_text(f'p op pd {len(q)}\n'+'\n'.join(' '.join(map(str,row)) for row in q)+'\n')
    if cert.exists():
        from operator_verify import verify
        result=verify(path,cert)
        return dict(status='PROVED',audit=result,certificate='OPERATOR_EXACT',reused_certificate=True)
    return run(path,cert,5,audit_seconds=20)

def find_candidate(train,channel):
    mean=train.mean(axis=0)
    candidates=[]
    for size in range(1,9):
        for selected in itertools.combinations(range(8),size):
            answer=optimize(mean,channel,list(selected))
            if answer is not None:
                value,coeff=answer
                candidates.append((value,selected,coeff))
    best=min(v[0] for v in candidates)
    # Prefer a small reproducible expression if within 0.2% of the full optimum.
    chosen=min((v for v in candidates if v[0]<=best*1.002),
               key=lambda x:(len(x[1]),x[0]))
    return chosen,len(candidates),best

def controls():
    # Weak mode has only 0.01% signal in the first operator.
    heavy=np.array([1.,1.])
    weak=np.array([.01,.2])
    S=np.outer(heavy,heavy)+np.outer(weak,weak)
    D=3*np.outer(heavy,heavy)+.02*np.outer(weak,weak)
    ev,v=eigh(D,S)
    assert abs(ev[0]-.02)<1e-10
    witness=np.array([1.,-1.])
    assert abs((witness@D@witness)/(witness@S@witness)-.02)<1e-12
    positive=.1*(witness@S@witness)-(witness@D@witness)
    result=prove(np.array([[positive]]),'hidden_mode_below_point1')
    # Dense masses on dyadic levels, with normalized positive weights.
    # A separate accumulation example has a controllable low-energy direction.
    signal=np.outer(weak,weak)
    mixed_D=3*np.outer(heavy,heavy)
    normalization=sum(2.**-j for j in range(1,49))
    effective=sum(2.**-j/j for j in range(1,49))/normalization
    mixed_D+=effective*signal
    found=eigh(mixed_D,S,eigvals_only=True)[0]
    assert abs(found-effective)<1e-10
    dense_mean=0.
    dense_weight=0.
    for level in range(1,13):
        masses=np.arange(1,2**level,2)/2**level
        dense_mean+=2.**-level*float(masses.mean())
        dense_weight+=2.**-level
    dense_energy=dense_mean/dense_weight
    assert abs(dense_energy-.5)<1e-14
    # An operator with identical overlaps to all members measures a weighted
    # energy even when the family contains arbitrarily small energies.
    dense_recovered=eigh(3*np.outer(heavy,heavy)+dense_energy*signal,S,eigvals_only=True)[0]
    assert abs(dense_recovered-.5)<1e-10
    return dict(dense_weighted_energy=float(dense_recovered),single_operator=float(D[0,0]/S[0,0]),recovered=float(ev[0]),
                exact_CORE=result,tower_weighted_energy=float(found),
                dense_or_tower_gap_inference="undetermined_from_first_moment")

def main():
    output={'core_commit':'5725ee74c96b412574c41eded81d7dffec86fc62',
            'status':'NO_CONTINUUM_CERTIFICATE','controls':controls(),'runs':[]}
    for L in (4,8,12):
        chains=[load(L,s) for s in ('cold','hot')]
        for channel,label in enumerate(('line','packed')):
            for train_index in range(2):
                train=chains[train_index];test=chains[1-train_index]
                (value,selected,coeff),count,best=find_candidate(train,channel)
                held,se=estimate(test,coeff,channel)
                base=np.eye(8)[0]
                baseline,base_se=estimate(test,base,channel)
                n=len(test)
                m=test.mean(axis=0)
                loo=(n*m-test)/(n-1)
                difference=energy(loo,base,channel)-energy(loo,coeff,channel)
                difference_se=float(difference.std()*np.sqrt(n-1))
                # Fixed independent columns selected from training only.
                mean=train.mean(axis=0)
                S=mean[channel]
                _,R,piv=qr(S,pivoting=True)
                rank=int(np.count_nonzero(np.abs(np.diag(R))>1e-7*np.abs(R[0,0])))
                active=list(sorted(piv[:rank]))
                checked=[]
                for bound in (1.,2.5):
                    empirical=test.mean(axis=0)
                    matrix=empirical[2]-bound*empirical[channel]
                    result=prove(matrix[np.ix_(active,active)],f'L{L}_{label}_fold{train_index}_bound{bound}')
                    checked.append({'threshold':bound,'result':result})
                row=dict(L=L,channel=label,train_start=('cold','hot')[train_index],
                         subsets_tested=count,selected=[NAMES[i] for i in selected],
                         coefficients=coeff.tolist(),training_energy=value,full_best=best,
                         heldout_energy=held,conditional_se=se,baseline=baseline,baseline_se=base_se,
                         improvement_percent=100*(baseline-held)/baseline,paired_improvement_se=difference_se,
                         matrix_checks=checked,verified_rank=rank)
                output['runs'].append(row)
                print('SEARCH',L,label,train_index,len(selected),held,se,flush=True,file=sys.stderr)
    (ROOT/'results.json').write_text(json.dumps(output,indent=2))
if __name__=='__main__':
    main()
