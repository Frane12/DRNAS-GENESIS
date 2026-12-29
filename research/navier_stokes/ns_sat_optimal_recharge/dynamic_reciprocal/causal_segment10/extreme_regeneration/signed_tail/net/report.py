"""Reproduce the two-term cut sums, affine maximum tests and controls."""
from pathlib import Path
import csv
import gzip
import numpy as np
from sweep import HERE, CASES, LANES, save


def read(name):
    file=HERE/(name+'.csv')
    if file.exists():
        return file.open()
    return gzip.open(str(file)+'.gz','rt')


def subset(name,case):
    with read(name) as f:
        rows=[{k:float(v) if k not in ('case','lane') else v for k,v in row.items()}
                for row in csv.DictReader(f) if row['case']==case]
    for r in rows:
        r['open_remainder']=r['remaining_sum']-r['B_H']-r['P_m']
        r['paid_total']=r['N_Pi']+r['D_paid']+r['J_xi']
    return rows


def summary(rows, name, case):
    n=len(rows)//7
    assert len(rows)==7*n+1
    def a(k):
        return np.array([r[k] for r in rows])
    assert np.all(np.diff(a('T'))>0)
    assert np.max(a('psi_D_upper_y'))<1 and np.max(a('psi_upper_y'))<1
    assert np.max(a('K1_sample'))<5.e7
    assert np.max(np.abs(a('energy_defect')))<1e-12
    assert np.min(a('D_start'))>=0 and np.all(a('D_end')<=a('T')+1e-12)
    assert np.all(a('D_end')>=a('D_start')-1e-12)
    np.testing.assert_allclose(a('raw_sum'),a('D_G')+a('N_A'),atol=2e-13)
    np.testing.assert_allclose(a('target'),a('D_target')+a('N_target'),atol=2e-13)
    np.testing.assert_allclose(a('target_from_C'),a('raw_sum')+a('J_xi')+
                               a('H_initial')-a('B_H')-a('P_m'),atol=2e-13)
    np.testing.assert_allclose(a('raw_sum')+a('reclass_defect'),
                               a('remaining_sum')+a('N_Pi')+a('D_paid'),atol=2e-12)
    np.testing.assert_allclose(a('A_integral'),a('Pi_all')+a('A_negative_all'),atol=3e-12)
    np.testing.assert_allclose(a('raw_sum')+a('J_xi'),a('A_integral')+a('storage'),atol=3e-12)
    # Difference to the five G terms is the signed threshold correction
    # -w xi S_C d(log y) on N. It vanishes until the lower branch is visited.
    delta=a('raw_sum')-sum(a(k) for k in
              ['int_AG','int_mixed','int_turn','int_diff','int_rho'])
    np.testing.assert_allclose(delta[:5*n+1],0.,atol=2e-12)
    np.testing.assert_allclose(a('target_from_C')+a('reclass_defect'),
                               a('open_remainder')+a('paid_total')+a('H_initial'),atol=2e-12)
    for k in ['defect_C','defect_K','defect_cost']:
        assert np.max(abs(a(k)))<.002
    # C-independent envelope of the sampled lines target-C*rhs_without_C.
    # X is constant before the first record rise and after the peak.
    L=max(rows[:2*n+1],key=lambda r:r['target'])
    R=max(rows[3*n:],key=lambda r:r['target'])
    cross=(R['target']-L['target'])/(R['rhs_without_C']-L['rhs_without_C'])
    for C in (0.,max(0.,cross)):
        gap=a('target')-C*a('rhs_without_C')
        assert gap.max()<=max(v['target']-C*v['rhs_without_C'] for v in (L,R))+1e-12
    assert np.min(a('rhs_without_C'))>=L['rhs_without_C']-1e-15
    assert np.max(a('remaining_sum'))<1e-12
    out=[]
    for label,r in [('early_peak',L),('last_start',rows[3*n]),
                    ('inside',rows[3*n+n//2]),('bottom',rows[5*n]),
                    ('last_peak',R),('return',rows[-1]),
                    ('max_remainder',max(rows,key=lambda r:r['open_remainder'])),
                    ('max_raw',max(rows,key=lambda r:r['raw_sum'])),
                    ('max_required_C',max(rows,key=lambda r:r['required_C']))]:
        out.append(dict(cut=label,**r))
    print(case,name,'switch',round(cross,2),
          'last maximum',R['T'],R['target'],'bottom',rows[5*n]['target'])
    return out


KEYS=('case','lane','T','X','y','D_start','D_end','D_G','N_A','raw_sum',
      'D_remaining','N_remaining','remaining_sum','open_remainder','paid_total','J_xi','N_Pi','D_paid',
      'H_initial','B_H','P_m','D_target','N_target','target','rhs_without_C',
      'required_C','terminal_edge','I_R','defect_C','defect_K','defect_cost')


def original():
    with (HERE.parent/'cuts'/'prefixes.csv').open() as f:
        data=[]
        for r in csv.DictReader(f):
            # For §5, D_T is the entire prefix and xi=0. G=A0 is negative.
            t=float(r['T'])
            charge=float(r['A_const_integral'])
            target=float(r['lhs5'])-float(r['P_m'])
            bound=.11**2
            data.append(dict(case='section5',lane=r['n']+'_'+r['series'],T=t,
                         X=1,y=float(r['Z']),D_start=0.,D_end=t,D_G=charge,N_A=0.,
                         raw_sum=charge,D_remaining=charge,N_remaining=0.,
                         remaining_sum=charge,
                         open_remainder=charge-float(r['terminal_gapCF'])-float(r['P_m']),
                         paid_total=0.,J_xi=0.,N_Pi=0.,D_paid=0.,
                         H_initial=float(r['initial_gapCF']),B_H=float(r['terminal_gapCF']),
                         P_m=float(r['P_m']),D_target=target,N_target=0.,target=target,
                         rhs_without_C=bound,required_C=target/bound,
                         terminal_edge=float(r['edge']),I_R=float(r['I_R']),
                         defect_C=target-float(r['rhs6'])-float(r['edge']),
                         defect_K=float(r['residual5']),defect_cost=''))
    assert max(r['target'] for r in data)==0
    return data


def main():
    keyrows=[]
    primary=[]
    for case in CASES:
        ref=subset('fine',case)
        for lane in LANES:
            rows=subset(lane,case)
            keyrows.extend(summary(rows,lane,case))
            if lane=='fine':
                primary.extend([{k:r[k] for k in KEYS} for r in rows])
            # Compare at matched panel fractions, no interpolation of target.
            a,b=len(rows)//7,len(ref)//7
            h=int(np.gcd(a,b))
            pairs=list(zip(rows[::a//h],ref[::b//h]))
            print('matched',len(pairs),*[max(abs(r[k]-q[k]) for r,q in pairs)
                                        for k in ('T','target','raw_sum')])
    save('events.csv',keyrows)
    save('principal.csv',primary)
    save('section5.csv',original())
    for name in LANES:
        f=HERE/(name+'.csv')
        if f.exists():
            (HERE/(name+'.csv.gz')).write_bytes(gzip.compress(f.read_bytes(),mtime=0))


if __name__=='__main__':
    main()
