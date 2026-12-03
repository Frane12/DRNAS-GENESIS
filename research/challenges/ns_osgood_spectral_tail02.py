#!/usr/bin/env python3
"""R3 Osgood spectral-tail arithmetic adapter; never a PDE proof importer."""
from fractions import Fraction as Q
import json
import hashlib

SCOPE = 'R3_OSGOOD_SPECTRAL_TAIL02_CONDITIONAL_ARITHMETIC_ONLY'


def require(ok, message):
    if not ok:
        raise ValueError(message)


def pow2(n):
    return Q(2)**n


def floor_log2(x):
    x = Q(x)
    require(x > 0, 'positive logarithm argument')
    n = x.numerator.bit_length() - x.denominator.bit_length()
    if x < pow2(n):
        n -= 1
    require(pow2(n) <= x < pow2(n+1), 'dyadic bracket')
    return n


def lower_L(z, zs):
    require(z >= 0 and zs > 0, 'enstrophy domain')
    return 1 + Q(2*floor_log2(1 + z/zs), 3)


def cutoff(nu, E0, E_upper, Z_lower):
    """Largest dyadic cutoff supported by either low-strain estimate.

    Inputs must bound the ENTIRE slab; E_upper is an upper, Z_lower a lower.
    No evaluation of the velocity or the tail is performed here.
    """
    nu,E0,E,Z = map(Q,(nu,E0,E_upper,Z_lower))
    require(nu > 0 and E0 > 0 and 0 < E <= E0 and Z >= 0, 'physical domain')
    zs=nu**4/E0; L=lower_L(Z,zs)
    B3=(nu/E0)**2*(Z+zs)*L**2
    B5=(nu/E0)**2*(Z+zs)**2*L**2/E
    k3=pow2(floor_log2(B3)//3); k5=pow2(floor_log2(B5)//5)
    k=max(k3,k5)
    require(k**3 <= B3 or k**5 <= B5, 'cutoff upper gate')
    require((2*k)**3 > B3 and (2*k)**5 > B5, 'largest safe dyadic')
    return k,k3,k5,zs,L


def slab_upper(nu,E0,slab):
    """Bound the clock increment on any subprefix of a hypothetical slab.

    The caller must separately prove full continuous R3 Fourier-tail coverage,
    energy-clock endpoints, and uniform E/Z bounds. Input tags/hashes alone
    do not establish this. No reset, discarded tail or T3 proxy is accepted.
    """
    require(slab['domain']=='R3' and slab['tail_kind']=='FULL_COMPLEMENT_STRAIN_L2_SQUARED', 'scope/full-tail')
    s0,s1,E,Z,H,K=map(Q,(slab['s0'],slab['s1'],slab['E_upper'],slab['Z_lower'],slab['H_upper'],slab['K']))
    require(0 <= s0 < s1 <= 1 and H >= 0 and K > 0, 'clock/tail domain')
    # E=E0*(1-s) exactly. Do not trust a claimed upper smaller than E(s0).
    require(E >= Q(E0)*(1-s0), 'energy upper inconsistent with clock')
    safe,_,_,zs,L=cutoff(nu,E0,E,Z)
    require(K==safe, 'tail cutoff mismatch')
    low=(s1-s0)/7
    high=16*(s1-s0)*H**2/(zs*(Z+zs)*L)
    return low,high


def ledger_upper(nu,E0,slabs):
    require(bool(slabs), 'nonempty ledger')
    s=Q(0); low=Q(0); high=Q(0)
    for slab in slabs:
        require(Q(slab['s0'])==s, 'gap/reset/overlap')
        a,b=slab_upper(nu,E0,slab)
        low+=a; high+=b; s=Q(slab['s1'])
    require(low<=Q(1,7), 'low budget')
    canonical=json.dumps(dict(nu=str(Q(nu)),E0=str(Q(E0)),slabs=slabs),sort_keys=True,separators=(',',':')).encode()
    return dict(scope=SCOPE,input_sha256=hashlib.sha256(canonical).hexdigest(),
                low_upper=str(low),high_upper=str(high),total_upper=str(low+high),
                s_end=str(s),native_new_experiment='NOT_RUN',
                actual_source_replay='NOT_RUN',uniform_tail_budget='UNKNOWN',
                universal_regularity='UNKNOWN',registered_nhc_certificate=False)


def selftest():
    cases=0; gains=0
    for nu in (Q(1,2),Q(1),Q(2)):
        for E0 in (Q(1,3),Q(1),Q(5)):
            zs=nu**4/E0
            for e in (Q(1),Q(1,2),Q(1,16)):
                for z in (Q(0),Q(1,16),Q(1),Q(16),Q(2)**20,Q(2)**60):
                    K,K3,K5,_,L=cutoff(nu,E0,e*E0,z*zs)
                    assert K>=K3 and K>=K5 and L>=1
                    # Independent integer-root characterization of each bound.
                    B3=(nu/E0)**2*(z+1)*zs*L**2
                    B5=(nu/E0)**2*((z+1)*zs*L)**2/(e*E0)
                    assert K3**3<=B3<(2*K3)**3 and K5**5<=B5<(2*K5)**5
                    gains+=K>K3;cases+=1
    # Verify exact Young optimizer and strict coefficient failure at equality.
    young=0
    for a in (Q(1,5),Q(1),Q(7)):
        for nu in (Q(1,3),Q(1),Q(2)):
            for r in (Q(0),Q(1),Q(3),Q(4),Q(19,3)):
                x=r*a/(4*nu)
                gap=27*a**4/(256*nu**3) - (a*x**3-nu*x**4)
                assert gap==a**4/(256*nu**3)*(r-3)**2*(r*r+2*r+3)>=0
                if r==3:assert gap==0
                young+=1
    def fixture(s0,s1,E,Z,H):
        K,*_=cutoff(1,1,E,Z)
        return dict(domain='R3',tail_kind='FULL_COMPLEMENT_STRAIN_L2_SQUARED',
                    s0=str(s0),s1=str(s1),E_upper=str(E),Z_lower=str(Z),H_upper=str(H),K=str(K))
    slabs=[fixture(Q(0),Q(1,4),Q(1),Q(1),Q(1,4)),
           fixture(Q(1,4),Q(1,2),Q(3,4),Q(2),Q(1,4))]
    result=ledger_upper(1,1,slabs)
    assert Q(result['low_upper'])==Q(1,14) and result['actual_source_replay']=='NOT_RUN'
    assert result['uniform_tail_budget']=='UNKNOWN' and result['universal_regularity']=='UNKNOWN'
    # Dyadic Navier-Stokes dilation: E -> E/lambda, Z,H -> lambda*(Z,H).
    for lam in (Q(1,8),Q(1,2),Q(2),Q(16)):
        scaled=[dict(s,E_upper=str(Q(s['E_upper'])/lam),
                     Z_lower=str(Q(s['Z_lower'])*lam),H_upper=str(Q(s['H_upper'])*lam),
                     K=str(Q(s['K'])*lam)) for s in slabs]
        q=ledger_upper(1,1/lam,scaled)
        assert q['total_upper']==result['total_upper'] and q['input_sha256']!=result['input_sha256']
    mutations=[(0,'domain','T3'),(0,'tail_kind','FINITE_GRID'),(1,'s0','0'),
               (1,'s0','3/8'),(0,'K',str(2*Q(slabs[0]['K']))),
               (1,'E_upper','1/2'),(0,'Z_lower','-1'),(0,'H_upper','-1'),(1,'s1','9/8')]
    for i,k,v in mutations:
        altered=[dict(s) for s in slabs];altered[i][k]=v
        try:ledger_upper(1,1,altered)
        except ValueError:pass
        else:raise AssertionError(('accepted invalid fixture',k,v))
    print(json.dumps(dict(scope=SCOPE,status='PASS',cutoff_fixtures=cases,
                          dual_cutoff_strict_gains=gains,young_fixtures=young,
                          negative_controls_rejected=len(mutations),dilation_controls=4,
                          native_new_experiment='NOT_RUN',universal_regularity='UNKNOWN')))


if __name__=='__main__':selftest()
