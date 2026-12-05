"""ECC09: autonomous bounded invariant synthesis and public domain comparison.
No external key, signature, wallet, network or arbitrary-code inputs.
Mathematical exploration is over synthetic curves only; public curves are audited.
"""
from collections import Counter
from itertools import product
import json
from drnas_ecc05 import P, N, GX, GY
from drnas_ecc08 import run as ecc08

FIELDS = (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)


def delta(a, b, p):
    return (4*a**3 + 27*b*b) % p


def value(c, a, b, p):
    i,j,k = c
    return a**i*b**j*pow(pow(delta(a,b,p), k, p), -1, p) % p


def synthesize():
    # Grammar: a^i b^j / D^k; expand by expression complexity.
    return sorted((c for c in product(range(5),range(5),range(3)) if any(c)),
                  key=lambda c:(sum(c),c))


def weight(c):
    i,j,k = c
    return 4*i+6*j-12*k


def verify_weight(c, certificate):
    # Independently recompute exponents of both terms of D after scaling.
    if len(c)!=3 or any(type(x) is not int or x<0 for x in c): return False
    i,j,k=c
    lhs=4*i+6*j
    rhs=(3*4*k,2*6*k)
    return certificate=={'numerator_degree':lhs,'denominator_degrees':list(rhs)} and lhs==rhs[0]==rhs[1]


def find_witness(c):
    # Select the smallest toy field with a nontrivial scaling action.
    for p in FIELDS:
        for u in range(2,p):
            if pow(u,weight(c),p)==1: continue
            for a,b in product(range(1,p),repeat=2):
                if delta(a,b,p)==0: continue
                a2,b2 = a*u**4%p,b*u**6%p
                if value(c,a,b,p)!=value(c,a2,b2,p):
                    return {'p':p,'a':a,'b':b,'u':u}
    return None


def verify_witness(c,w):
    if not w: return False
    p,a,b,u=(w[x] for x in ('p','a','b','u'))
    if p not in FIELDS or not (0<a<p and 0<b<p and 0<u<p) or not delta(a,b,p): return False
    a2,b2=a*u**4%p,b*u**6%p
    return bool(delta(a2,b2,p)) and value(c,a,b,p)!=value(c,a2,b2,p)


def audit_public():
    # SEC2 sections 2.4.1/2.4.2; RFC7748 section 4.1 + verified erratum 4730.
    p2=2**256-2**224+2**192+2**96-1
    p3=2**255-19; A=486662
    a3=(1-A*A*pow(3,-1,p3))%p3
    b3=(2*A**3*pow(27,-1,p3)-A*pow(3,-1,p3))%p3
    x3=(9+A*pow(3,-1,p3))%p3
    y3=43114425171068552920764898935933967039370386198203806730763910166200978582548
    curves=[('secp256k1',P,0,7,GX,GY,N,1),
            ('P-256',p2,-3,int('5AC635D8AA3A93E7B3EBBD55769886BC651D06B0CC53B0F63BCE3C3E27D2604B',16),
             int('6B17D1F2E12C4247F8BCE6E563A440F277037D812DEB33A0F4A13945D898C296',16),
             int('4FE342E2FE1A7F9B8EE7EB4A7C0F9E162BCE33576B315ECECBB6406837BF51F5',16),
             int('FFFFFFFF00000000FFFFFFFFFFFFFFFFBCE6FAADA7179E84F3B9CAC2FC632551',16),1),
            ('Curve25519',p3,a3,b3,x3,y3,2**252+27742317777372353535851937790883648493,8)]
    rows=[]
    for name,p,a,b,x,y,n,h in curves:
        d=delta(a,b,p); t=p+1-h*n
        j=1728*4*a**3*pow(d,-1,p)%p
        rows.append(dict(name=name,field_bits=p.bit_length(),subgroup_bits=n.bit_length(),published_cofactor=h,
                         j_is_zero=j==0,j_is_1728=j==1728%p,nonsingular=bool(d),
                         basepoint_on_curve=(y*y-x**3-a*x-b)%p==0,hasse_consistent=t*t<=4*p,
                         order_evidence='ECC08 certificate' if name=='secp256k1' else 'published parameters; no new primality/order proof'))
    return rows


def run():
    rows=[]; counts=Counter()
    for c in synthesize():
        i,j,k=c
        cert={'numerator_degree':4*i+6*j,'denominator_degrees':[12*k,12*k]}
        # GENESIS selects symbolic proof when possible, else NEMESIS chooses toy counterexample search.
        if verify_weight(c,cert):
            row=dict(expression=c,method='SYMBOLIC_WEIGHT',status='PROVED_SCALING_INVARIANT',certificate=cert)
        else:
            w=find_witness(c)
            row=dict(expression=c,method='TOY_COUNTEREXAMPLE',status='REFUTED' if verify_witness(c,w) else 'UNKNOWN',witness=w)
        rows.append(row); counts[row['status']]+=1
    proved=[r for r in rows if r['status']=='PROVED_SCALING_INVARIANT']
    # Independent exhaustive replay for all proven expressions on small fields.
    tests=0; replay=True
    for p in (5,7,11,13):
        for a,b in product(range(p),repeat=2):
            if not delta(a,b,p): continue
            for u in range(1,p):
                a2,b2=a*u**4%p,b*u**6%p
                for r in proved:
                    c=r['expression']; tests+=1
                    replay &= value(c,a,b,p)==value(c,a2,b2,p)
    public=audit_public()
    base=ecc08()
    checks=dict(ecc08_replayed=base['status']=='PASS',all_candidates_classified=len(rows)==74,
                certificates_replayed=all(verify_weight(r['expression'],r['certificate']) for r in proved),
                wrong_certificate_rejected=not verify_weight((3,0,1),{'numerator_degree':12,'denominator_degrees':[11,12]}),
                counterexamples_replayed=all(verify_witness(r['expression'],r['witness']) for r in rows if r['status']=='REFUTED'),
                all_proved_invariants_replayed=replay,
                public_domain_checks=all(r['nonsingular'] and r['basepoint_on_curve'] and r['hasse_consistent'] for r in public))
    return dict(module='GENESIS-ECC09',status='PASS' if all(checks.values()) else 'FAIL',checks=checks,
                candidates=len(rows),outcomes=dict(counts),exact_replay_tests=tests,public_curves=public,hypotheses=rows,
                freedom='Automatic expression generation, complexity ordering and proof/counterexample method selection inside a fixed grammar and fixed toy fields.',
                scope='Scaling invariants on nonsingular short Weierstrass curves over prime fields of characteristic >3. Public domain parameter comparison only. No secret recovery or ECDLP hardness inference. Not integrated CORE.')


if __name__=='__main__':
    report=run(); print(json.dumps(report,indent=2,sort_keys=True)); raise SystemExit(0 if report['status']=='PASS' else 1)
