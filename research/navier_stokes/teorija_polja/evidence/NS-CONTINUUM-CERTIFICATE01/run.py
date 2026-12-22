"""SDP proposes; exact rational identities alone certify these finite statements."""
import argparse,itertools,json,math,sys
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
import sympy as sp

def gram_check(M,gamma):
    assert M==M.T and M.shape==(3,3)
    y=sp.symbols('y');v=sp.Matrix([1,y,y*y])
    assert sp.expand((v.T*M*v)[0])==gamma-y**3+y**4
    for k in (1,2,3):
        for I in itertools.combinations(range(3),k):
            assert M.extract(I,I).det()>=0,'nonPSD Gram'
def exact_gram(gamma):
    # Exact stationarity witness y=3/4, polynomial nonnegative iff the exhibited Gram passes.
    y0=sp.Rational(3,4)
    assert gamma-y0**3+y0**4==0
    a=sp.symbols('a')
    M=sp.Matrix([[gamma,0,a],[0,-2*a,sp.Rational(-1,2)],[a,sp.Rational(-1,2),1]])
    x=sp.solve(list(M*sp.Matrix([1,y0,y0**2])),[a],dict=True)
    assert len(x)==1
    M=M.subs(x[0]);gram_check(M,gamma)
    wrong=M.copy();wrong[0,2]+=1;wrong[2,0]+=1;wrong[1,1]-=2
    try: gram_check(wrong,gamma)
    except AssertionError: pass
    else: raise AssertionError('same-polynomial nonPSD control should fail')
    assert Q(1,10)-Q(3,4)**3+Q(3,4)**4<0
    return dict(gamma=str(gamma),matrix=[[str(v) for v in row] for row in M.tolist()],rank=M.rank())
def discover():
    import cvxpy as cp
    S=cp.Variable((3,3),symmetric=True);g=cp.Variable()
    c=[S>>0,S[0,0]==g,S[0,1]==0,2*S[0,2]+S[1,1]==0,2*S[1,2]==-1,S[2,2]==1]
    problem=cp.Problem(cp.Minimize(g),c)
    problem.solve(solver='CLARABEL',tol_gap_abs=1e-9,tol_feas=1e-9,tol_gap_rel=1e-9)
    assert problem.status=='optimal' and S.value is not None
    proposal=Q(float(g.value)).limit_denominator(4096)
    exact=exact_gram(sp.Rational(proposal.numerator,proposal.denominator))
    return dict(solver='CLARABEL',cvxpy=cp.__version__,status=problem.status,
                floated_gamma=float(g.value),floated_gram=S.value.tolist(),
                floated_eigenvalues=np.linalg.eigvalsh(S.value).tolist(),exact_rational=exact)
def telescope(w,Pi,l,r):
    # Pi[j] is outflux right of shell j; Pi[l-1] is entrance.
    left=sum(w[j]*(Pi[j-1]-Pi[j]) for j in range(l,r+1))
    right=w[l]*Pi[l-1]+sum((w[j+1]-w[j])*Pi[j] for j in range(l,r))-w[r]*Pi[r]
    assert left==right
    return left,right
def exact_shell_controls():
    w=[Q(1),Q(4),Q(16),Q(64)];Pi={-1:Q(2),0:Q(3),1:Q(-2),2:Q(5),3:Q(7)}
    full,_=telescope(w,Pi,0,3);slice_,_=telescope(w,Pi,1,2)
    wrong=full+w[3]*Pi[3];assert wrong!=full
    # In a final capped layer the missing term is objectively present: E_tail>0.
    k=Q(3); lam=Q(2);Et=Q(1,3)
    sharp=Q(2);capped=sharp+lam**2*Et
    assert capped-sharp==Q(4,3) and k>lam
    rows=[]
    for K in (1,2,8,64,65536):
        u={(0,K):sp.Rational(3,2),(0,-K):sp.Rational(3,2)}
        v={(1,0):sp.Rational(5,2),(-1,0):sp.Rational(5,2),(1,K):-sp.I*sp.Rational(7,2),(-1,-K):sp.I*sp.Rational(7,2)}
        rhs={}
        for (i,j),uu in u.items():
            for (l,m),vv in v.items():
                target=(i+l,j+m);rhs[target]=rhs.get(target,0)-sp.I*l*uu*vv
        low,high=[sum(sp.re(sp.conjugate(v[q])*rhs.get(q,0)) for q in qq) for qq in [((1,0),(-1,0)),((1,K),(-1,-K))]]
        p=sp.Rational(105,4);production=low+(K*K+1)*high
        assert low==-p and high==p and production==K*K*p
        row=dict(K=K,low=str(low),high=str(high),P=str(production))
        rows.append(row)
    e,s,sd,nu,k=sp.symbols('e s sd nu k',real=True)
    ed=-2*nu*e*k*k*(1+3*s);flow=e*sd+6*nu*e*k*k*s*(1-s)
    assert sp.expand(ed*(1-s)-e*sd+flow+2*nu*k*k*e*(1-s))==0
    assert sp.expand(ed*s+e*sd-flow+8*nu*k*k*e*s)==0
    assert sp.expand(ed*k*k*(1+3*s)+3*k*k*e*sd-3*k*k*flow+2*nu*k**4*e*(1+15*s))==0
    return dict(adjacent_abstract_ledger_symbolic_identity='PASS',finite_prefix=str(full),finite_interior=str(slice_),omit_out_boundary=str(wrong),
                capped_minus_sharp_sample=str(capped-sharp),nonlocal_periodic_seed_formula_replay=rows)
def capture_check(path):
    trace=json.loads(path.read_text())
    assert trace['source_artifact']==17585649596 and len(trace['rows'])==4
    out=[]
    for r in trace['rows']:
        bands=[(int(k),v) for k,v in sorted(r['bands'].items(),key=lambda z:int(z[0]))]
        for k,b in bands:
            assert math.isclose(b['D'],.02*b['Z'],rel_tol=1e-10,abs_tol=1e-12)
            assert math.isclose(b['net'],b['Pi']-b['D'],rel_tol=1e-10,abs_tol=1e-12)
        pi={i-1:Q(str(v['Pi'])) for i,(_,v) in enumerate(bands)}
        w=[Q(bands[i][0]**2) for i in range(len(bands)-1)]
        out.append(dict(t=r['t'],signed_transfer=str(telescope(w,pi,0,len(w)-1)[0]),terminal_outflux=str(pi[len(w)-1])))
    return dict(scope='archived CAPTURE10 finite cutoff field diagnostics, no uniform tail estimate',source_sha256=trace['source_sha256'],rows=out)

def engines(root,out):
    sys.path.insert(0,str(root))
    from common import nhc
    import genesis,nemesis
    from finite import query
    w0,w1=sp.symbols('w0 w1',real=True)
    raw=[dict(E0=1,Pi0=1,Pi_in=-1),dict(E1=1,Pi1=1,Pi0=-1)]
    rows=[{(k,0,0):v for k,v in x.items()} for x in raw]+[{('sum',0,0):1,('E0',0,0):-w0,('E1',0,0):-w1}]
    en=genesis.Engine(rows,['sum','Pi0','Pi1','Pi_in'],axes=(),max_order=0,budget=1000)
    rel,_=en.discover();assert rel and genesis.verify(rows,rel)
    coeff=rel.row;c=coeff[('sum',0,0)]
    assert {k[0]:sp.cancel(v/c) for k,v in coeff.items()}==dict(sum=1,Pi0=w0-w1,Pi1=w1,Pi_in=-w0)
    task=dict(kind='nonnegative',n=1,box=[['0','1']],polynomial=[['1/10',[0]],['-1',[3]],['1',[4]]])
    cert,_,_=nemesis.challenge('reasoning',task,budget=128,seconds=1)
    assert cert and cert['status']=='CERTIFIED_COUNTEREXAMPLE'
    chk=nhc.assess('reasoning',task,[cert],seconds=4);assert chk['status']=='PASS'
    phase=[Q(i,16) for i in range(17)]
    bad=[Q(1,10)-x**3+x**4<0 for x in phase]; exact=[Q(27,256)-x**3+x**4<0 for x in phase]
    one=query(out,'phase_wrong_cap',bad,[True]*len(bad),'Finite rational y grid, wrong cap has counterexample')
    two=query(out,'phase_exact_cap_violation',exact,[True]*len(exact),'Finite rational y grid, exact cap has no counterexample')
    assert [z['core']['status'] for z in (one,two)]==['SAT','UNSAT']
    return dict(genesis='exact source-replayed finite shell elimination including both boundaries',nemesis=cert,nhc='PASS',
                CORE_NS_SAT=[dict(case=z['name'],core=z['core']['status'],ns_sat=z['DRNAS_SAT']) for z in (one,two)])
def main():
    p=argparse.ArgumentParser();p.add_argument('--engine',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--capture-fixture',type=Path,required=True);a=p.parse_args()
    a.out.mkdir()
    r=dict(scope='FINITE THEOREMS AND EXACT PDE IDENTITIES; NO UNIFORM FULL-PDE BOUND',
           arbitrary_data_continuum='UNKNOWN',phase_sdp=discover(),shell=exact_shell_controls(),capture=capture_check(a.capture_fixture),orchestra=engines(a.engine.resolve(),a.out))
    (a.out/'report.json').write_text(json.dumps(r,indent=2,default=str)+'\n')
    print('Exact rational phase, shell boundary controls, and finite orchestra PASS')
if __name__=='__main__':main()

