"""Exact rational outer-relaxation certificates. No continuum decision is emitted."""
import argparse,hashlib,itertools,json,math,subprocess,sys
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
def weighted_dual(T,n,caps,mult,roots):
    assert T>0 and len(caps)==len(mult) and len(roots)==n
    assert all(v>=0 for v in roots) and all(v>=0 for v in mult)
    for indices,b in caps:
        assert b>=0 and len(set(indices))==len(indices) and all(0<=i<n for i in indices)
    coeff=[sum(v for (g,_),v in zip(caps,mult) if i in g) for i in range(n)]
    assert all(a*a<=c for a,c in zip(roots,coeff))
    lhs=(Q(2,3)*sum(roots))**2;rhs=T*sum(lam*b for (_,b),lam in zip(caps,mult))
    return dict(lhs=str(lhs),rhs=str(rhs),strict=lhs>rhs)
def scalar(N):
    # Z(τ)=(1−τ/2)^−1, E=5−2τ, ν=1, physical t=1−(1−τ/2)^2.
    # H=Z³/2, D=Z³, P=3Z³/2, F=Z/2 and A=3Z²/4.
    out=[]
    for i in range(N):
        Z=Q(2**i);dtau=1/Z; J=Z/2
        e0=1+4/Z;e1=1+2/Z
        assert e1>0 and Z*e1>=2 and dtau*J==Q(1,2)>Q(4,9)
        out.append(dict(i=i,Z=str(Z),clock=str(dtau),J=str(J),energy_left=str(e0),energy_right=str(e1)))
    assert sum(Q(r['clock']) for r in out)<2<Q(5,2)
    return out
def make_cnf(njobs,capacity):
    # Each record may occupy either artificial copy of the complete clock.
    # A true record set maps by placing all records on copy 0.
    selector=[[1+2*j,2+2*j] for j in range(njobs)]
    cs=[]
    for a,b in selector:cs.extend([(a,b),(-a,-b)])
    nxt=2*njobs
    def fresh():
        nonlocal nxt
        nxt+=1
        return nxt
    for m in range(2):
        yes,no=fresh(),fresh();intern={}
        @lru_cache(None)
        def node(j,left):
            if left<0:return no
            if j==njobs:return yes
            a,b=node(j+1,left),node(j+1,left-4)
            if a==b:return a
            row=(selector[j][m],a,b)
            if row not in intern:
                q=fresh();intern[row]=q
                cs.extend([(-q,row[0],a),(-q,-row[0],b)])
            return intern[row]
        cs.extend([(node(0,capacity),),(yes,),(-no,)])
    return f'p cnf {nxt} {len(cs)}\n'+''.join(' '.join(map(str,c))+' 0\n' for c in cs)
def capcheck(out,engine,binary):
    from finite import query
    formal=weighted_dual(Q(1),5,[(tuple(range(5)),Q(5))],[Q(1)],[Q(1)]*5)
    assert formal['strict'] and not weighted_dual(Q(5),5,[(tuple(range(5)),Q(5))],[1],[1]*5)['strict']
    reports={}
    checker=engine/'vendor/core/vendor/structural/research/pcmax_capacity/check_capacity.py'
    for tag,n,status in [('five_conditional',5,20),('four_relaxation_nonclosure',4,0)]:
        path=out/(tag+'.cnf'); cert=out/(tag+'.capacity.json'); path.write_text(make_cnf(n,9))
        # Enumerate physical-choice selectors independently of reconstructed graph.
        models=[a for a in itertools.product((0,1),repeat=n) if max(a.count(0),a.count(1))*4<=9]
        assert bool(models)==(status==0)
        run=subprocess.run([binary,path,hashlib.sha256(path.read_bytes()).hexdigest(),cert],capture_output=True,text=True,timeout=5)
        assert run.returncode==status,(tag,run.stdout,run.stderr)
        checker_result=None
        if status==20:
            got=subprocess.run([sys.executable,checker,path,cert],capture_output=True,text=True,timeout=5,check=True)
            checker_result=json.loads(got.stdout)
            assert checker_result['status']=='UNSAT_STRUCTURAL_CERTIFICATE_VERIFIED'
        reports[tag]=dict(scope='FINITE_CONDITIONAL_CLOCK_COPY_CNF',core_reconstructor=run.stdout.strip(),checker=checker_result,finite_selector_models=len(models))
    rows=scalar(32)
    # Finite choice check is separate from arithmetic universal identity.
    tiny=rows[:8]; p=[Q(r['clock'])*Q(r['J'])>=Q(4,9) for r in tiny]
    e=[Q(r['J'])<=1 for r in tiny]
    a=query(out,'scalar_outer_has_model',p,p,'Exact scalar catalogue: admissible entries exist')
    b=query(out,'all_countermodels_violate_cauchy',p,[not z for z in p],'A Cauchy-admissible entry cannot violate Cauchy')
    assert a['core']['status']=='SAT' and b['core']['status']=='UNSAT'
    return reports,formal,[dict(name=x['name'],core=x['core']['status'],ns_sat=x['DRNAS_SAT']) for x in (a,b)]
def identities():
    import genesis,nemesis,sympy as sp
    from common import nhc
    symbol=sp.symbols('Z',positive=True)
    rr=[{(k,0,0):v for k,v in x.items()} for x in [
      dict(g=symbol**3, hprime=-1, penalty=2*symbol**3),dict(hprime=1,Pprime=-1,Dprime=1)]]
    e=genesis.Engine(rr,['g','penalty','Pprime','Dprime'],axes=(),max_order=0,budget=1000)
    rel,_=e.discover();assert rel and genesis.verify(rr,rel)
    coefficients=rel.row;den=coefficients[('g',0,0)]
    assert {k[0]:sp.cancel(v/den) for k,v in coefficients.items()}==dict(g=1,penalty=2,Pprime=-symbol**-3,Dprime=symbol**-3)
    # Refute over-tightened universal scalar clock-product threshold 1/2+ε
    # on the independently stated rational class, not on all NS solutions.
    task=dict(kind='nonnegative',n=1,box=[['1/2','5/9']],polynomial=[['-5/9',[0]],['1',[1]]])
    cert,_,_=nemesis.challenge('reasoning',task,budget=64,seconds=1)
    assert cert and cert['status']=='CERTIFIED_COUNTEREXAMPLE'
    chk=nhc.assess('reasoning',task,[cert],seconds=4);assert chk['status']=='PASS'
    return dict(genesis='signed algebra re-discovered, independent source replay passed',nemesis=cert,nhc=chk['status'])
def main():
    p=argparse.ArgumentParser();p.add_argument('--engine',type=Path,required=True);p.add_argument('--reconstructor',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    sys.path.insert(0,str(a.engine.resolve()));a.out.mkdir()
    out,du,finite=capcheck(a.out,a.engine.resolve(),a.reconstructor.resolve())
    res=dict(scope='FINITE_ENCODINGS_AND_EXACT_NECESSARY_IDENTITIES_ONLY',continuum='UNKNOWN',signed_residual_cap='NOT ESTABLISHED',graph=out,dual=du,sat=finite,identities=identities(),scalar_model=scalar(32))
    (a.out/'report.json').write_text(json.dumps(res,indent=2,default=str)+'\n');print(res['scope'],res['continuum'])
if __name__=='__main__':main()

