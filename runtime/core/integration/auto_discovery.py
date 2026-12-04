"""Automatic research routing on typed objects, with exact finite quantum commutants."""
import json,time
from pathlib import Path
import sympy as S

def quantum(task,seconds):
    from .symbolic_research import require,rational
    start=time.monotonic()
    h=task["hamiltonian"]
    require(type(h) is list and 1<=len(h)<=4 and all(type(row) is list and len(row)==len(h) for row in h),"Hamiltonian shape")
    def value(v):
        if type(v) is list:
            require(len(v)==2,"Complex number must be [real,imag]")
            return rational(v[0])+S.I*rational(v[1])
        return rational(v)
    H=S.Matrix([[value(v) for v in row] for row in h]); n=H.rows
    require(H==H.conjugate().T,"Hamiltonian must be Hermitian")
    basis=[]
    for i in range(n):
        m=S.zeros(n);m[i,i]=1;basis.append(m)
        for j in range(i+1,n):
            m=S.zeros(n);m[i,j]=m[j,i]=1;basis.append(m)
            m=S.zeros(n);m[i,j]=S.I;m[j,i]=-S.I;basis.append(m)
    def flat(m):return [part for x in m for part in (S.re(x),S.im(x))]
    def check():
        if time.monotonic()-start>=seconds:raise TimeoutError("Quantum deadline")
    columns=[S.Matrix(flat(H*m-m*H)) for m in basis]
    check();vectors=S.Matrix.hstack(*columns).nullspace();check()
    ops=[]
    for c in vectors:
        check(); A=sum((v*m for v,m in zip(c,basis)),S.zeros(n))
        require(A==A.conjugate().T,"Non-Hermitian observable")
        # Direct scalar-entry contraction, separately from matrix nullspace construction.
        require(all(S.expand(sum(H[i,k]*A[k,j]-A[i,k]*H[k,j] for k in range(n)))==0 for i in range(n) for j in range(n)),"Commutator residual")
        ops.append([[ [str(S.re(A[i,j])),str(S.im(A[i,j]))] for j in range(n)] for i in range(n)])
    return {"route":"FINITE_QUANTUM_HERMITIAN_COMMUTANT","state":"LOCAL_EXACT_REPLAY","hilbert_dimension":n,"observable_basis_dimension":len(ops),"observables":ops,"commutator_residual":"0","scope":"Time-independent Hermitian Hamiltonian with exact rational complex entries; conserved Hermitian observables. No continuum or empirical claim."}

def run(task,out,seconds):
    from .symbolic_research import require,discover_adaptive
    from .operator_discovery import run as operators
    start=time.monotonic();require(task.get("discovery_auto") is True,"Automatic flag must be true")
    require(0<seconds<=600,"Invalid deadline")
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    base={k:v for k,v in task.items() if k!="discovery_auto"}
    results=[];attempts=[]
    if set(base)=={"hamiltonian"}:
        plan=[("quantum_commutant",lambda t:quantum(base,t))]
    elif set(base)=={"variables","coordinates","field"}:
        # Operator search is applicable only to dimensionless coordinates; the typed invariant route checks units itself.
        coords=base["coordinates"]; vs=base["variables"]
        require(type(coords) is list and type(vs) is dict and all(type(k) is str and k in vs for k in coords),"Invalid typed coordinates")
        normalized=all(vs[k] in ([0,0,0],[0,0,0,0,0,0,0]) for k in coords)
        plan=[("adaptive_invariants",lambda t:discover_adaptive(dict(base,discovery_adaptive=True,discovery_degree=4),out/"invariants",t))]
        if normalized:plan.append(("operator_algebra",lambda t:operators(dict(base,discovery_operators=True,discover_algebra=True,operator_degree=1),out/"operators",t)))
    else:raise ValueError("Unsupported automatic research object: supply typed ODE or Hamiltonian")
    for i,(label,fn) in enumerate(plan):
        left=seconds-(time.monotonic()-start)
        if left<=0:attempts.append({"route":label,"state":"NOT_RUN_DEADLINE"});continue
        try:
            result=fn(left/(len(plan)-i))
            results.append({"route":label,"result":result});attempts.append({"route":label,"state":"COMPLETED_LOCAL"})
        except TimeoutError:attempts.append({"route":label,"state":"UNKNOWN_DEADLINE"})
        except (ValueError,TypeError,KeyError,S.PolynomialError,NotImplementedError) as e:attempts.append({"route":label,"state":"UNKNOWN_UNSUPPORTED","reason":str(e)})
    receipt={"module":"MATHPHY-DISCOVERY-AUTO-05","job_state":"COMPLETED","verdict":"RESEARCH_ONLY" if results else "UNKNOWN","claims":[],"physical_validation":False,"memory":{"write":"NOT_STORED"},"cdcl_calls":0,"automatic_routes":attempts,"research_results":results,"elapsed_s":time.monotonic()-start,"limitations":["Bounded typed polynomial dynamics or finite rational-complex Hermitian matrices only. No automatic natural-language formalization, general PDE, field theory or independent NHC certification."]}
    (out/"symbolic_research.json").write_text(json.dumps(receipt,indent=2,allow_nan=False))
    return receipt
