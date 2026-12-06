#!/usr/bin/env python3
"""Global barrier CLOCK42: exact scalar-balance obstruction search, not PDE trajectories."""
import argparse
import hashlib
import json
import itertools
import subprocess
from fractions import Fraction as Q
from pathlib import Path
import ns_sat_r3_cover07 as core

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
SCOPE = "R3_NS_SCALAR_NECESSARY_BALANCE_RELAXATION_NU1"
PANELS = (4, 8, 16)
# Clock exponents of Z^a D^b (P/D-1)^c, all positive scalar profiles.
CLOCKS = {
    "energy": (1, 0, 0),
    "dissipation": (0, 1, 0),
    "excess_ratio": (0, 0, 1),
    "energy_weighted_excess": (1, 0, 1),
    "energy_weighted_excess_squared": (1, 0, 2),
    "defect": (0, 1, 1),
    "log_enstrophy_defect": (-1, 1, 1),
    "enstrophy_squared": (2, 0, 0),
    "enstrophy_three_halves": (Q(3, 2), 0, 0),
    "spectral_rate": (-1, 1, 0),
    "spectral_rate_squared": (-2, 2, 0),
    "geometric_proxy_sqrt_DZ": (Q(1, 2), Q(1, 2), 0),
}
# These are source-bound research dependencies, not automatically trusted premises.
SOURCES = {
    "NS_GRAND01.md": "energy/enstrophy/helicity clock and fixed-energy concentration",
    "NS_GRAND02.md": "palinstrophy, multiscale transfer and higher budget",
    "NS_GRAND03_DIRECTION.md": "directional-coherence clock; not a scalar constraint",
    "NS_R3_TAYLOR_CLOCK35.md": "outward rational comparison and no reset",
    "NS_R3_MARGINAL_CLOCK41.md": "all-frequency residual and positive reserve",
    "NS_SAT_ORCHESTRATOR.md": "native admission and scoped proof firewall",
}
def require(ok, message):
    if not ok:
        raise ValueError(message)

def dump(path, obj):
    path.write_text(json.dumps(obj, sort_keys=True, indent=2) + "\n")

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def grids(n):
    # Disjoint p levels across panels: first panel includes 1/2; later
    # panels include only odd p numerators (held-out finer p values).
    for i in range(n//2, n):
        if n > 4 and i % 2 == 0:
            continue
        p = Q(i, n)
        for j in range(n, 3*n+1):
            q = Q(j, n)
            yield p, q

def make_row(p, q, K, L):
    # s=1-t, Z=L*s^-p, D=L*s^-q,
    # E=2L+2L/(1-p)*s^(1-p), P=D+Z'.
    # E'=-2Z, Z'=P-D, D'=N-2W, H'= -2J (H=J=0).
    # W=D^2/Z, N=D'+2W: no closure bound for N assumed.
    # P^4 <= K Z^3 D^3 on 0<s<=1 follows from the
    # exponent inequalities and (1+p)^4 <= K L^2.
    checks = {
        "finite_energy": 0 < p < 1,
        "enstrophy_diverges": p > 0,
        "ED_ge_2Z2": q >= 2*p,
        "stretching_exponent_D": q <= 3*p,
        "stretching_exponent_derivative": 3*(p+q) >= 4*(p+1),
        "stretching_constant": (1+p)**4 <= K*L**2,
    }
    clock = {}
    for key, (a,b,c) in CLOCKS.items():
        power = a*p+b*q+c*(p+1-q)
        clock[key] = {"exponent": str(power), "finite": power < 1}
    return dict(p=str(p),q=str(q),K=str(K),L=L,checks=checks,
                admissible=all(checks.values()),
                excess_tends_zero=q>p+1,
                ratio_bounded=q>=p+1,
                clocks=clock,
                E0=str(2*L+2*L/(1-p)), E_limit=str(2*L),
                scope=SCOPE)

def replay(row, p, q, K, L):
    # Reconstruct the derivative/monomial comparisons using independent
    # equivalent forms; do not treat sampled trajectory values as evidence.
    require(row["scope"] == SCOPE and Q(row["p"]) == p and Q(row["q"]) == q
            and Q(row["K"]) == K and row["L"] == L, "identity")
    require(Q(row["E0"])-Q(row["E_limit"]) == 2*L/(1-p)
            and Q(row["E_limit"]) == 2*L, "energy budget")
    expected = [0<p<1,p>0,2*p-q<=0,
                4*q<=3*(p+q),4*(p+1)<=3*(p+q),
                K*L**6 >= (L+p*L)**4]
    require(list(row["checks"][k] for k in (
        "finite_energy","enstrophy_diverges","ED_ge_2Z2",
        "stretching_exponent_D","stretching_exponent_derivative",
        "stretching_constant")) == expected, "constraint replay")
    require(row["admissible"] == all(expected), "admission drift")
    require(row["excess_tends_zero"] == (q-p-1>0)
            and row["ratio_bounded"] == (q-p-1>=0), "ratio limit drift")
    require(set(row["clocks"]) == set(CLOCKS), "clock coverage")
    for key,(a,b,c) in CLOCKS.items():
        # Integrability by the sign of the primitive exponent.
        primitive = 1-a*p-b*q+c*(q-p-1)
        v = row["clocks"][key]
        require(Q(v["exponent"]) == 1-primitive and
                v["finite"] == (primitive>0), "clock replay: "+key)

def run_panel(out, n, K):
    out.mkdir(parents=True, exist_ok=False)
    # Works for every positive supplied K, not an asserted Sobolev constant.
    L = 1
    while K*L**2 < 16:
        L *= 2
    inputs = list(grids(n))
    rows = [make_row(p,q,K,L) for p,q in inputs]
    path = out/"candidates.json"
    dump(path, dict(scope=SCOPE, denominator=n, K=str(K), L=L, rows=rows))
    data = json.loads(path.read_text())
    rows = data["rows"]
    require(len(rows)==len(inputs), "coverage")
    for row,(p,q) in zip(rows,inputs):
        replay(row,p,q,K,L)
    admissible = {i+1 for i,r in enumerate(rows) if r["admissible"]}
    require(admissible, "empty necessary-balance panel")
    decisions = {}
    def query(label, pool):
        # Native CORE on each finite query; independent native proof replay
        # inside core.native. An UNKNOWN/timeout aborts, never fallback.
        receipt = core.native(out,label,rows,pool,"SAT" if pool else "UNSAT")
        decisions[label] = dict(receipt, eligible_count=len(pool))
        return receipt
    query("balance_relaxation",admissible)
    near = {i for i in admissible if rows[i-1]["excess_tends_zero"]}
    query("ratio_tends_one",near)
    for clock in CLOCKS:
        query("finite_"+clock,{i for i in admissible if rows[i-1]["clocks"][clock]["finite"]})
    query("near_one_and_finite_energy_weighted_excess",
          {i for i in near if rows[i-1]["clocks"]["energy_weighted_excess"]["finite"]})
    query("contradictory_control",set())
    require(decisions["finite_log_enstrophy_defect"]["status"]=="UNSAT",
            "log barrier arithmetic drift")
    # Negative controls for archived fields; every check must reject.
    row=rows[min(admissible)-1]; p,q=Q(row["p"]),Q(row["q"])
    import copy
    mutations = [
        ("foreign_scope", lambda x: x.update(scope="T3")),
        ("wrong_energy", lambda x: x.update(E0="0")),
        ("wrong_admission", lambda x: x.update(admissible=not x["admissible"])),
        ("wrong_limit", lambda x: x.update(excess_tends_zero=not x["excess_tends_zero"])),
        ("wrong_clock", lambda x: x["clocks"]["log_enstrophy_defect"].update(finite=True)),
        ("wrong_exponent", lambda x: x["clocks"]["energy"].update(exponent="999")),
    ]
    for name, mutate in mutations:
        bad=copy.deepcopy(row);mutate(bad)
        try:
            replay(bad,p,q,K,L)
        except ValueError:
            pass
        else:
            raise RuntimeError("tamper accepted: "+name)
    summary = dict(panel=n, rows=len(rows), admissible=len(admissible),
                   near_one=len(near), decisions=decisions,
                   catalog_sha256=sha(path), tamper_controls=len(mutations),
                   scope=SCOPE, universal_regularity="UNKNOWN")
    dump(out/"summary.json",summary)
    print("NS_GLOBAL_CLOCK42_PANEL",json.dumps(summary),flush=True)
    return summary

def continuous_power_family():
    # Closed polygon; p=1 is excluded from actual profiles.
    # Each inequality is a*p+b*q<=c. Near-one adds p+1<=q;
    # strictness is restored by convex combination with (3/4,2).
    inequalities=[(-1,0,Q(-1,2)),(1,0,1),(2,-1,0),
                  (-3,1,0),(1,-3,-4)]
    def vertices(halfspaces):
        found=set()
        for (a,b,c),(d,e,f) in itertools.combinations(halfspaces,2):
            det=a*e-b*d
            if det==0: continue
            p,q=Q(c*e-b*f,det),Q(a*f-c*d,det)
            if all(g*p+h*q<=k for g,h,k in halfspaces):
                found.add((p,q))
        return sorted(found)
    def table(near):
        hs=inequalities+([(1,-1,-1)] if near else [])
        vs=vertices(hs)
        expected=({(Q(1,2),Q(3,2)),(Q(1),Q(2)),(Q(1),Q(3))}
            if near else {(Q(1,2),Q(3,2)),(Q(4,5),Q(8,5)),
                          (Q(1),Q(2)),(Q(1),Q(3))})
        require(set(vs)==expected,"continuous polygon vertex replay")
        center=(Q(3,4),Q(2))
        require(all(a*center[0]+b*center[1]<c for a,b,c in hs),
                "strict interpolation fixture")
        result={}
        for name,(a,b,c) in CLOCKS.items():
            exponent=lambda p,q:a*p+b*q+c*(p+1-q)
            m=min(exponent(*v) for v in vs)
            v=next(v for v in vs if exponent(*v)==m)
            witness=None
            if m<1:
                w=Q(1,2)
                while True:
                    p=(1-w)*v[0]+w*center[0]
                    q=(1-w)*v[1]+w*center[1]
                    if exponent(p,q)<1:
                        require(0<p<1 and all(g*p+h*q<k for g,h,k in hs),
                                "interior witness")
                        witness=[str(p),str(q)]
                        break
                    w/=2
            result[name]=dict(infimum=str(m),finite_possible=m<1,
                minimizer=list(map(str,v)),strict_rational_witness=witness)
        return dict(vertices=[list(map(str,v)) for v in vs],clocks=result)
    result=dict(all_profiles=table(False),ratio_tends_one=table(True),
                scope="all real exponents in this scalar power-law family only")
    require(not result["all_profiles"]["clocks"]["log_enstrophy_defect"]["finite_possible"],
            "continuous log defect check")
    return result

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--K",type=Q,default=Q(1))
    parser.add_argument("--panel",type=int,choices=PANELS)
    a=parser.parse_args()
    require(a.K>0,"positive normalized stretching constant")
    a.out.mkdir(parents=True,exist_ok=False)
    sources={name:dict(role=role,sha256=sha(HERE/name)) for name,role in SOURCES.items()}
    head=subprocess.check_output(["git","-C",str(ROOT),"rev-parse","HEAD"],text=True).strip()
    panels=(a.panel,) if a.panel else PANELS
    results=[run_panel(a.out/("panel-%d"%n),n,a.K) for n in panels]
    # An analytic obstruction independent of the finite grid:
    # p=3/4,q=2 satisfies all relaxed exponents; P/D=1+(3/4)s^(1/4).
    p,q=Q(3,4),Q(2)
    L=1
    while a.K*L**2<16: L*=2
    witness=make_row(p,q,a.K,L)
    replay(witness,p,q,a.K,L)
    require(witness["admissible"] and witness["excess_tends_zero"]
            and witness["clocks"]["energy_weighted_excess"]["finite"]
            and not witness["clocks"]["log_enstrophy_defect"]["finite"],
            "analytic obstruction fixture")
    summary=dict(scope=SCOPE,kind="RESEARCH_ONLY",source_revision=head,
        worker_sha256=sha(Path(__file__)),sources=sources,
        panels=results,analytic_scalar_witness=witness,
        continuous_power_family=continuous_power_family(),
        proof_target="Uniform integral of (P-nu*D)_+/(Z+Z_ref) on every finite smooth prefix, or stronger independent coercive bound.",
        open_obligations=["Actual R3 realizability of scalar budgets is not established.",
          "Derive dynamical strain/pressure Hessian or directional coherence constraint to exclude the relaxed paths.",
          "Full signed Fourier transfer, near-zero modes, high-frequency tail and no-reset continuum error remain required.",
          "Higher-budget nonlinear term N is unconstrained beyond its identity; no closure is assumed.",
          "Independent analytic/NHC theorem review required."],
        registered_nhc_certificate=False,universal_regularity="UNKNOWN")
    dump(a.out/"summary.json",summary)
    print("NS_GLOBAL_CLOCK42_SUMMARY",json.dumps({k:v for k,v in summary.items() if k!="panels"}),flush=True)

if __name__=="__main__":
    main()
