"""Second-order read-only summary on own-parent extraction JSON.
Values only from existing exact material jet rows. Piecewise-linear intervals and
trapezoid integrals are numerical estimates, NOT rigorous sign-duration bounds.
"""
import argparse,json,math
from pathlib import Path
def inside(a,b,positive=True):
    # Open segment fraction where linear interpolation has desired sign.
    if not positive:a,b=-a,-b
    if a>0 and b>0:return (0.,1.)
    if a<=0 and b<=0:return None
    x=-a/(b-a)
    return (0.,x) if a>0 else (x,1.)
def events(a,b,k):
    x=a.get(k);y=b.get(k)
    if x is None or y is None:return None
    if x*y<0:return dict(key=k,bracket=[a["t"],b["t"]],signs=[x,y],linear_estimate=a["t"]+(b["t"]-a["t"])*x/(x-y))
def run(src):
    rows=src["rows"];pairs=[];valid=[r for r in rows if "bsecond" in r]
    for a,b in zip(rows,rows[1:]):
        if "bsecond" in a and "bsecond" in b and b["t"]>a["t"]:pairs.append((a,b))
    durations=[];evt=[];jerk={k:0. for k in ["self","pressure","visc","angular","total","positive","negative"]}
    ratio_derivatives={k:0. for k in ["L_pressure","L_visc","L_geometry","L_total","critical_pressure","critical_visc","critical_geometry","critical_total"]}
    ratio_coverage={"L":0.,"critical":0.}
    def j(r):
        return dict(self=2*r["b"]*r["Db"],pressure=-r["Lp_prime"],visc=-r["Lv_prime"],angular=r["bsecond_angular"],total=r["bsecond"],positive=max(0,r["bsecond"]),negative=max(0,-r["bsecond"]))
    def lr(r):
        if r.get("L_ratio_prime") is None or r["b"]==0:return None
        return dict(L_pressure=r["Lp_prime"]/r["b2"],L_visc=r["Lv_prime"]/r["b2"],L_geometry=-2*r["L"]*r["Db"]/(r["b"]**3),L_total=r["L_ratio_prime"])
    def cr(r):
        if r.get("critical_ratio_prime") is None or r["radial"]<=0:return None
        return dict(critical_pressure=-r["pressure_source_prime"]/r["radial"],critical_visc=-r["visc_source_prime"]/r["radial"],critical_geometry=-r["Nc"]*r["radial_prime"]/r["radial"]**2,critical_total=r["critical_ratio_prime"])
    for a,b in pairs:
        h=b["t"]-a["t"];A=j(a);B=j(b)
        for k in jerk:jerk[k]+=.5*h*(A[k]+B[k])
        for prefix,f in [("L",lr),("critical",cr)]:
            A=f(a);B=f(b)
            if A is not None and B is not None:
                ratio_coverage[prefix]+=h
                for k in A:ratio_derivatives[k]+=.5*h*(A[k]+B[k])
        s=inside(a["Sprime"],b["Sprime"],True);v=inside(a["bsecond"],b["bsecond"],False)
        if s and v:
            lo=max(s[0],v[0]);hi=min(s[1],v[1])
            if hi>lo:durations.append([a["t"]+h*lo,a["t"]+h*hi])
        for k in ["Sprime","bsecond","Db","L_ratio_prime","critical_ratio_prime","critical_P","critical_V","Lp","Lv"]:
            e=events(a,b,k)
            if e:evt.append(e)
    covered=sum(b["t"]-a["t"] for a,b in pairs)
    duration=sum(b-a for a,b in durations)
    first=valid[0] if valid else None;last=valid[-1] if valid else None
    if first and last:
        endpoint=dict(t0=first["t"],t1=last["t"],bprime_change=last["Db"]-first["Db"],
          bprime_trapezoid_residual=last["Db"]-first["Db"]-jerk["total"],
          jerk_sum_residual=jerk["total"]-jerk["self"]-jerk["pressure"]-jerk["visc"]-jerk["angular"],
          Lratio_change=last["L_ratio"]-first["L_ratio"] if first.get("L_ratio") is not None and last.get("L_ratio") is not None else None,
          critical_ratio_change=last["critical_ratio"]-first["critical_ratio"] if first.get("critical_ratio") is not None and last.get("critical_ratio") is not None else None,
          cumulative_from_pressure_cross=last.get("sampled_cumulative"),cumulative_ratio_L=last.get("sampled_ratio_L"),cumulative_ratio_critical=last.get("sampled_ratio_critical"),sampled_stock_residual=last.get("sampled_stock_residual"))
        if endpoint["Lratio_change"] is not None and abs(ratio_coverage["L"]-covered)<1e-12:endpoint["Lratio_trapezoid_residual"]=endpoint["Lratio_change"]-ratio_derivatives["L_total"]
        if endpoint["critical_ratio_change"] is not None and abs(ratio_coverage["critical"]-covered)<1e-12:endpoint["critical_ratio_trapezoid_residual"]=endpoint["critical_ratio_change"]-ratio_derivatives["critical_total"]
    else:endpoint=None
    return dict(observed_jet_rows=len(valid),adjacent_exact_jet_intervals=len(pairs),sampled_coverage=covered,estimated_positive_Sprime_negative_bsecond_duration=duration,
         piecewise_linear_intersections=durations,event_sign_brackets=evt,
         signed_jerk_trapezoid=jerk,ratio_derivative_trapezoid=ratio_derivatives,ratio_derivative_coverage=ratio_coverage,endpoint_check=endpoint,
         scope="only adjacent exact jet samples; piecewise linear interpolation and signed trapezoids numerical, not actual rigorous interval sign/duration; no bsecond inferred on earlier trace-only prefix")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--ratio-extraction",required=True);p.add_argument("--output",required=True);a=p.parse_args()
    Path(a.output).write_text(json.dumps(run(json.loads(Path(a.ratio_extraction).read_text())),indent=2))
