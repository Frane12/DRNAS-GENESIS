# Separate Q rectangle resource scan

Exact planner pinned file causal_segment10/core512_exact_rectangular_support_pinned.json at 82f4ab86ebfab84b4f9288074e8ca1fd54f8e6b7. Independent light replay (JS integer products; largest product well below 2^53):

    const cap=256**3;
    const vol=x=>x.reduce((a,b)=>a*b,1);
    const candidates=rows.filter(x=>x.original_status==="FAIL_NUMERIC" &&
       Math.max(x.iso[1],x.iso[2])>256 &&
       (vol(x.Q)<=cap || vol(x.K)<=cap));

447 original FAIL_NUMERIC rows; exactly one candidate: chi_threshold_62, Q=K=[101,393,401], both volumes15916893, old isotropic Q=K=401. Since exact actual original Euler-coordinate join df04e94dc33262cbfb40f41b9befd5fd9bf1997a reports no new joint Euler failure under the same cap, this sole candidate is not an original Euler-coordinate failing field (its joint rectangle equals either single). Therefore no additional actual failing single-Q Euler row becomes feasible under this fixed rectangular resource ceiling. This refines caveat in59f7a1034301c8dae6c812b77de7a094b636bdea; still an exact sufficient *plan*, not a theorem that no alternative quadrature method is cheaper, nor a newly executed grid. Original failures unchanged.
