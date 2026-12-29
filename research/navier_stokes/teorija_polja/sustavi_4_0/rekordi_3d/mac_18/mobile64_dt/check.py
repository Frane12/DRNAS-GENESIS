"""Regression tests for the specified pair of archives, not universal criteria."""
import json
from pathlib import Path
import sys
import numpy as np

if not __debug__:
    raise RuntimeError("Run without -O")
root=Path(sys.argv[1])


def load(name):
    return json.loads((root/(name+".json")).read_text())


obs=load("measure")
assert obs["sha256"]=="ac2dc60510f8eca34eb1a2806e9d4040d508f79759e14af1354add263b28d273"
assert obs["entries"]==65 and obs["dt_divisor"]==1 and obs["steps"]==189
assert abs(obs["energy_quadrature_defect"])<1.2e-7
v=load("verify_transit")
assert len(v["checks"])==7 and len(v["one_step"])==4
assert max(q["relative_L2"] for q in v["one_step"])<4e-8
assert max(q["pressure_max_error"] or 0 for q in v["checks"])<1.5e-7
rep=load("replay")
curve=np.genfromtxt(root/"curve.csv",delimiter=",",names=True)
assert len(curve)==190 and max(rep["relative_L2"].values())<3e-7
assert rep["max_abs_defects"]["F120"]<1e-8 and rep["max_energy_advection"]<1e-13
assert np.max(curve["Fp1"][97:178])<0<curve["Fp1"][-1]
assert obs["records_and_end"]["189"]["Q4"]>0>obs["records_and_end"]["189"]["Zpp"]
assert [q["status"] for q in load("forecast_original")["results"]]==["local_MAC_FP64","inconclusive"]
local=load("local_bound")[0]
for p in load("forecast_02")["results"]:
    other=next(a for a in local["rows"] if a["k"]==p["k"])
    for k in ("Z","Y","Zpp"):
        np.testing.assert_allclose(other[k],p[k],rtol=0,atol=1e-10)
align=load("align")
for i,(key,prefix) in enumerate([("coarse",""),("fine","half_")]):
    a=align[key]
    mem=load("memory")[i]
    raw=a["accepted"]
    assert a["file"]==mem["file"]==load("mobile_steps")["files"][i]
    np.testing.assert_allclose([raw["J"],raw["share_110"]],
                               [mem["bands"]["1_8"]["J"],sum(q["fraction"] for q in mem["top"][:2])],
                               rtol=1e-10)
    if i==0:
        np.testing.assert_allclose(raw["rho"],v["joint"][0]["rho"],rtol=1e-11)
    for p in load(prefix+"forecast_02")["results"]:
        assert p["time"][0]<p["rk4_time"]<p["time"][1]
        assert p["rk4_endpoint_gaps"][0]<0<p["rk4_endpoint_gaps"][1]
    for item in a["checks"]:
        assert abs(item["rk4_minus_hermite_time"])<1e-7
    pred=a["rk4"]
    for field in ("J","J_m","J_t","rho","retained","share_110"):
        assert abs(pred[field]-a["hermite"][field])<1e-6
    assert 0.00757<pred["retained"]<0.00759 and pred["thermal_110"]["cosine"]<-.9997
    donors=load(prefix+"donors")
    assert donors["file"]==a["file"] and donors["fields"]["L2"]<4e-7
    assert max(r[1] for r in donors["group_checks"])<1e-12
    assert donors["stage_sum_defect"]<1e-12
    np.testing.assert_allclose(raw["retained"],donors["retained_mobile"],rtol=1e-10)
    for rank in donors["LL_rankings"]:
        k=rank["k"][1]
        assert rank["largest"][0]["inputs"]==[[0,-k,0],[1,2*k,0]]
        assert rank["largest"][1]["inputs"]==[[0,k,0],[1,0,0]]
    work=load(prefix+"transfer")
    assert work["file"]==a["file"] and max(work["checks"])<1e-12
    np.testing.assert_allclose(pred["energies_110"],[work["E_first"],work["E_final_local_RK4"]],rtol=1e-10)
    assert abs(work["energy_defect_fraction"])<1e-5 and work["fields"]["L2"]<5e-6
    np.testing.assert_allclose(sum(work["work"].values())+work["discrete_energy_defect"],work["delta_E"])
    assert work["work"]["interaction_120"]<work["work"]["interaction_100"]<0
    for exchange,term in zip(work["exchanges"],["interaction_120","interaction_100"]):
        assert abs(sum(exchange.values()))<1e-12
        assert abs(exchange["pair_110"]-work["work"][term])<1e-12
    assert work["max_exchange_defect"]<1e-12
    assert .76468<work["fraction_of_net_drop"]["interaction_120"]<.76470
    route=work["route120"]
    assert abs(route["E_second"]-route["E_second_local_RK4"])<1e-8
    assert 0<route["net"]<.1*route["from_110_triad"]
    bound=load("floor")[i]
    assert bound["file"]==work["file"] and bound["other_projection"]<0
    assert .9500<bound["fractions_of_J_pairs"]["both"]<.9501
    assert .8222<bound["fractions_of_J_band"]["both"]<.8223
    assert abs(bound["measured_error_projection"])<=bound["error_cap_from_measured_L2"]
for case in load("sign_test"):
    assert case["flux_u"]<0<case["flux_negative_u"]
diff=align["coarse_minus_fine"]
assert diff["abs_ratio_reduction"]>1000
assert abs(diff["accepted"]["residual_after_shifts"])<1e-6
assert diff["rk4"]["delta_rho"]<0<diff["rk4"]["delta_rho_simpson"]
assert 1e-6<diff["rk4"]["field_errors"][1]["H2_common"]<4e-5
if "--cpu" in sys.argv:
    match=load("match")
    assert match["mobile"]==obs["sha256"] and match["fields"]["177"]["L2"]<2e-7
    assert match["cpu"]=="0747325d3a98c7be0b72f2eb52c283798272c550a29b0d8b3ef89af395442134"
    g=load("grid")
    assert g["cpu96_sha256"]=="84cbbb82a8b92a8209441fde17c745dc5c14235bba6e4286775b75757f4638ef"
    assert .067<g["spatial"]["rk4"][2]["H2"]<.068
print("PASS · MAC 64³ · Δt i Δt/2" + (" · CPU 64³ i 96³" if "--cpu" in sys.argv else ""))
