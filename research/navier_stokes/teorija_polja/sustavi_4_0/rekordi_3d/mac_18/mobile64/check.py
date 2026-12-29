"""Regression checks for this specific 64^3 mobile archive only."""
from pathlib import Path
import json
import sys
import numpy as np

if not __debug__:
    raise RuntimeError("Run without -O")
root=Path(sys.argv[1])
def load(name):
    return json.loads((root/(name+".json")).read_text())

obs=load("measure")
assert obs["sha256"]=="2ee753f1512e7bfc9fef5f715b98cc0abad7e8d3246e027875c8c456c68f73a0"
assert obs["entries"]==65 and abs(obs["energy_quadrature_defect"])<2e-8
v=load("verify_transit")
mem=load("memory")[0]
assert v["file"]==obs["file"]==mem["file"] and v["steps"]==377
np.testing.assert_allclose([r["J_M"] for r in v["joint"]],
                            [mem["bands"][k]["J"] for k in ("1_8","2_8","4_8")],rtol=1e-11)
assert max(q["relative_L2"] for q in v["one_step"])<4e-8
assert mem["bands"]["1_8"]["modal_floor_fraction"]>0.98
assert 0.8647<sum(q["fraction"] for q in mem["top"][:2])<0.8648
assert abs(v["joint"][0]["rho"]-.39355083)<1e-7
local=load("local_bound")[0]
for r in load("forecast")["results"]:
    other=next(a for a in local["rows"] if a["k"]==r["k"])
    for k in ("Z","Y","Zpp"):
        np.testing.assert_allclose(other[k],r[k],atol=1e-10)
    assert r["time"][0]<r["rk4_time"]<r["time"][1]
    assert max(r["linear_from_log"],r["linear_matched"])<r["time"][0]
    assert r["width"]<1e-6 and r["rk4_refinement_L2"]<1e-10

replay=load("replay")
curve=np.genfromtxt(root/"curve.csv",delimiter=",",names=True)
assert len(curve)==378 and max(replay["relative_L2"].values())<3e-6
np.testing.assert_allclose(replay["R_integral"],mem["A_R"],rtol=1e-5)
for k,row in obs["records_and_end"].items():
    for ky,tag in [(1,"p1"),(-1,"m1"),(2,"p2"),(-2,"m2")]:
        exact=row["modes_1_ky_0"][str(ky)]
        np.testing.assert_allclose([curve["F"+tag][int(k)],curve["E"+tag][int(k)]],
                                   [exact["F"],exact["energy"]],atol=2e-6)
assert curve["Fp1"][193]<0 and curve["Fp1"][354]<0 and curve["Fp1"][-1]>0
if (root/"match.json").exists():
    match=load("match")
    assert match["cpu"]=="55961641db22180ba3ae19cd00decb2b4449e08dc351bc0cb6f17f39a5514ec1"
    assert match["fields"]["354"]["L2"]<3e-7
    assert match["fields"]["354"]["H2_full"]>1e-6
    assert load("compare_96_1")["measurements"][-2]["common_H2"]>0.06
print("PASS: numerical checks on the archived MAC run. No continuum conclusion.")

