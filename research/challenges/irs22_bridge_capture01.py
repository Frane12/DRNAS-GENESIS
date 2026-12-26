"""Finite exact bridge search on unscaled and intermediate stress fields."""
from fractions import Fraction as Q
from copy import deepcopy
import json,sys,time
import irs22_continuous_bridge as b

def main():
    scale=Q(sys.argv[1])
    tasks=json.loads((b.ROOT/"research/challenges/DRNAS_IRS_18_ADAPTIVE_SPECTRUM.json").read_text())["task"]["tasks"]
    task=deepcopy(tasks[0])
    for mode in task["modes"]:
        mode["amplitude"]=[str(Q(v)*scale) for v in mode["amplitude"]]
    nu,_,w=b.ns.parse(task)
    diag=b.ns.diagnostics(w,b.ns.nonlinear(w,w),nu)
    print(json.dumps(dict(stage="initial",scale=str(scale),diagnostics=diag)),flush=True)
    result=b.run(task,180)
    cert=result["certificate"]
    if cert is not None:
        assert b.replay(task,cert)
        print(json.dumps(dict(status="REPLAYED_BRIDGE_TO_TAIL_THRESHOLD",scale=str(scale),result=result,scope="specific normalized periodic initial field")),flush=True)
        return
    deadline=time.monotonic()+240
    def check():
        if time.monotonic()>deadline:raise TimeoutError()
    cert,attempts=b.h.renewal_search(task,w,check)
    print(json.dumps(dict(status="RENEWAL_CANDIDATE_REQUIRES_REPLAY" if cert else "UNKNOWN",scale=str(scale),bridge=result,renewal=cert,attempts=attempts,scope="finite search; no arbitrary-data entry or R3 claim")),flush=True)
if __name__=="__main__":main()
