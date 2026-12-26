"""Compare existing signed matrix and triad bounds on capture stress cases."""
from fractions import Fraction as Q
from copy import deepcopy
import json,sys,time
import irs22_continuous_bridge as b

def main():
    scale=Q(sys.argv[1]);method=sys.argv[2]
    tasks=json.loads((b.ROOT/"research/challenges/DRNAS_IRS_18_ADAPTIVE_SPECTRUM.json").read_text())["task"]["tasks"]
    task=deepcopy(tasks[0])
    for mode in task["modes"]:
        mode["amplitude"]=[str(Q(v)*scale) for v in mode["amplitude"]]
    nu,_,w=b.ns.parse(task)
    deadline=time.monotonic()+300
    def check():
        if time.monotonic()>deadline:raise TimeoutError()
    cert,attempts=b.h.energy_matrix_search(task,w,check,triad=(method=="triad"))
    print(json.dumps(dict(scale=str(scale),method=method,status="CANDIDATE_REQUIRES_REPLAY" if cert else "UNKNOWN",certificate=cert,attempts=attempts,scope="existing signed energy matrix or triad comparison; no new pressure Hessian closure")),flush=True)
if __name__=="__main__":main()
