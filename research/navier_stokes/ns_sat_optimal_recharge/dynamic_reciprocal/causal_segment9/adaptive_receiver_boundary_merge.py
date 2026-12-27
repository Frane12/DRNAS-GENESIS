#!/usr/bin/env python3
"""Merge only same-lane contiguous native block sidecar output, no overlap debit."""
import argparse,json,math
from pathlib import Path
from adaptive_receiver_boundary_ledger import totals,close
def main():
    p=argparse.ArgumentParser();p.add_argument("--root",required=True);p.add_argument("--out",required=True);a=p.parse_args()
    roots=Path(a.root);blocks=[]
    for stem in ("08835","08845","08855"):
        f=roots/f"adaptive-boundary-{stem}"/"adaptive_boundary.json";blocks.append(json.loads(f.read_text()))
    out={}
    for lane in ("N384-primary","N384-half","N448-spatial"):
        acc=[]
        for block in blocks:
            b=block["lanes"][lane]["rows"]
            if acc:
                assert abs(acc[-1]["t"]-b[0]["t"])<1e-13
                for k in ("Z","U","M_sampled","U_donor","U_high","N_donor","N_high","viscosity_high"):
                    close(acc[-1][k],b[0][k])
                acc.extend(b[1:])
            else:acc+=b
        assert abs(acc[0]["t"]-.08825)<1e-13 and abs(acc[-1]["t"]-.08855)<1e-13
        assert len(acc)==(31 if lane=="N384-half" else 16)
        out[lane]=dict(rows=acc,integrals=totals(acc))
    primary=out["N384-primary"];controls={}
    for lane in ("N384-half","N448-spatial"):
        r=out[lane]["rows"][::(2 if lane=="N384-half" else 1)]
        assert all(abs(a["t"]-b["t"])<1e-13 for a,b in zip(primary["rows"],r))
        controls[lane]={key:max(abs(a[key]-b[key]) for a,b in zip(primary["rows"],r)) for key in ("U_high","U_donor","N_high","N_donor","viscosity_high","viscosity_donor")}
        controls[lane]["cumulative_differences"]={k:out[lane]["integrals"][k]-v for k,v in primary["integrals"].items() if isinstance(v,(float,int)) and not isinstance(v,bool) and out[lane]["integrals"][k] is not None}
    report=dict(scope="Exact native shell memberships, floating signed receiver aggregates; three contiguous own-history blocks .08825→.08855, no double count at shared endpoints. Sampling and trapezoid numerical, no donor-resolved triads or continuum record. Fixed donor and adaptive split separate ledgers.",lanes=out,controls=controls)
    Path(a.out).write_text(json.dumps(report,indent=2));print("ADAPTIVE_BOUNDARY_CUMULATIVE",json.dumps({k:v["integrals"] for k,v in out.items()}),flush=True)
if __name__=="__main__":main()
