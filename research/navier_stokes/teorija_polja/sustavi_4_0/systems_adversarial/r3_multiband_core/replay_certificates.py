"""Replay the exact archived certificates through the original CORE auditor."""
import json,sys,hashlib
from pathlib import Path
from fractions import Fraction as Q
from integration.ns_residual_audit import audit
from integration.runtime import Budget,INTEGRATION_VERSION
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(100000)
root=Path(__file__).resolve().parent
src=hashlib.sha256((root/"r3_multiband_core.py").read_bytes()).hexdigest()
count=passes=0
for f in sorted((root/"certificates").glob("*.json")):
    v=json.loads(f.read_text());t=v["task"];c=v["certificate"];z=v["verdict"]
    assert t["source"]["sha256"]==src
    x=audit(t,c,Budget(120))
    assert hashlib.sha256(json.dumps(x,sort_keys=True,separators=(",",":"),ensure_ascii=False).encode()).hexdigest()==z["native_audit_sha256"]
    assert x["outcome"]==z["core_outcome"]
    if z["status"]=="PASS":
        assert x["outcome"]=="CONDITIONAL_ENVELOPE"
        assert Q(z["physical_chi_minus1_over_nu_upper"])<2
        assert Q(z["physical_chi_minus1_over_nu_upper"])==Q(z["reference_chi_minus1_over_nu_upper"])+2*Q(x["error_upper"])/Q(t["viscosity"])
        passes+=1
    else:
        assert z["physical_chi_minus1_over_nu_upper"] is None or Q(z["physical_chi_minus1_over_nu_upper"])>=2
    count+=1
    print(f.stem,z["status"])
print(INTEGRATION_VERSION,count,passes)
assert count==21 and passes==19
