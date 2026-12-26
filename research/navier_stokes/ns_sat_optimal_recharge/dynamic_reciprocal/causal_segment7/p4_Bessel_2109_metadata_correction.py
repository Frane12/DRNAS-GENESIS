import json,hashlib,copy,sys
from fractions import Fraction as F
from pathlib import Path
from original_axial_highorder_h1_exact import initial,verify,l2square
sys.set_int_max_str_digits(0)
old=json.loads(next(Path("old").rglob("p4_Q_A_over_Z5third_2109.json")).read_text());new=copy.deepcopy(old)
u=initial();verify(u)
mom=[l2square(u,j) for j in range(4)]
assert mom==[F(99,16),F(137,16),F(219,16),F(401,16)]
def enc(x):return dict(exact=str(x),preview=float(x))
assert old["initial_moments"][:3]==list(map(enc,mom[:3]))
assert old["initial_moments"][3]==old["rows"][-1]["bessel"]["Bd_over_CB"]
new["initial_moments"]=list(map(enc,mom))
assert {k:v for k,v in old.items() if k!="initial_moments"}=={k:v for k,v in new.items() if k!="initial_moments"}
rows_sha=hashlib.sha256(json.dumps(new["rows"],sort_keys=True,separators=(',',':')).encode()).hexdigest()
Path("p4_Q_A_over_Z5third_2109.json").write_text(json.dumps(new,indent=2))
print("METADATA_ONLY_CORRECTION",new["initial_moments"],"all other fields exact equality",len(new["rows"]),rows_sha)
