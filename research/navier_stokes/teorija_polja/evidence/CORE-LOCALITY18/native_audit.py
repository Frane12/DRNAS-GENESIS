"""Native affine audit of exact scalar relaxation only. No PDE proof."""
from pathlib import Path
from fractions import Fraction as F
import json
from integration.controller import Controller
from integration.runtime import Budget

def row(a,sense="<="):
    return {"a":a,"sense":sense,"b":0}

# In units nu K^2: L <= 583/50, A >= 99751/6400, D = 2655/256.
# m=2*h*z, a=h^2, b=z^2. The weighted AM-GM inequality
# m <= 5*a/4 + 4*b/5 follows by (sqrt(5/4)*h - sqrt(4/5)*z)^2>=0.
L=F(583,50); A=F(99751,6400); D=F(2655,256)
assert F(31,45)/F(314,100)**2 < F(53,200)**2
assert F(120)<121
assert A*D-L*L==F(1052231249,40960000)>0
assert A>F(5,4)*L and D>F(4,5)*L
pos=[row({"a":-1}),row({"b":-1}),row({"m":-1})]
cross=row({"m":20,"a":-25,"b":-16})
quad=row({"w":6400,"a":99751,"m":-74624,"b":66375})
bound=row({"w":1})
# Without the weighted cross control, the implication should be refuted.
# At H=4K and worst L, a=b=1,m=2 provides a positive relaxed work.
# Fix a=b and m=2a homogeneously; no claim that an actual NS field realizes it.
A4=F(15,16)*(16-F(19,16))-L
D4=F(15,16)*(4-F(19,16))
assert -A4+2*L-D4>0
q4=row({"w":6400,"a":int(A4*6400),"m":-74624,"b":int(D4*6400)})
tests=[
 ("worst_case_finite_band",pos+[cross,quad],bound,"IMPLICATION_PROVED"),
 ("missing_cross_control",pos+[quad],bound,"IMPLICATION_REFUTED"),
 ("undersized_H_scalar_control",pos+[row({"a":1,"b":-1},"="),row({"m":1,"a":-2},"="),cross,q4],bound,"IMPLICATION_REFUTED"),
]
results={}
for name,premises,conclusion,expected in tests:
    receipt=Controller(Path("locality18_state")/name).run({"kind":"ns_lemma","premises":premises,"conclusion":conclusion},Budget(600))
    result=receipt.get("ns_lemma",{})
    results[name]={"expected":expected,"actual":result.get("outcome"),"receipt":receipt}
    Path("locality18_native_results.json").write_text(json.dumps(results,indent=2))
    print(name,result.get("outcome"),flush=True)
    assert result.get("outcome")==expected,receipt
    assert not receipt.get("physical_validation"),receipt
