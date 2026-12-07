"""Finite native audit of correlated extrema; no continuum regularity claim."""
import itertools,json,pathlib,subprocess,sys,hashlib
from fractions import Fraction as F
out=pathlib.Path("joint09-output");out.mkdir(exist_ok=True)
domain=list(itertools.product(range(4),repeat=4))
# a,b are pressure/rotation upper source at two active strain maxima,
# c,d are nonnegative viscous damping at those same maxima.
def joint(a,b,c,d):return max(a-c,b-d)
def split(a,b,c,d):return max(a,b)-min(c,d)
# The same arithmetic with nonnegative strain gaps and damping at two
# vorticity maxima (different points, never identified with strain maxima).
def jmin(a,b,c,d):return min(a+c,b+d)
def jsep(a,b,c,d):return min(a,b)+min(c,d)
queries=[
 ("strain_joint_worse",lambda a,b,c,d:joint(a,b,c,d)>split(a,b,c,d),"UNSAT"),
 ("strain_joint_strict_gain",lambda a,b,c,d:joint(a,b,c,d)<split(a,b,c,d),"SAT"),
 ("strain_joint_can_be_negative",lambda a,b,c,d:joint(a,b,c,d)<0,"SAT"),
 ("common_argmax_argmin_no_gain_violation",lambda a,b,c,d:a>=b and c<=d and joint(a,b,c,d)!=split(a,b,c,d),"UNSAT"),
 ("vorticity_gap_worse",lambda a,b,c,d:jmin(a,b,c,d)<jsep(a,b,c,d),"UNSAT"),
 ("vorticity_gap_strict_gain",lambda a,b,c,d:jmin(a,b,c,d)>jsep(a,b,c,d),"SAT"),
 ("vorticity_joint_zero_without_zero_pair",lambda a,b,c,d:jmin(a,b,c,d)==0 and a+c>0 and b+d>0,"UNSAT"),
 ("separate_zero_joint_positive",lambda a,b,c,d:jsep(a,b,c,d)==0 and jmin(a,b,c,d)>0,"SAT"),
 ("vorticity_gap_negative",lambda a,b,c,d:jmin(a,b,c,d)<0,"UNSAT"),
 ("both_dampings_positive_no_gap",lambda a,b,c,d:c>0 and d>0 and jmin(a,b,c,d)==0,"UNSAT"),
]
rows=[]
for name,pred,expected in queries:
    allowed=[i for i,x in enumerate(domain) if pred(*x)]
    assert ("SAT" if allowed else "UNSAT")==expected
    clauses=[" ".join(str(-(j+1) if i>>j&1 else j+1) for j in range(8))+" 0" for i in range(256) if i not in allowed]
    src=out/(name+".cnf");cert=out/(name+".cert")
    src.write_text("p cnf 8 "+str(len(clauses))+"\n"+"\n".join(clauses)+"\n")
    raw=subprocess.check_output([sys.executable,"runtime/core/run.py",str(src),str(cert),"--seconds","20","--audit-seconds","20"],text=True)
    (out/(name+".json")).write_text(raw);result=json.loads(raw)
    assert result["status"]==expected and cert.is_file(),result
    rows.append(dict(name=name,status=expected,witness=domain[allowed[0]] if allowed else None,
      allowed=len(allowed),result=result,cnf_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),
      cert_sha256=hashlib.sha256(cert.read_bytes()).hexdigest()))
    print(name,expected,len(allowed),flush=True)
# Exact rational integrated identity in a single Euler-style bookkeeping step;
# NOT a discretization error enclosure or NS trajectory.
count=0
for z,c,d,j in itertools.product(range(9),repeat=4):
    z,c,d,j=map(lambda x:F(x,4),(z,c,d,j))
    h=2-c+(z-1)**2+d
    zp=-z*z-z+c-d
    assert 3*(z-1-j)==-zp-h-3*j
    count+=1
# Exact periodic shear u=(A sin y,0,0), A'=−nu A, sigma=0 at all
# nonzero vorticity, global L=A/2, d_v=nu at |cos y|=1.
shears=0
for A,nu in itertools.product(range(1,17),repeat=2):
    A,nu=F(A,8),F(nu,32)
    L=A/2; sigma=F(0); dv=nu; J=L-sigma+dv
    assert L-J==-nu and J>0
    shears+=1
summary=dict(scope="finite arithmetic and exact periodic shear control; no new PDE trajectory; R3 UNKNOWN",native=rows,
    rational_identity_controls=count,periodic_shear_controls=shears,
    strain_strict=sum(joint(*v)<split(*v) for v in domain),
    vorticity_strict=sum(jmin(*v)>jsep(*v) for v in domain))
(out/"summary.json").write_text(json.dumps(summary,indent=2))
print("NATIVE_JOINT09_VERIFIED",len(rows),"IDENTITY",count,"SHEAR",shears,
      "STRAIN_STRICT",summary["strain_strict"],"VORTICITY_STRICT",summary["vorticity_strict"],flush=True)
