"""Necessary scaling audit, not a reconstruction of the unpublished profile."""
from fractions import Fraction as F
import json
# lambda > 1 is the spatial contraction factor per DSS cycle.
# u scales lambda, Z scales lambda, remaining time scales lambda^-2.
# Energy of a rescaled bounded core scales lambda^-1.
def audit(lam):
    # For exact DSS Z(t_next)=lambda Z(t), clock integral scales lambda^-1.
    # Cauchy Schwarz: Jplus per cycle >= log(lambda)^2 / clock.
    # Therefore normalized lower-bound coefficient grows by lambda.
    rows=[]
    for n in range(12):
        rows.append(dict(cycle=n,Z_ratio=str(lam**n),remaining_time_ratio=str(lam**(-2*n)),
                         core_energy_ratio=str(lam**(-n)),clock_ratio=str(lam**(-n)),
                         J_lower_bound_ratio=str(lam**n)))
    assert all(F(r["clock_ratio"])*F(r["J_lower_bound_ratio"])==1 for r in rows)
    return dict(lambda_ratio=str(lam),rows=rows,clock_geometric_sum=str(1/(1-1/lam)),
                status="SCALING_COMPATIBLE",scope="conditional exact DSS scaling; bounded similarity core energy only; no PDE existence claim")
print(json.dumps(dict(profile_certificate="NOT_AVAILABLE_IN_AUDIT",reported_period="approximately 0.36",rotation_order=19,
                      reported_certificate_sha256="3f7a335b84b6c7631742cacc5343dfcd11cf72f5221ff79b2b9268790b4b22c5",
                      cases=[audit(x) for x in (F(6,5),F(2),F(4))],
                      conclusion="Finite energy clock is compatible with divergent Jplus. A uniform Jplus bound requires additional PDE control."),indent=2))
