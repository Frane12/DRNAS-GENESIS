# TRANSIENT20, second wave: phase closure before the dissipation peak

Let P be total signed stretching, D=||∇ω||², Z=||ω||²/2,
L=||Δω||², H=P−νD=Z', E'=−2νZ and dτ=Zdt, using the full
smooth unforced balances from SELF18. No new DNS.

Where P>0, define y=νD/P, ρ=(log y)' and R=ρ/Z. Exactly,

    ρ=N_D/D−2νL/D−(Q_S−Q_H+νQ_ν)/P,
    H'=(1−y)P'−νDρ.
    (log G)'=D'/D−4ρ−2H/Z.

Thus a transversal downward total H=0 crossing is y=1, ρ>0
with H'=−Pρ. It requires the **relative growth rate** of
viscous stock to exceed that of production at the crossing,
not D'=0 or a peak of D. D can keep rising afterwards.
Nor need G itself peak there: at y=1 its logarithmic derivative
is D'/D−4ρ. Viscosity and nonlinear terms in these expressions
are physically distinct and individually sign-indefinite.
Any archive statement about which term dominates is sampled.

For a fixed-radius near/far split, H_near=H−P_far. A total
crossing is not necessarily a near crossing, and the same
viscous D must not be subtracted twice. If P_near>0, its own
phase ratio is νD/P_near; its forcing uses the near strain
commutator and filtered pressure from LOCAL-DISSIPATION11.
The unforced fixed-radius bound only guarantees total H≤0
from near H_near≤−C_R Z^(3/2), not from near H_near≤0 alone.

Suppose t* is a transversal crossing with P*,Z*>0 and ρ*>0.
Then H(t)=−P*ρ*(t−t*)+o(|t−t*|), so the remaining J+ gained
just before closure is

    J+(t*)−J+(t) = (P*² ρ*²/(3 Z*³))(t*−t)^3 + o((t*−t)^3).

This explains the local end-of-wave shape if transversality is
established; it does not prevent later reactivation.

## Bounded phase potentials and cumulative recharge

For P>νD use z=log(P/(νD)); set z=0 when P≤νD, including P≤0.
Let φ(z)=e^(−3z)(1−e^(−z)). The exact efficient growth is
Q_+=(H/Z²)_+=Gφ(z)/ν³. As zτ=−R a.e. on the active set,
let F_m(z)=∫₀ᶻ φ(s)^m ds for m=1,2. These are bounded phase
potentials, not fitted memory:

    F_1=(1−e^(−3z))/3−(1−e^(−4z))/4 ≤1/12;
    F_2=(1−e^(−6z))/6−2(1−e^(−7z))/7+(1−e^(−8z))/8 ≤1/168;
    (F_m)_τ+a ν^(3m) Q_+^m = 1_(z>0) φ(z)^m (aG^m−R).

This holds without resetting at any inactive or recharging gap;
the positive-part chain rule resolves thresholds and φ(0)=0.
An independently derived finite upper bound on the time
integral of the weighted positive shortfall
1_(z>0) φ(z)^m[aG^m−R]_+ suffices, as would a signed upper
budget. For m=1 this bounds positive log-enstrophy growth;
m=2 bounds J+. The weighting suppresses both near-balance
and inefficient weak-viscosity phases. The statement is not
a proof of the required bound: if one computes the entire
signed remainder from the observed endpoints this becomes
an identity. Its noncircular use needs an independent estimate
on pressure-resolved production and gradient refeeding leading
to R, not assumptions that record peaks or J+ are already bounded.

For example, at an independently chosen pre-response time s,
let K(t,r)=exp(−2ν∫_r^t L/D). The true gradient response is
D(t)=K(t,s)D(s)+∫_s^t K(t,r) N_D(r)dr. An independent lower
estimate of this stock, compared with an upper estimate of
P_+(s)+∫_s^t[Q_S−Q_H+νQν]_+dr, can force total H≤0 before
a prescribed deadline if ν times the former exceeds the latter.
Neither a positive N_D burst nor an upper bound on K implies
the lower response needed; the signs of negative transfer
and higher-gradient loss remain in the comparison. The
condition must be verified before every desired partial peak,
not inferred from later D maxima.

A known exact active initial jet already obstructs making R
necessarily positive: the original periodic a=b=1,c=2 at ν=1/32
has H=7/32, D'=31/16, P'=19/16 and ρ=−311/144.
The established compact R³ localization preserves these strict
signs. This is a true possibility of phase recharging while
dissipative stock grows, not recurrence on the TG trajectory.
No new numerical or solver result is needed for that witness.
