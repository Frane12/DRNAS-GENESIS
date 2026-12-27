# Independent passive-scalar split entropy floor
Stronger than the previous initial L¹ vorticity argument: for nontrivial initial divergence-free H¹ finite energy, no ω0∈L¹ needed.
 
Let u smooth on a regular finite prefix and f=|ω|. Kato's distribution inequality (Dt−νΔ)f≤|Sω| follows from convex sqrt regularization; f∈L∞_loc L². Solve passive scalar transport-diffusion (Dt−νΔ)a=0 with a0=f0, preserving a≥0, ||a||²₂≤Z0. Existence and contraction on regular prefixes follow from the standard scalar energy construction, e.g. smooth nonnegative L² data approximations, divergence-free transport and positive-part maximum principle; no smoothness of |ω0| at zeros is required. With smooth u on any compact positive-time interval all scalar regularizations justified; initial traces in L² permit starting at zero. This uses no additional NS physical budget.
 
For h=(f−a)_+, apply positive-part convex scalar Kato inequality to the difference: (Dt−νΔ)h≤1_{f>a}|Sω|≤|Sω|, h0=0, 0≤h≤f and f≤a+h. One can regularize both norm and positive part; chain inequalities remain valid upon passing to distributions with nonnegative test functions. Integrate with φ_R=φ(x/R) as prior audit: boundary transport ≤CR^-1√U√Z, diffusion ≤CνR^-1/2√Z, because h≤f; both vanish over any finite prefix. Source ∫|Sω|≤Z/√2. Hence ||h(t)||₁≤Mb=U0/(2√2ν), uniformly on actual smooth history, despite f itself possibly not L¹.
 
For ρ=f²/Z and any R>0, split low density {ρ≤R} into f≤2a and f>2a. In first, ∫ρ≤4||a||²₂/Z≤4Z0/Z; in second, h≥f/2 and f²≤2√(RZ)h, so ∫ρ≤2Mb√(R/Z). Therefore
∫_{ρ≤R}ρ ≤4Z0/Z+2Mb√(R/Z).
Set R=Z/(64Mb²), well-defined for nonzero U0, ν>0. If Z≥16Z0, the right side≤1/4+1/4=1/2. High density mass≥1/2 gives
B=∫ρ log(1+ρ/ε)≥(1/2)log(1+Z/(64εMb²)),
Be≥ B/2≥(1/4)log(1+Z/(64εMb²)).
No assumption of global L¹ norm, bounded U away from zero, higher moments or monotonicities. Initial H¹ (finite Z0) is required; smooth finite energy alone without H¹ is not silently included. Trivial datum u≡0 handled separately.

Exact all-history entropy law log Be−log Be0=∫(Y−2De)ds. Consequently if ∫Y_+ ds uniformly bounded by C, then for all actual times
Z≤ max{16Z0,64εMb²[exp(4Be0 exp C)−1]}.
This sufficient continuation criterion allows arbitrarily many sign transitions and incomplete cycles; permanent Y≤0 is special. A hypothetical divergent Z sequence requires along that sequence
∫(Y−2De)ds ≥ log log(1+Z/(64εMb²))−log(4Be0)→∞.
Thus every singular candidate in H¹ class needs genuinely divergent signed entropy regeneration, not merely large instantaneous normalized pressure terms. This is a new necessary restriction, not a contradiction: no general upper bound for this signed integral has been proved. GLOBAL REGULARITY OPEN. J_E/A and 3/4 D3 untouched.
