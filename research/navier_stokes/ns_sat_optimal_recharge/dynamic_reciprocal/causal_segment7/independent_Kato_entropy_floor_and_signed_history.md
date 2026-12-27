# Independent Kato / entropy floor audit
For unforced incompressible Navier–Stokes on R³, ν>0, smooth finite-energy prefix, nonzero datum with ω0=curl u0∈L¹ (in particular CMI rapidly decaying smooth data with derivative decay). U=||u||²₂, Z=||ω||²₂, U'=-2νZ. No uniform lower U assumed.

## Exact cutoff proof
Use nonnegative compact smooth cutoff φ_R(x)=φ(x/R), φ=1 near origin, 0≤φ≤1. For δ>0 define convex Φδ(w)=sqrt(|w|²+δ²)−δ, with |DΦδ|≤1 and Φδ≤|w|. Material vorticity equation D_tω=Sω+νΔω yields
(D_t−νΔ)Φδ(ω) = DΦδ·Sω−νΣ D²Φδ[∂jω,∂jω] ≤ |Sω|.
Integrate compact cutoff; because div u=0, flux boundary ≤C R^-1 ||u||₂||ω||₂, diffusion boundary ≤ν||Δφ_R||₂||ω||₂ = Cν R^-1/2 ||ω||₂. Both integrated errors →0 on each finite smooth prefix by energy and Cauchy. The source over whole domain ≤||S||₂||ω||₂=Z/sqrt2 by exact div-free strain norm identity. δ→0 by domination on each R; R→∞ by Fatou/nonnegative cutoffs. Hence
||ω(t)||₁ ≤ ||ω0||₁ + 1/sqrt2∫₀ᵗZ ≤ ||ω0||₁ + U0/(2sqrt2 ν)=M1.
This does not require previously knowing ω(t)∈L¹ to pass to whole-space. No use of D3, JE/A, or higher moment. On a nontrivial regular prefix U,Z>0 before terminal degeneration; for actual zero state later uniqueness gives zero continuation.

## Exact Jensen lower bound
Let ρ=|ω|²/Z probability density, ε>0 fixed within history, B=∫ρ log(1+ρ/ε), C0=∫[ρ−ε log(1+ρ/ε)], Be=B−C0. On {ρ>0}, x=ρ^-1/2; complement has zero ρdx measure. Eρ[x]=∫sqrtρ=||ω||₁/sqrt Z≤M1/sqrt Z. f(x)=log(1+1/(εx²)) convex decreasing on x>0: f'=-2/[x(1+εx²)], f''=2(1+3εx²)/[x²(1+εx²)²]>0. Jensen and monotonicity yield B≥log(1+Z/(εM1²)). Entropy relation Be≥B/2 follows pointwise from log(1+h)≥2h/(2+h), h≥0; so
Be ≥ (1/2)log(1+Z/(εM1²)).
This is stronger than a constant entropy floor but is dependent on genuine initial L¹ vorticity. Mere C∞ finite energy does not imply L¹ vorticity, so do not transfer the claim to that broader class. Formula controls Z from above in terms of actual Be, not from energy alone.

## All-history consequence
Use previously verified exact Be entropy balance in energy clock s=log(U0/U), ds=2ν c dt, c=Z/U, Y=K/(νcBe), De=D/(cBe)≥0:
log Be(s)−log Be0=∫₀ˢ(Y−2De)dσ.
On permanent Y≤0 from s0 onward, Be(s)≤Be(s0), hence Z≤εM1²(exp(2Be(s0))−1) uniformly on that tail. More general (no permanent sign, infinitely many transitions permitted): if sup_s∫₀ˢ Y_+ dσ≤C, then Be≤Be0exp C and Z≤εM1²(exp[2Be0exp C]−1). Thus H¹ bound and ordinary strong continuation follow on finite T* in that sufficient sector, even without lower U assumption. No claim this integral bound is proved universally.
Conversely any divergent enstrophy sequence in a hypothetical singular history requires
∫₀ˢ(Y−2De)dσ ≥ log log(1+Z/(εM1²))−log(2Be0).
Along Z→∞ this necessarily diverges (in log-log scale), hence ∫Y_+ diverges as well. If actual Z(t) tends∞, the signed integral tends∞; if only limsup, state sequence version. This exact necessary signed entropy regeneration can sharpen the adversarial target; no false deduction of its impossibility.
Finite-energy budget alone does not impose a sign or bound on accumulated Y. The original signed alpha closure and global regularity remain OPEN. No new use of J_E/A or reserved 3/4 D3.
