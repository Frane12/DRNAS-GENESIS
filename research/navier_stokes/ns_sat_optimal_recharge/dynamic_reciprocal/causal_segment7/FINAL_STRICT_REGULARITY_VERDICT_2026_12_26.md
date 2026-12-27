# FINAL STRICT REGULARITY VERDICT — 26 Dec 2026

**GLOBAL REGULARITY — OPEN.** This is a mathematical verdict, not a judgment of numerical plausibility. The present argument does not prove or disprove 3D Navier–Stokes existence and smoothness. All full J_E/A and original 3/4 D3 remain protected; no new dissipation debit.

## 1. Domain, actual solution, standard continuation

CMI formulation (C. L. Fefferman, *Existence and Smoothness of the Navier–Stokes Equation*, https://www.claymath.org/wp-content/uploads/2022/06/navierstokes.pdf ) asks in case (A) for global smooth finite-energy unforced solutions on R³, ν>0, smooth solenoidal initial data satisfying the stated rapid-decay conditions for every spatial derivative. Those conditions in particular imply H^s for each finite s. Mere smoothness plus finite kinetic energy alone is not automatically every H^s; the target here is the CMI admissible class.

Take a unique local strong/smooth solution from admissible u0 and let T* be maximal smooth existence; on each compact prefix derive actual identities without assuming continuation. Z=||∇u||², U=||u||²=2E, A=||L_opu||², B=||L_op^(3/2)u||², L_op=−Δ, N=−Π(u·∇u), P=<N,L_opu>, GA=<N,L_op²u>, g=GA/A, p=P/Z, c=Z/U, m=A/Z, b=B/A, γ=c/m. Nonzero solution or restrict prefix to U,Z,A>0; zero state is regular. Then U′=−2ν Z, Z′=2P−2νA, A′=2GA−2νB, j=J_E/A=b−2c+cγ>=0 by exact energy-centered spectral square, n=g−νc(3−γ). n−νj=g−ν(b+c). All primes time actual; no resetting.

Given uniform Z, H¹ norm is uniformly bounded because U≤U0. Standard local H¹ strong existence and continuation use a lifespan depending only on ν and the H¹ bound, not unknown high norms. The local energy estimate follows from |P|≤C||∇u||₂^(3/2)||L_opu||₂^(3/2)=C Z^(3/4) A^(3/4) using Sobolev and interpolation, so Z′+νA≤(27/16)C^4ν^(−3)Z³ (optimization of 2C Z^.75 A^.75−νA). With a uniform bound this gives a uniform local time. Re-start the same strong solution at t<T*, use uniqueness to overlap and continue past T*, contradiction. Parabolic smoothing and Poisson pressure reconstruction then produce the CMI smooth finite-energy solution. This conditional continuation chain is standard and does not assume global smoothness. The actual unresolved step is uniform Z.

## 2. Original exact record identity and two logically distinct gaps

M(t)=max_{[0,t]}Z; L=log(M/M0); μM=L′>=0 a.e. K_rec=UA/M², Φ=log_+K_rec, Ω={K_rec>1}. K=UA/Z²>=1, strict for nonzero finite-energy R³ because equality would put L² Fourier support on a sphere of Lebesgue measure zero. On growing records μM>0, Z=M a.e., so Ω includes their support; converse not assumed. M locally AC. From exact moment laws,
 (log K_rec)′=2(g−ν(b+c)−μM)=2(n−νj−μM),
 Φ′=2 1_Ω(n−νj−μM) a.e.
Integrate with original true disjoint paid sectors C⊂Ω and R=Ω\C, I_R=∫_R n. This uses actual ownership, not a numerical illustrative mask. Then
 Φ +2L +2ν∫Ω j +2ν∫C c(3−γ)=Φ0+2∫C g+2 I_R,
 D=L−I_R=(Φ0−Φ)/2+∫C g−ν∫Ω j−ν∫C c(3−γ).
All nonnegative terms retained; same full j and no duplicate cost. If the original paid-source account supplies ∫C g≤C_known(u0,ν,T*) uniformly, D has uniform upper bound. This is the exact accounting conditional on prior verified ownership and constants, not an assertion that all masks have been covered.

A sufficient missing estimate is D≥Φ_margin(L)−C, Φ_margin→∞ (or directly sup I_R<∞). It would imply bounded L by combining with D upper, hence continuation. The weaker proposed bounded-shape HHHH strategy has a distinct conditional scope:
- If D bounded BELOW on the entire prefix (I_R≤L+C), the record ledger yields global bounded K_rec and finite ∫Ωj and ∫C c. This is **not** known unconditionally. Bounded shape itself suffices for the quartic necessary estimates, even without bounding j.
- If K_rec bounded globally and M unbounded, independent Duhamel proof forces ≥3/(128K*) normalized signed new-quartic contribution per sufficiently late disjoint receiving band (7d41623). Deep-low and very-high external/internal leaves have o(J) sums conditional on that bound; anchored pure quartic similarly o(J); actual higher renewal must supply at least linear lower. The exact unresolved necessary contradiction is
   limsup_{J→∞} (1/J)∑_{i=i0}^J G_i^(renewed, surviving HHHH) < 3/(128K*)
  (o(J) sufficient).
- If K_rec UNBOUNDED (even between growing records), Φ unbounded on a sequence; with known paid-source upper the ledger implies D→−∞ along that sequence. Current bounded-shape proof cannot apply. If j diverges, same ledger gives D upper tending −∞ (unless the paid upper itself fails). If negative paid signed n is uncontrolled, D may also decrease. These possibilities are not excluded by the current proof. It is not enough to rule out one bounded-deficit scenario. Need a direct bound for K_rec globally over the same fluid or an independent contradiction in the unbounded regime or a universal desired signed D lower.
- If U(t) decreases to U_*>0, conditional bounded shape and unbounded records imply a positive terminal energy defect ≥U_*/K* (actual full weak endpoint), not currently excluded. If U_*=0, no positive energy floor may be used. Heat-window and split estimates above allow that case. Neither statement rules out all vanishing-energy regimes.

## 3. New two-high exact geometry and conditional vanishing-energy restriction

Every substituted 4-mode interaction obeys k1+k2+k3+k4=0. If max |ki|≥Λ then some other |kj|≥Λ/3. In the actual quartic kernels, all derivative factors can be put on DISTINCT external leaves: in advector substitution on r2,r3, in donor substitution use (r2+r3)·F1=k·F1=−r4·F1 by solenoidality, so r3,r4, in receiver substitution on r2,r4. Pressure multipliers L² contractions (and pointwise Fourier matrix norm≤1), no L∞ Leray assumption.

On a late record window, M_i, U_i, c_i=M_i/U_i. Under global K_rec≤K*: Z≤M_i,A≤K*M_i²/U_i. Fourier L1 bound ||F||1≤C Z^.25 A^.25, hence full absolute quartet contraction ≤C Z||F||1²≤C M_i^2.5 U_i^−.5. If derivative leaf is high its L² norm gains √c_i/Λ by A tail; undifferentiated high leaf in L1 gains (√c_i/Λ)^.5. Two high leaves yield at least product √c_i/Λ for Λ≫√c_i. Heat gain on an outer high leaf or inserted child with |k|≥Λ/3 reduces double window H_i² to C H_i/(νΛ²). Normalized bound ≤C U_i c_i² Λ^−3 D_i, D_i=1+log(M_i/M0)+log(U0/U_i). This tends0 for Λ∼c_i^β, β>2/3 (using fixed reference units and U_i≤U0). If both high leaves inside child and output collapse |k|<Λ/3, both input high tails imply |Nhat|≤C|k| A/Λ^4, leading previously independently derived heat upper C U_i c_i^(9/4) Λ^(−7/2)D_i which also vanishes for β>2/3. This is a conditional improvement of the owner upper cutoff; no overlap with previously paid sectors. A high inserted child also requires two high external leaves up to fixed constants. Distinct leaf threshold choices are a finite partition, not separately charged overlaps. The all-high intermediate growing middle range remains.

Additionally use full kernel heat with receiver λk≥R_i=c_i/2 and parent σ≥λk. Product ≤exp(−νR_i(b_i−r)), and total time double integral ≤∫₀∞ τ exp(−νR_i τ)dτ=(νR_i)^−2. With the absolute quartet bound above, normalize by actual U_i:
 |G_i| ≤ C M_i^2.5 U_i^−1.5 /(ν² R_i²) ≤ C(ν,K*)√(M_i U_i).
Required G_i≥3/(128K*) implies M_i U_i≥c_*(ν,K*)>0 at sufficiently late complete records. This is a genuine necessary restriction for U_*=0 **under bounded shape**; for example it excludes U_i=o(1/M_i), not every vanishing-energy scenario. It does not imply M_i U_i bounded above or G_i sublinear.

## 4. Audit status

- PROVED: original smooth-owner exact ledger identities on prefixes; standard conditional continuation; complete triad/quartet kernel and disjoint receiving labels; conditional low/deep-high exclusions and pure-old-anchor suppression. Numerical and periodic certificates do not replace R³ estimates.
- OPEN: actual normalized higher HHHH sum upper on one whole fluid history, global unbounded-K alternative, and any final universal bound of original D. Also complete prior owner/constant audit must be finished and checked independently before claiming a theorem on all admissible data.
- DISPROVED: universal mandatory intermediate refilling, universal phase rotation, local nonnegative deficit and universal order/sign/monotonic brake, by actual adverse NS witnesses.
- No proof has been produced for an arbitrary CMI admissible datum, so no regularity proclamation, no final purported proof manuscript. This is the precise current verdict and continuation map.

**GLOBAL REGULARITY — OPEN.**
