# Gaussian a-family, calibrated growth-rate obstruction, and exact dynamic compatibility

26 Dec 2026. **DOKAZANO** for the specified smooth finite-energy R³ initial fields and exact local NS derivatives. It only rules out specified rigid growth prescriptions, not general singularity. User's new H=A/Z³ and D=(log H)' are distinct from earlier enstrophy H and the quantities labelled D in previous notes. ν>0.

## 1. Exact Gaussian moments

Take g_a=e^(−r²/2)[x(1−y²), y(x²−1)+azx², −ayx²], u=βg_a, s=a². This is solenoidal for every real a: the first two components are curl(e^(−r²/2)xy e3), and the last two a-dependent components are −a curl(e^(−r²/2)x² e1). Thus no pressure contribution to pairings with L^j u, L=−Δ.

Polynomial Gaussian derivative ∂_j(e^(−r²/2)p)=e^(−r²/2)(∂_j p−x_j p). For quadratic integrals divide by β²π^(3/2), and for cubic pairings by β³(2π/3)^(3/2). Gaussian monomial weights are products of (2k−1)!!/2^k and (2k−1)!!/3^k respectively; odd exponents vanish. With exact derivative and signed convection −(u·∇)u, the resulting coefficients are

    U=(3+3s)/4, Z=(27+19s)/8, A=(297+185s)/16,
    B=(3861+2349s)/32,
    P=4s/27, GA=32s/27, GB=176s/27,
    ||L²g_a||²/π^(3/2)=(57915+35739s)/64.

All quadratic and cubic pairings are even in a by the physical z-reflection; polynomial degree at most two and three respectively, hence affine in s. The last line is an evaluation on this fixed explicit Schwartz field, not a higher-norm estimate or an allocated physical debit. For a=1 recover the numerical coefficients asked by the user exactly.

Define α=β(2/3)^(3/2)/ν. In the formulas below raw moments U,Z,A,B denote their displayed normalized coefficients when we state a rational number. From actual NS:
    Z'_NS/(νβ²π^(3/2))=2(αP−A),
    A'_NS/(νβ²π^(3/2))=2(αGA−B),
    B'_NS/(νβ²π^(3/2))=2(αGB−exact fourth moment).
No unknown pressure has been discarded: Lu,L²u,L³u are solenoidal, but time differentiation of P and GA DOES retain the actual projected acceleration.

## 2. First calibrated selfsimilar U,Z gate

For u(x,t)=β q(t)g_a(qx), q'=κq³, energy matches initially iff k=κ/ν=2Z/U=(27+19s)/(3(1+s)). Initial Z growth matches iff α=(A+kZ/2)/P for s>0; a=0 has P=0 so no positive calibrated growth. Since GA=8P, the actual D at the calibrated profile becomes

    D/ν=16 − 2B/A + k(8Z/A−3)
       = [(3(1+s)(891+611s)−(27+19s)(459+251s))]/[3(1+s)(185s+297)]
       = −8(367s²+1374s+1215)/[3(s+1)(185s+297)].

Uniform strict bound for every finite s>0:
    185(367s²+1374s+1215)−367(s+1)(185s+297)
       =77296s+115776>0.
Thus D<−2936ν/555, with that limiting supremum as s→∞. This is an incompatibility only for this initial family *when requiring the specified U,Z rigid-rate match*. It imposes no sign of generic actual NS D.

For s=1, k=23/3, α=2817/8 gives Z' normalized=529/12 both required and actual, A'_NS=10717/24 vs A'_req=5543/8, difference −739/3, D/ν=−5912/723. B'_NS=79871/48 vs rigid B'_req=119025/16. The exact independently evaluated full pressure D′ can have positive sign, as in the separate Gaussian Leray audit 95e118a4; no persistent negative D.

## 3. Alternative calibrated amplitude passes D=0

For a=1 and α=694089/2840 (β=α(3/2)^(3/2)ν), the actual derivatives of the normalized moments are
    Z'=17273/1420>0, A'=542973/2840>0, B'=1474143/5680.
Exact D=0, but
    B'/B−5Z'/Z=−3395044ν/367425,
    GA/A−ν(B/A+c)=−703ν/1065.
Here c=23/6,m=241/46,γ=529/723, j=J_E/A=3427/2169. The requested actual *pre-j* net source
    n=GA/A−νc(3−γ)=ν(708316/769995)>0.
Do not conflate n with the full net n−νj=−703ν/1065. This new amplitude matches the internal A/Z growth ratio, not the previous full U,Z rigid calibration: the energy-calibrated κ remains fixed by shape. It illustrates the signed channel bookkeeping rather than universal feedback.

## 4. Actual dynamic D′ without an assumed higher norm bound

For real smooth prefixes let g=GA/A,p=P/Z,b=B/A,m=A/Z. Put α_A=A'/A=2(g−νb), α_Z=Z'/Z=2(p−νm). Then

    D=α_A−3α_Z,
    D′=2(GA′−ν B′)/A−6(P′−ν A′)/Z−α_A²+3α_Z².
    if D=0: D′=2(GA′−ν B′)/A−6(P′−ν A′)/Z−6α_Z².

The exact derivative pairings are
    N_t=−𝓟[(u_t·∇)u+(u·∇)u_t], u_t=N−νLu,
    P′=<N_t,Lu>+<N,L u_t>,
    GA′=<N_t,L²u>+<N,L² u_t>,
    B′=2< L^(3/2)u,L^(3/2)u_t>.
All are identities on existing smooth prefixes. They include actual pressure inside u_t; no C4 upper, uniform higher derivatives or presumed sign. Evaluating a fixed explicit smooth witness is not using an a priori C4 bound. Higher time derivatives use repeated full product rule with genuine Leray projection; do not omit newly generated modes, and do not infer D′ from H¹-only interval errors.

Finally, from the exact j and n identities,
    n−νj = ½(log(AU))′ = D/2 + (3/2)Z'/Z − νc.
On true growing records replace Z'/Z by M'/M at that instant. This identity is NOT a licence to consume full j again; the stipulated remainder n before j must still be bounded on its actual unpaid mask. It also shows why matching D=0 alone cannot force a nonpositive net. The actual compact-localized CORE D=0 and double D=D′=0 witnesses (64689cd3) have positive critical production and both channel derivatives while the next D″ has its own strict sign. Other genuine witnesses cross D in both directions. No general monotonicity.

Reproduce with verify_gaussian_singularity_rate_compatibility.cjs and verify_gaussian_a_family_rate_compatibility.cjs. The latter runs 100 exact rational points as regression; the affine-in-s and numerator identities above prove the entire family formula. No global proof, full J_E/A and ¾D3 preserved.
