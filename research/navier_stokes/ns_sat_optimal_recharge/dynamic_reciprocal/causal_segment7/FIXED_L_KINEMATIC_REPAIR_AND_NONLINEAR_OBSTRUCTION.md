# Fixed-L kinematic repair: every moment evolves, true nonlinearity still fails

26 December 2026. **DOKAZANO** as a kinematic obstruction to a moment-only proof. **NOT** a solution or counterexample of the unforced Navier–Stokes equations. The actual one-fluid R³ cumulative estimate remains **OTVORENO**. The intentionally adverse construction repairs the finite three-node model's B′ failure by using a real smooth solenoidal field on a fixed spatial Fourier operator and *all* its moment evolution laws, with an explicitly assigned source F. It then identifies the exact incompatibility with the actual nonlinear source.

## 1. Full-space fixed operator and all time-evolving modes

Use unitary Fourier transform, L=−Δ on R³, ν>0. Define the real even, degree-two, solenoidal Fourier polarization

    P(k)=k1 (k × e3),    û_*(k)=P(k) exp(−|k|⁴).

Then u_* is real, even, Schwartz, solenoidal, nonzero. Its exact moments are
    W_j=∫ |k|^(2j)|û_*|² dk
       =(4π/15)2^(-(2j+7)/4) Γ((2j+7)/4) >0 .
The angular integral is ∫(n1⁴+n1²n2²)dΩ=16π/15. Radial substitution s=2r⁴ gives the formula and W_{j+2}=(2j+7)W_j/8. All moments are finite for this explicit profile, not assumptions on any NS trajectory.

Let κ=2ν W1/W0, q(t)=(1−2κt)^(-1/2), t<T*=1/(2κ), and choose a fixed amplitude β>0. Set

    u_h(x,t)=β q u_*(q x),   q'=κq³,
    F_h=∂_t u_h+ν L u_h.

This is one real field history, with q(0)=1 and no reset. Its Fourier field is βq^-2 û_*(k/q). Exact homogeneous differentiation yields

    Fhat_h = (−4κ q² + ν |k|² +4κ q^-2 |k|⁴) û_h.

It is real, even and solenoidal. All moment equations for the *fixed* L now hold identically by construction:
    d/dt ||L^(j/2)u_h||²
      =2<F_h,L^j u_h>−2ν||L^((j+1)/2)u_h||².
In particular U_h=β²W0/q, Z_h=β²W1 q, A_h=β²W2 q³, B_h=β²W3 q⁵, and U_h'=−2ν Z_h, so <F_h,u_h>=0 exactly. There is no moving operator, moment reset, or unverified fourth moment. This is a kinematic identity, not identification of F with actual convection.

## 2. Positive-energy reservoir, same fixed initial field

To avoid relying on E(t) tending to zero, include a real even solenoidal Schwartz heat field v with
    vhat(0,k)=(k × (k × e3)) exp(−|k|²),   v(t)=exp(−νtL)v(0).

Its polarization is pointwise orthogonal to P(k). Hence for all j and all times the cross moment between u_h and v is exactly zero, also between F_h and v. Let u=u_h+v, F=F_h. All exact fixed-L moment laws continue to hold for u,F, with <F,u>=0 and U'=-2νZ. Energy has strictly positive limit U_v(T*)>0. Both parts remain one fixed-data kinematic history; no switching, no new energy.

Take β additionally so that β²W1 κ >2ν A_v(0); since Z_h'=β²W1 κq³ increases while A_v decreases, Z'=Z_h'−2νA_v>0 throughout, so M=Z, X=Z/Z(0) for the actual kinematic record. For any prefix K=UA/Z²>1 by strict R³ spectral Cauchy. No artificial record is used.

## 3. Keep all previously proved instantaneous norm and projection caps

Write m*=W2/W1, b*=W3/W2, p*=κ/2+νm*, g*=3κ/2+νb*. The assigned source produces P_h=Z_h p* q² and G_h=A_h g* q². For the total u,F, P=P_h, G_A=G_h while Z,A,B are larger than their h-values.

Let D_i²=∫|k|^(2i)|[-4κ+ν|k|²+4κ|k|⁴]û_*(k)|² dk, i=0,1. These are explicit finite sums of W_j and all constants depend only on the chosen profile. Then ||F||₂=βq^(3/2)D0, ||∇F||₂=βq^(5/2)D1. Select the fixed β greater than the maximum of

    sqrt[2ν A_v(0)/(κW1)],
    W1 p*/[C_P (W1W2)^(3/4)],
    g*/[C_T (W2W3)^(1/4)],
    D0/[K6 W1^(3/4) W2^(1/4)],
    D1/[K6 W1^(1/4) W2^(3/4)(1+(W3W1/W2²)^(1/4))],

where C_P⁴=64/243, K6=(2/√3)^(3/2), C_T=sqrt(3/(10π)). Then all four corresponding P, tensor GA/A, and N/∇N size envelopes hold strictly for the assigned F for u_h and, as appropriate, u. For the last norm on the total field the monotonic expression can be written K6[Z^(1/4)A^(3/4)+Z^(1/2)A^(1/4)B^(1/4)], so adding v only increases it. This verifies the actual magnitude inequality numerically-symbolically, not the physical tensor contraction for F. In the actual fixed L²/H¹ Hilbert space, <F,u>=0 and both Bessel/resolvent projections follow exactly, using the true field and true resolvent moments. No arbitrarily chosen independent moment vectors are needed. No dissipation double debit.

Since all moment laws hold, all earlier **scalar** common weighted identities apply. For q≥1, Z∼β²W1q, A∼β²W2 q³, B∼β²W3 q⁵; q'=κq³ yields ∫q dt finite and ∫q² dt=(log q)/κ divergent. Thus ∫Z, ∫a (a=A/M²), ∫|G_A/A|/X, and ∫ν(B/A+c)/X all finite. The true weighted log-cost equation is an identity. The unweighted net indefinite storage does not close.

## 4. All unfavorable channels can coexist on this repaired kinematic path

Define c=Z/U, m=A/Z, γ=c/m, V=B/A−m, Δ=m−c, j=J_E/A=V+Δ²/m, n=G_A/A−νc(3−γ). With positive heat energy limit, as q→∞:

    c=O(q), m~m* q², γ→0,
    n~g* q²>0,
    n−νj=(log(AU))'/2 ~ (3κ/2)q²>0.

The equality and asymptotic use the actual U' and A' moment laws; e.g. (log A)'=3κq²(1+o(1)), U'/U=O(q). Hence both unweighted integrals diverge on this one kinematic path even after the full joint cost. Both physical-channel algebraic stocks grow at leading order:

    AV=B−A²/Z ~ β²(W3−W2²/W1) q⁵ (>0 coefficient),
    ZΔ² ~ β² W2²/W1 q⁵.

All heat moments and their derivatives remain finite at T*. The differentiated leading expressions have positive order q⁷ terms, so both stocks are eventually strictly increasing.

The common orthogonal source is also positive and growing eventually. Define ell=m+V/(1−γ), R=(L²−ell L+π_ortho)u with R⊥u,Lu. Since ell/m→b*/m*, the asymptotic normalization is

    <F,R> = G_A−ell P
          ~ β²W2 q⁵ [g*−(b*/m*)p*]
          = β²W2 q⁵ (κ/2)(3−b*/m*).

By strict Cauchy and W2=7W0/8, W3=9W1/8, one has b*/m*=W3W1/W2²=(9/8)W1²/W2² <(9/8)W0/W2=9/7, since W1²<W0W2. Thus the bracket is strictly positive and the differentiated leading coefficient has positive order q⁷. Without the added heat part, positivity at every time follows immediately from F_h=(-4κq²+νL+4κq^-2 L²)u_h and <F_h,R_h>=4κq^-2||R_h||²>0. The heat variant keeps positive limiting energy and preserves this adverse regime near the endpoint.

## 5. The exact full NS incompatibility: parity, not a scalar assumption

For any t<T*, u is even in x because both Fourier polarizations and their scalar profiles are real and even. The true projected convection N(u)=−𝓟(u·∇u) is odd: the derivative of an even field is odd, products preserve this parity, and the Leray Fourier multiplier is even. By contrast F=u_t+νLu is even. Therefore an equality F=N(u) would force both to vanish. But <F,Lu>=P_h>0, whereas <N(u),Lu>=0 by opposite parity. The actual unforced NS solution starting from this initial field has Z'(0)=−2νA(0)<0, while the constructed history has Z'(0)>0. The disagreement occurs at the first full nonlinear dynamics, not at a higher moment. All moment ODEs and Hilbert constraints are insufficient without the full convective coupling. No pressure or forcing has been hidden: the Leray projection explicitly supplies the exact pressure cancellation in the actual nonlinear term. F is **not** claimed to be a physically permissible unforced NS source.

For the special strictly self-similar heat-free ansatz, the more general exclusion of nonzero L³ backward Leray profiles is a known theorem of Nečas–Růžička–Šverák (Acta Math. 176, 1996, 283–294; https://doi.org/10.1007/BF02551584). That theorem is not a proof against arbitrary nonselfsimilar trajectories, and the heat-augmented construction is not an exact Leray profile. Here parity alone supplies a direct, reproducible obstruction for this particular field, without use of any external regularity theorem.

## 6. Status

DOKAZANO: continuum kinematic trajectory on fixed −Δ, exact current and all higher moment identities for assigned F, finite weighted clocks, abstract projection envelope compatibility, simultaneous growth of gradient and orthogonal channels, positive energy limit and exact incompatibility with the *true* nonlinear convection. This extends the prior three-node failure while still not realizing a genuine NS trajectory. OTVORENO: actual fixed-data nonlinear cumulative upper bound on the unpaid mask. These fields are **not NS counterexamples** and do not rule in or rule out singularity. No uniform C4 assumed; all high expressions of the chosen Schwartz profile are evaluated exactly, never charged to a new budget. Full J_E/A and ¾D3 remain intact.
