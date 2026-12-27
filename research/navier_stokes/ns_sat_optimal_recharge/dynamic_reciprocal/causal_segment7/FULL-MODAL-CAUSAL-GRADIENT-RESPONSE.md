# Full modal causal feedback: the same energy generates gradients and their delayed viscous cost

25 December 2026. **Uniform absolute receiving-mode action of normalized enstrophy production across ALL Fourier scales, and exact signed causal partition into surviving storage, true viscosity and moving-record transfer.** This strengthens the preceding ONE-ENERGY-ADAPTIVE-NET-TRANSFER-ACTION.md (kinetic transfer at adaptive fine scales) without using the 3/4 D3 master reserve. Not a proof of uniformly bounded R_new or global regularity. Retain the same trajectory, all earlier signed cancellations and the full physical energy balance.

## 1. Actual receiving modes, not independently prescribed tensors

Let u be the existing smooth solenoidal unforced R³ NS trajectory, with E=||u||₂²/2, Z=||ω||₂², A2=||Δu||₂², M(t)=max_{s≤t} Z(s), Z0>0, L=log(M/Z0). Fourier convention unitary; use the full projected nonlinearity N=P_L(u×ω). Previous local smoothing established ||u||∞≤C0 M/Z0, where C0 depends on u0,ν, not the current record or resolution. No uniform bound on physical speed is assumed.

In the actual equation at each k, ∂t û=N̂−ν|k|²û. Let e=|û|²/2≥0 and T=Re(û*·N̂). Then
∂t e=T−2ν|k|²e, ∫T dk=0, ∫e dk=E, 2∫|k|²e dk=Z.
The receiving-mode T contains the entire signed convolution over all interacting triads with exact Leray projection. No triad is omitted. Positive or negative T is allowed; pressure does not separately supply kinetic energy because the actual k·û=0. One may use the two fixed helical projectors A±(k) or any complete fixed orthogonal subdivision; write e_A,T_A for the corresponding pairings and sum over A. The full vector N̂, not an isolated projected evolution of each interacting input, must be calculated. The continuum identities and bounds below hold with this subdivision before any absolute-value estimate across receiving modes.

For gradient G=∇u, S=sym G and Ω=skew G, the actual material equation is
D_t G=−G²−∇²p+νΔG,
D_t S=−(S²+Ω²)−∇²p+νΔS,
D_t Ω=−(SΩ+ΩS)+νΔΩ.
Pressure Hessian is determined by −Δp=tr(G²), not a free tensor. In Fourier at each k, Ĝ=i û⊗k, Ŝ and Ω̂ are its symmetric and antisymmetric parts. Solenoidality gives ||Ŝ||_F²=||Ω̂||_F²=|k|²|û|²/2 and Ŝ*:(k⊗k)=Ω̂*:(k⊗k)=0 exactly, also inside each solenoidal helical component. Thus the same modal e controls the actual modal norms of strain and rotation; their diagonal modal weighted energies have the same T source. This does NOT give equality of pointwise strain and rotation, nor a sign of local pressure-Hessian contraction. Spatial interference and its nonlinear effects remain in the full convolution T. We may not transfer this Fourier orthogonality to the nonlinear polarized J-weighted geometric pressure term.

## 2. New closed source action for *all* receiving frequencies

Define positive h(t,k)=|k|²e(t,k)/M(t)², g(t,k)=|k|²T(t,k)/M(t)²; use identical h_A,g_A for subdivisions. These are diagnostic weights of the same physical modal energy; not new independent stores of joules. Differentiating the actual record weight (a.e. L'≥0 on smooth strips) gives the exact equation
**∂t h=g−2ν|k|²h−2L'h.**
The pressure gradient has not been dropped from the physical dynamics; it is orthogonal in this particular energy pairing. Total ∫h=Z/(2M²), total physical viscous term 2ν∫|k|²h=νA2/M². Normalization term 2 L'h is NOT a physical viscous response.

After full signed receiving-mode convolution is calculated, Cauchy across complete orthogonal subdivisions and k yields
Gabs(t):=∫∑_A |g_A| dk
 ≤ M^-2 ||Δu||₂ ||N||₂
 ≤ (C0/Z0) (sqrt(A2)/M) sqrt(Z).
Here ||N||₂≤||u×ω||₂≤||u||∞sqrt(Z); Fourier projection is contractive. No estimate or absolute sum over individual triads is needed. It follows directly, without assuming the previous weighted palinstrophy bound, that
Gabs ≤ (ν/2) A2/M² + C0² Z/(2ν Z0²).
Integrate the exact h equation on finite existing smooth time prefixes:
∫h(T) + (ν/2)∫₀ᵀ A2/M² + 2∫₀ᵀ L'∫h
 ≤ ∫h(0)+ C0² E0/(2ν²Z0²).
Thus the known weighted palinstrophy clock is recovered using only the actual full nonlinear modal source, the proved local smoothing and the single original energy law. In particular P*=sup_T∫ A2/M² is finite. Substituting it into the pre-Young inequality gives the stronger explicitly resolved action
**∫₀ᵀ∫∑_A |g_A| dk dt ≤ (C0/Z0) sqrt(P* E0/ν).**
Not just net signed integrated P, but the absolute *time and receiving-frequency action after signed convolution*, uniformly over every temporal partition, reactivation and choice/number of orthogonal subdivisions. The full sum is over R³, not only the adaptive fine kinetic sector. No assumption of the eventual sign of production or of a unidirectional cascade. If forced, the common kinetic identity changes; this note uses the unforced case only.

For every family of disjoint time intervals I_n, the action cost A_n=∫_{I_n}Gabs satisfies
A_n ≤ (C0/Z0) sqrt[(∫_{I_n} Z)(∫_{I_n}A2/M²)].
Consequently A_n→0 as n→∞, and the sum of A_n is finite by the known clocks. This is the actual cost of weighted receiving-mode production, not a result about an unweighted peak or its derivative and not an assertion that the next physical episode must be weaker.

## 3. Full causal law, true delayed viscosity versus moving records

For s≤t and fixed k define
K(t,s,k)=exp(−2ν|k|²(t−s)) [M(s)/M(t)]².
Then
h(t,k)=K(t,0,k)h(0,k)+∫₀ᵗ K(t,s,k) g(s,k) ds.
All earlier signed feeding is retained, no resetting at peaks, and no restriction on later positive or negative g. For finite T≥s exact integration of −∂_tK gives
K(T,s,k)+V(T,s,k)+B(T,s,k)=1,
V=∫_s^T 2ν|k|² K(t,s,k)dt,
B=∫_s^T 2L'(t)K(t,s,k)dt.
All three coefficients are nonnegative; each past signed source is partitioned once among its remaining weighted storage, actual viscous loss in that weighted account, and the record normalization transfer. For signed source g the contributions have the sign of that source; the three coefficients do not make a negative feed into positive energy. Integrating in k,s and exchanging integrations is justified by the uniform absolute source action in Section 2; initial weighted storage is finite. It gives the same integrated h equation, not an independently spendable viscous cost.

For any chronological segment I, its surviving contribution at T is ∫_I K(T,s,k)g(s,k)ds. If all s∈I≤T−τ and |k|≥K0, the total magnitude over these receiving modes is at most
exp(−2ν K0² τ) ∫_I∫_{|k|≥K0}∑_A|g_A|.
In particular past high-mode injections have an explicitly controlled exponential physical-memory factor at fixed frequency; faster modes viscously attenuate sooner. Normalization adds only the separately tracked factor M(s)²/M(T)². With no normalization, the same exact Duhamel law for e splits each energy input into e^(−2ν|k|²τ) and 1−e^(−2ν|k|²τ), with exactly one physical kinetic dissipation. The preceding adaptive fine energy transfer estimate provides finite absolute source action for inputs selected at their actual time by the nested/disjoint fine bands (even mode-resolved: pointwise Cauchy before integration works with their scalar Fourier weights). Thus in that sector the physical retained energy and subsequent viscous response can also be followed cumulatively without using the record-normalized attenuation as a physical loss. Near T or at lower k the exponential may be close to one; no uniform response time or compulsory turn is implied. Overlapping episode responses are summed linearly with their original sign, not relabeled as fresh impulses.

## 4. Physical meaning and exact remaining obstacle

The previously closed original energy ledger now has an explicit dynamical bridge to strain/vorticity modal energy and the subsequent viscous response of its generated gradients. The complete pressure projection is retained, and the physical viscous response is separated from accounting motion of record weights. The new uniform weighted production action is compatible with actual arbitrarily high and short impulses. The weight |k|²/M² is essential: it is not the critical J-weighted geometric source, and the first-power absolute action does not bound the square action H_+²/Z³ or the critical Y+Fstar net-stock endpoint. For example at a record ∫h=1/(2M), so a decrease of that normalized total is not an observed physical brake. The remaining strong intermediate-scale compression, mixed viscosity and J-weighted pressure R_new are not bounded by the above identity. A genuine coupled estimate relating their physical peak production to these actual finite actions is still required.

No extra share of the 3/4 D3 reserve is consumed. The conditional continuation argument from the preceding master ledger stays unchanged. No global regularity declaration, no re-opening of the closed memory, and no new sufficient lemma presented as a completed solution.

Companion JS checks 512 rational Fourier strain/rotation/pressure and signed causal impulse ledgers (piecewise constant rates, using any admissible exact survival factor). A finite rational bookkeeping regression is not itself a continuum dynamical proof; Sections 1–3 give the analytic derivation.
