# All-phase mixed-band debit from the weighted D clock

Unforced incompressible NS on R³, smooth finite-energy nonzero initial datum, fixed ν>0. Let E=||u||²/2, Z=||ω||²/2, M(t)=max Z(s) for s≤t, D=||∇ω||², H=Z'=P−νD, dτ=Zdt, F=H/Z². Use the BRAKE-HANDOVER stock wF_++6K, w=(Z/M)^(4/3), r=|ω|, a=(ξ·Sξ)_+, W_j=∫r²a^j, K=(W₃/2)^(1/3)M^-4/3. Its shared pressure and turning measure in dτ is βr²dx with β=w1_{F>0}/Z³+(6K/(ZW₃))a². The K part is gated at K>δ if clipped; at W₃=0 set that part zero. The following absolute debits apply through all phases; no signed cancellation between different sampled trajectories is used.

## A finite weighted palinstrophy clock obtained directly from the equations

Gagliardo–Nirenberg and Young give P≤C Z^(3/4)D^(3/4)≤(ν/2)D+C₁ν^-3Z³. Define A=M^-4/3 Z^-2/3 and B=M^-4/3 Z^(1/3). On each smooth interval Z>0 and M is nondecreasing and locally absolutely continuous. Direct differentiation gives
A H=3B'+4 M^-7/3 Z^(1/3)M'≥3B'.
Consequently
(ν/2)∫₀ᵀ A D dt ≤ C₁ν^-3 ∫₀ᵀ M^-4/3 Z^(7/3)dt +3[B(0)−B(T)]
≤ C₁ν^-3 E₀/(2ν)+3/Z₀.
There is no bound assumed on D, Z, record count, J₊ or ∫F₊. The upper endpoint contribution is nonpositive under the upper estimate; discarding it does not discard a refeeding phase. The now bounded product measure also gives, by Hölder in time,
∫₀ᵀ M^-4/3 Z^(1/12)D^(3/4)dt
=∫(A D)^(3/4)(M^-4/3 Z^(7/3))^(1/4)dt
≤ (∫A D)^(3/4)(E₀/(2ν))^(1/4).
This estimates one particular energy-weighted clock, not the higher-order weighted D clock in CUMULATIVE-PRESSURE02.

## Exact mixed source and both stock weights

Use fixed Fourier cutoff Λ in the *input* velocity, u_L=P_{|k|≤Λ}u and u_H=u−u_L. The pressure Hessian splits linearly according to the sources in −Δp=tr((∇u)²), where q_LH=2 tr(∇u_L∇u_H). Write H_LH=∇²(−Δ)^−1 q_LH. No sharp-ball Lp multiplier boundedness is required: applying Riesz transforms to the entire source, and applying GN directly to the cutoff field u_H with its L² derivative norms controlled by Plancherel, shows
||H_LH||₂ ≤ C L√Z,   ||H_LH||_{9/2}≤C L Z^(1/12)D^(5/12),
where L=Λ^(5/2)√E₀, since ||∇u_L||∞≤C L by Bernstein from kinetic energy. The same norm bounds apply to the pointwise absolute mixed turning field |2(ΠξS_Lξ)·(ΠξS_Hξ)|, bounded by 2||S_L||∞ |S_H|. Pressure orientation satisfies |ξ·H_LH ξ|≤|H_LH|_F everywhere.

For either scalar Bmix, convert βr² from dτ to physical dt. The X contribution is at most
(w/Z²) ||ω||₄² ||Bmix||₂
≤ C L w Z^-5/4 D^(3/4) = C L M^-4/3 Z^(1/12)D^(3/4).
The K contribution is at most
(6K/W₃)∫r²a² |Bmix|
≤ C M^-4/3 (∫r²|Bmix|³)^(1/3)
≤ C M^-4/3||ω||₆^(2/3)||Bmix||_{9/2}
≤ C L M^-4/3 Z^(1/12)D^(3/4).
The first step was Hölder with W₃^(2/3); it cancels the apparent singularity at W₃=0 and is valid with clipping. The weighted D clock above therefore gives finite absolute bounds, uniform in T and record count. No assumption of exact alignment or phase switching is used.

The mixed pressure proof covers all output frequencies of one exact source. If accounting already charged the entire low-output pressure, *do not charge it twice*: decompose H_LH=(H_LH)_low+(H_LH)_high and use the triangle estimate. Its low-output subtraction has an independent bounded estimate by the already-proved angular low-output argument: ||q_LH||₁≤2||∇u_L||₂||∇u_H||₂≤2Z by orthogonality. This avoids applying the sharp high-output projection as an Lp multiplier. The turning expression has an exact signed split TL²+2TL·TH+TH²; its cross has now been bounded absolutely, not silently absorbed into an enlarged high-square term.

**Scope:** mixed input pressure and mixed turning are paid channels, including inactive gaps. All-high pressure and turning, plus signed differential-strain/viscous and adverse alignment terms, are not paid by this estimate. Therefore this is not a global regularity proof.
