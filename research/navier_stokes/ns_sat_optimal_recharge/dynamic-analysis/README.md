# DRNAS NS-SAT — optimal and dynamic recharge: exact viscosity elimination and temporal residual

24 Dec 2026. Scope: full smooth unforced 3D incompressible NS up to any smooth endpoint, normalized domain measure, periodic or suitably decaying R³. New convention E=||u||²/2, Z=||ω||², H=Z′/2=P−D, D=ν||−Δu||², E′=−νZ. B means ||b||², not the earlier vector Sω or the selector B. Old J density is eight times new H_+²/Z³. Static rational witnesses on T³ are not singularities and do not by themselves prove R³ continuum lower bounds. No global proof.

## 1. Exact static reduction, analytic optimization over viscosity

a=−Δu, b=Pσ(u×ω) (full Leray projection), m=Z/(2E), c=a−mu, C=||c||²=2EV, V=||a||²/(2E)−m², r=V/m². Then <b,u>=<c,u>=0 and P=<a,b>=<c,b>. For H>0, P>0, B=||b||²>0 and C>0. Define d=c−b/(2ν), L=ν||d||², δ=4νL/B. Exact

    H=B/(4ν)−νm Z−L,
    δ=||b−2νc||²/B=1−4νP/B+4ν²C/B.

Let ρ=P/√(BC)∈(0,1], x=2ν√(C/B), s=C/(C+mZ)=r/(1+r). Then

    δ=(x−ρ)²+1−ρ²,
    H>0 iff 0<x<2ρs.

Thus for ANY fixed velocity field the whole real viscosity search can be eliminated analytically (not discretized). If r>1, x=ρ is feasible and attains δ_min=1−ρ², ν*=P/(2C). If r≤1, the infimum is 1−4ρ²s(1−s) at excluded H=0 boundary x=2ρs; any strictly active admissible viscosity gives a STRICT larger value (at r=1 infimum 1−ρ²). In particular when r<1, H>0 implies δ>((1−r)/(1+r))². For δ=0 with H>0 one necessarily has b=2νc and r>1; no proof that an instantaneous such field exists or cannot exist.

There is also a sharp algebraic bound at fixed observed η=P/D on H>0. Since B≥P²/C and P−νC>0,

    δ≥(1−2νC/P)²=(1−2r/[η(1+r)])².

Low δ forces η close to 2r/(1+r), not necessarily large η. This bound does NOT hold by this direction when P−νC<0. At δ=0, η=2r/(1+r)∈(1,2). Threshold SAT results in a finite mode panel cannot be extrapolated to all spectra or a continuum. In particular already archived exact adversarial witness δ≈.1451, and subsequent exact search goes still lower; no plausible uniform static gap δ>0.01 survives those verified fields.

## 2. A more physical efficiency variable: net effective power, not δ alone

    K_eff=B/(4ν)−L=P−νC=E m′=B(1−δ)/(4ν),
    H=K_eff−νmZ,
    m′=P/E−2νV.

So δ<1 means positive mean frequency drift, not automatically H>0. At B(1−δ)>0 its relative rate is B′/B−δ′/(1−δ). Lower δ can coexist with falling nonlinear power and H. This is not a hypothetical counterexample: exact tangent of verified ID14 (static archive d8a0b47f46a566761fb0107499e009167866d58f) gives δ′≈−4.6634, B′/B≈−13.8977, H′≈−427988.4, hence (log K_eff)′≈−8.44 while geometric alignment improves.

Mean clock:
    (1/m)′=−B(1−δ)/(4ν E m²).
Its signed integral is bounded by 1/m(0). For disjoint advancing records of m, total ∫ m′/m²≤1/m(0), regardless of count. On the record subset with δ≤δ0<1,
    ∫ L/(E m²) dt =∫ [δ/(1−δ)] m′/m² dt ≤ δ0/[(1−δ0)m(0)].
This is an exact weighted residual clock, NOT a lower cost per recharge, and does not control J action (which contains squared mean growth, with different weight). Do not use the m-clock as a second energy account.

## 3. Material-independent temporal derivative of mismatch, full evolution

Use A=−Δ as operator and C_mix=Pσ Σ_j∂_j u×∂_jω. All fields are from the same full NS solution. w=u_t=b−νa; d=c−b/(2ν) implies
    b=2ν(c−d), w=ν(a−2mu)−2νd.
The identities
    b_t=Pσ(w×ω+u×curl w),
    a×ω+u×curl a=−Δ(u×ω)+2Σ∂_j u×∂_jω,
    Pσ(d×ω+u×curl d)=−Pσ[(u·∇)d+(d·∇)u]
derive the full mismatch PDE (no independent tensors specified):

    d_t=νΔd−Pσ[(u·∇)d+(d·∇)u]−2νm d
          −C_mix+2νm c−m′u.

Both d and c are orthogonal to u globally. Transport is skew in the global L² budget, symmetric strain is signed, pressure gradient is projected out as direct work but is part of actual b and w. Full exact loss identity:

    L′ = −2ν²||∇d||² −2ν<d,Sd> −4νm L
            −2ν<d,C_mix> +4ν²m<d,c>.

The last correlation = E(m′−2νV)/(−2ν): b=2ν(c−d) gives m′=2νV−2ν<d,c>/E. Thus high mean-frequency increase is not by itself a negative sign for L′. Viscous damping and deformation/mixed pressure geometry are kept on one signed ledger. L is absolute; δ is relative:
    δ′=4ν(L′/B−LB′/B²),
    δ″=4ν[L″/B−2L′B′/B²−LB″/B²+2L(B′)²/B³].

With w_t from full linearized NS,
    b_tt=Pσ(w_t×ω+2w×curl w+u×curl w_t),
    d_tt=−Δw_t−m″u−2m′w−m w_t−b_tt/(2ν),
    L″=2ν(||d_t||²+<d,d_tt>), B′=2<b,b_t>, B″=2||b_t||²+2<b,b_tt>.
These are derivatives of actual smooth fields, not independent jet parameters. At δ=0 (B>0), d=0 entails δ′=0 and
    δ″=8ν²||d_t||²/B≥0,
    d_t=−C_mix+2νm c−m′u, with m′=2νV.
Exact δ=0 cannot have strictly negative first/second derivative; an instantaneous optimum departs at quadratic order if this forcing is nonzero. For small nonzero δ, the mixed d·d_tt term AND normalization may have either sign; no universal curvature claim.

## 4. Sustained exact perfection impossible for bounded Fourier support

If δ=0 throughout an open interval for a nonzero smooth solution, then b=2νc and u_t=ν(−Δ)u−2νmu. In particular u is an explicit normalized antiheat trajectory:
    v_heat(t)=exp(ν(t−t0)(−Δ))u(t0),
    u(t)=v_heat(t) ||u(t0)||² / ||v_heat(t)||².
The formula follows by differentiating log||v_heat||²=2νm. If the Fourier support at t0 is bounded (finite set on a torus, compact essential support in R³), this formula and polynomial/Leray identity b=2νc are real analytic in t, hence the identity extends along this explicit analytic orbit to all real t. This is NOT a continuation assumption about arbitrary NS; it extends the assumed exact equality on a specifically constructed bounded-support orbit.

Let Λ>0 be maximal squared frequency (essential supremum in R³). As t→+∞, m→Λ by exponential spectral weighting. In a nonempty lower positive spectral band [λ1,λ2] with 0<λ1<λ2<Λ, ||c_band||≥constant exp(ν(λ1−2Λ)t) for all sufficiently large t, since numerator antiheat grows at least exp(ν λ1 t), denominator at most const exp(2νΛt), and |X−m| bounded below. For any ε<λ1/2, ||u||²≤constant exp(−2ν(Λ−ε)t) by the nonzero highest band, and bounded support Bernstein gives ||b||₂≤C_Λ||u||². Thus b=2νc is impossible in that lower band for large t. For a finite torus spectrum, pick the positive lower shell directly. Any zero Fourier mean is constant by NS, while the assumed antiheat formula damps it when m>0; thus nonzero mean also impossible. If only one shell remains, c=0 and b=0, H=−D<0 and δ undefined. In R³ nonzero L² cannot be supported on a sphere of measure zero. Conclusion: exact δ=0 cannot persist on a nontrivial open interval with H>0 for bounded Fourier support; this does NOT exclude single exact δ=0 instants, approximate δ arbitrarily small, intervals for unbounded support, or repeated near-optimal episodes. The latter is the genuine global obstacle. Antiheat representation for unbounded support may not extend to t→+∞; do not silently use the proof there.

## 5. New energy-orthogonal temporal composite, real closed low-transverse sector

Define v=w+νmu=b−νc=νc−2νd, <u,v>=0, <∇u,∇v>=H+νmZ=E m′. At δ<1, from v=(b+(b−2νc))/2,
    B(1−√δ)²/4 ≤ ||v||² ≤ B(1+√δ)²/4.
So v is physical temporal response with the compulsory net energy decrease along u removed.

From w_t=νΔw−Pσ[(u·∇)w+(w·∇)u] and actual m,
    v_t=νΔv−Pσ[(u·∇)v+(v·∇)u]−νm v−ν²m c+νm′u.
Dot with v: mixed term equals −ν²E m m′. Add derivative of ½ν² E m², using E′=−2νm E. Exactly, the independent nonnegative composite

    C_v=½||v||²+½ν² E m²=W−½ν² E m² ≥0
    C_v′+ν||∇v||²+2νm C_v=−<v,Sv>.

The mixed spectral/temporal term cancels, leaving real mean damping and temporal gradients. This is an alternative whole ledger to Ψ of the preceding report; do not sum paid dissipations as two independent reserves. Furthermore
    ||∇v||²≥(E m′)²/Z=(H+νmZ)²/Z
and thus on H>0 it dominates H_+²/Z. This specifically links temporal dissipation to actual mean spectral redistribution, even when H<0.

Record envelope M=max Z, Γ_v=C_v/M²:
    Γ_v′+ν||∇v||²/M²+2νmΓ_v+2M′Γ_v/M=−<v,Sv>/M².
No artificial refill from descending instantaneous Z. Using div u=div v=0, −<v,Sv>=−<u×v,curl v>. Fix θ∈(0,1). Define low angular sector A_v={|u×v|²≤λ_v(t)Z |v|²}, λ_v(t)=θν²/E(t), with zero v included. This is an instantaneous partition of the signed source, not a new PDE or material assumption. Young:
    −∫_{A_v}(u×v)·curl v
       ≤ θν||curl v||²_{A_v} + λ_v Z ||v||²/(4θν)
       ≤ θν||∇v||² + νm C_v.
Therefore exact partial closed estimate:
    Γ_v′+(1−θ)ν||∇v||²/M²+νmΓ_v+2(M′/M)Γ_v
      ≤ −M^−2 ∫_{B_v}(u×v)·curl v.
Half the natural damping remains; all temporal gradient payments counted once. No derivative of the moving cutoff needed because this is direct source partition. If right-hand signed cumulative positive excess is bounded on every smooth prefix, record action is bounded and H¹ continuation follows via log(M/M0)≤2√(Jrec E0/ν). This would not establish full off-record J without further work. The high sector uses v, NOT original q_ω; cannot identify it with S_B, and λ_v may be very small at high Reynolds. This is a genuine low contribution closed with no assumptions about duration, not a new claimed proof of the high sector.

## 6. Existing same-flow dynamic readout

Combine independently reconstructed Fourier transfer/variance data (commit 9d1ed131a9293b77cb688f47be36b131a991ffb4) and temporal tangent summary (dec41c35efb4c4d0ce802b58aa00277d1a92d1b3), matching exact snapshot source and time. B=2W+2νH+νD; B′=2W′+2νH′+νD′. d0=νZ²/(2E), d0′=d0(4H/Z+2νm). Then L=B/(4ν)−d0−H and L′=B′/(4ν)−d0′−H′. δ′=4ν L′/B−δ B′/B. These are exact scalar reconstructions of the full instantaneous tangent on the same bandlimited fields; not finite-difference temporal extrapolation. For mobile they are tangent of continuous reconstructed velocity, not MAC solver's discrete time derivative.

| snapshot | H | δ | δ′ | L′ |
|---|---:|---:|---:|---:|
|N192 t2|1.46758|.965189|−.002629|+40.8041|
|N192 t2.4|2.03082|.968183|+.019248|+80.6609|
|N192 t2.8|2.23523|.977789|+.022092|+115.779|
|MIX160 t1.632081|3.64073|.933921|+.052545|+21.4223|
|MIX160 t1.634691|3.63212|.934051|+.052459|+21.3784|
|MIX160 t6.04043|−1.85496|1.025207|+.035368|−13.7259|
|TG96 t4.87848|+.001310|.375409|+.044358|−.010131|
|TG96 t15.7818|−.014264|3.090623|+.189776|−.001812|

TG peak near-zero H of interpolant is positive while actual native MAC logged negative; do not call it a certified active record. At the two late examples absolute loss L declines while relative loss δ increases; this illustrates why they must not be equated. δ isn't bounded by 1 for arbitrary viscosity/state. N192 δ increases while η decreases after t2.4, but at t2 derivative of δ negative despite L increasing. Those are exactly signed distinction. No claim monotonicity or universal cumulative compensation.

New adversarial dynamics of actual verified static witness underway, independent of this archive and no replacement of N256. Exact static and native CORE certificates are handled in the NS-SAT archive by the independent task. Older 64,729,6561 and 108 reports must not be upgraded without their exact code and parameters/certificates. 

## Open
The original energy clock, shape storage, spectral variance, actual net-power K_eff, and loss dynamics now have exact equations and real partial closed sectors. A uniform bound on joint high-angle/pressure/geometry recharge remains unproved. Static near-perfect alignment does not supply or refute that cumulative inequality. No global-regularity claim.

### Second derivative, exact zero curvature obstruction
At any nonzero B the exact quotient derivative is δ″=4ν(L″/B−2L′B′/B²−LB″/B²+2L(B′)²/B³), L″=2ν(||d_t||²+<d,d_tt>). At δ=0, d=0 forces δ′=0 and δ″=8ν²||d_t||²/B≥0, not strictly negative. This is a continuum fact at exact equality, not a bound for δ>0. The previously reported 108 negative-curvature witnesses (4096 numerical table, 1240 H>0) could not be independently reproduced yet because exact initial coefficient grid/basis and source scripts are unavailable in their original chat sandbox. The separate search must not present those counts as verified.

Static expansion commit 88339ee4323f93006649becb4ac09602fa644e12 contains exact rational finite panels with 8/12/16/32 positive mode representatives. δ≈.0411453/.00249379/.00004856284/.00002869444 respectively, strict H>0 in each. 14/14 table-CNF native DRNAS CORE 0.1.2 replay accepted by independent checker, no CDCL fallback. This is finite enumeration and native logical proof of those encoded table instances, not interval coverage of arbitrary continuous amplitudes; δ=0 remains unresolved in continuum. Independently verified 8-mode ID14 δ≈.1451, plus exact full time tangent. At ID14, (log K_eff)′<0 even when δ′<0. Latest dynamical runs explicitly use full pseudo-spectral unforced equations with resolution/temporal controls; not a new unrelated branch. Link forthcoming from the independent evolution audit.
