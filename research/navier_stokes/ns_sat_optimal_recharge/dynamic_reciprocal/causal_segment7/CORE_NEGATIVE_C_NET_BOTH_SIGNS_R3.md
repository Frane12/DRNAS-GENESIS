# CORE: negative C, adverse net, and converse on actual compact R³ fields

**DOKAZANO (instantaneous and local time, not infinite same-datum history).** We give smooth compactly supported solenoidal data at fixed U*=||u||²>0 and ν>0, with actual NS growing Z record, C<0, y²>η and either sign of the specified net, and Tα>0. All limits below are as a family of distinct data, not a purported singular history. No additional J_E/A or D3 expenditure.

Definitions: L=-Δ, ω=curl u, q=Sω=ω·∇u, G=∇L^{-1}ω, C=<∇L^{-1}q,G>, H=∇L^{-1}(q-Cω/U), Z=||ω||², A=||∇ω||², P=<ω,q>, p=P/Z, c=Z/U, K=UA/Z², χ=UY/(ν Z²), Y=P-ν A, π=K+χ=p/(ν c), y=(-C/(ν Z))_+, η=U||H||²/(2ν²Z²), ζ=U²||q-pω||²/(2ν²Z³). The target net is
`B=(3+y)η+ζ+(π-y)²/2+2y²-y³`.
For C<0, if y²≤η then B≥5y²+ζ+(π-y)²/2≥0. The converse fails even with all other requested local conditions.

## 1. Two actual wave packets, two rates, one field
Use the compact supported shear+strain construction in CORE_SHARP_HMINUS1_GRAM_ADVERSE_PROJECTED_ALPHA_R3.md, independently for carriers κ=k and κ=k^r with r=99/100. Put b=49/50, a=1/2, d_s=2b+a=123/50. Real C∞ compact envelopes f(κ^b x1,κ^a x2), h(κ^b x3), nonzero. Streamfunction ψ=(A_h/κ) f h sin(κ x1), u_h=(∂2ψ,-∂1ψ,0), A_h~κ^{d_s/2}; independently tune amplitude so limiting wave energy is θU* and (1−θ)U*, θ=1/4. Exact support-containing planar solenoidal supporter u_s=s_i κ^{-b} h_s(κ^a x2)(B1(κ^b x1,κ^b x3),0,B3(...)), B=(-y1,y3) on the wave support, compact via streamfunction cutoff, h_s=1 there. Then S_s=s_i diag(-1,0,1), ω_s=0 on the wave support. Set s_+=s=ν k² π0 θ, s_-=−d s, d>0 fixed. Translate the two full compact packets apart so all physical supports disjoint; choose distance for each k so all inverse-gradient L² cross pairings vanish to required order (translation weak orthogonality for L²). Normalize both wave energies by a common scalar tending to one so total U is exactly U* after supporter contributions and wave/support overlap. One can equivalently solve the positive root of that quadratic normalization while retaining supporter strains exactly; cross energy is o(1) by Cauchy.

Both wave packets have U_i→specified limit, ω_i norm ∼κ√U_i, and higher fixed moments asymptotic to corresponding carrier powers (envelope frequencies o(κ)). ω_i is e3-polarized up to o(κ) in L². For each packet the self q_hh has exact third component zero; writing ψ=h φ, its first two components are h h' (φ1φ12−φ2φ11, φ1φ22−φ2φ12), so ||q_hh||₂=O(κ^{271/100}), ||∇L^-1 q_hh||₂=O(κ^{173/100}), using the exact ∂3(h²) and bounded Fourier multipliers. The latter is not a spectral-gap argument.

Supporter norms: ||u_s||₂=O(|s_i|κ^{-b-d_s/2}), ||∇u_s||₂=O(|s_i|κ^{-d_s/2}), ||L u_s||₂=O(|s_i|κ^{b-d_s/2}); ||q_ss||₂=O(s_i² κ^{-d_s/2}); and using q_ss=div(u_s⊗ω_s), ||∇L^-1 q_ss||₂≤||u_s⊗ω_s||₂=O(s_i² κ^{-b-d_s/2}). Even for smaller κ=k^r and |s_i|~k², these are respectively O(k^{2-2.21r})=o(1), O(k^{2-1.23r})=o(k), O(k^{2-.25r})=o(k²), O(k^{4-1.23r})=o(k³), O(k^{4-2.21r})=o(k²). Exact cross q=s_i Dω_h, D=diag(-1,0,1), because ω_s and its derivatives vanish identically on wave support; all other physical cross terms across the two packets vanish. Thus
`q=s_+ ω_+ + s_- ω_-+o(k³)` in L², and
`∇L^-1 q=s_+ G_+ + s_- G_-+o(k²)` in L².
In the second estimate, Dω_h−ω_h yields a small inverse-gradient norm O(o(1)) times |s_i|: curl representation and directional polarization of localized carrier ±κ yield ||∇L^-1 (D−I) ω_h||₂=o(1), controlling low tails by the curl factor, not a minimal wave number. Likewise G=G_++G_-+o(1). The q self estimates apply to the lower and upper carriers with constants independent of k.

Consequently
- c/k²→θ, K→1/θ=4, p/s→1;
- π→π0, χ→π0−4, Y>0 if π0θ>1;
- C/(sU*)→θ−d(1−θ), hence y→[d(1−θ)−θ]π0 when d>θ/(1−θ);
- η→θ(1−θ)(1+d)²π0²/2 by centered Hilbert variance;
- ζ→0 since the low carrier vorticity is o(k), q_high-pω_high=o(k³), and s=O(k²). All denominator limits are nondegenerate. In particular K fixed, no dependence on an assumed lower terminal energy.

Both constructions have actual pressure obtained from the full NS Poisson equation; no imposed pressure, truncated dynamics or artificial forcing. Smooth compact initial data yield local classical full 3D NS with unique pressure gradient. Positive Y gives strict growing Z record from initial time and locally. Continuity supplies a nonzero (data-dependent) interval of strict signs.

## 2. Negative and positive net
Take d=3, π0=8. Then χ→4, C<0, y→2π0, η→(3/2)π0², y²−η→(5/2)π0²>0,
`B→π0²(13−5π0)<0.`
Here C is genuinely negative while mean stretching P is positive, since low energy receives a stronger negative stretching rate but the high-frequency packet dominates enstrophy. This is not a free arbitrary q assignment.

Take d=3/2, π0=8. Then χ→4, y→(7/8)π0, η→(75/128)π0², y²−η→(23/128)π0²>0, but
`B→π0²[(211/64)−(161/1024)π0]>0.`
Thus the condition y²>η does not determine sign even on full NS fields.

## 3. Tα strict positive without altering the limits
For every fixed sufficiently large k add the auxiliary compact solenoidal packet u_a=Λ^-1 v_a(Λ(x-x_a)) with v_a nonzero fixed smooth compact solenoidal and Λ→∞, translated apart. Then U_a=O(Λ^-5), Z_a=O(Λ^-3), A_a=O(Λ^-1), P_a=O(Λ^-3); q_a norm²=O(Λ^-3), inverse-gradient q_a norm²=O(Λ^-5); B_a=||∇Lu_a||² is proportional to Λ. Choose separation for each Λ to make pressure cross contributions arbitrarily small. For fixed k, renormalize the wave amplitudes slightly to retain U*, as above. All previous strict inequalities remain. In the exact Y' law the positive higher viscosity contribution 2ν² B_a diverges; the other self terms in Y' scale O(Λ^-1) or smaller. Cross pressure Hessian contributions with the compact distant packets vanish with separation, by the decaying Poisson kernel and fixed Λ. Thus the usual Tα=Y'−4Y²/Z (or Z times that expression under the alternate normalization) is strictly positive on a genuine initial NS record. This intentionally uses viscous derivative, not nonlinear quartic regeneration. A' need not be positive (it may become strongly negative); no such claim. Continuity extends these joint strict conditions for short positive time, with pressure and all Fourier modes of the original equations.

## Verdict
These are real smooth finite-energy R³ instantaneous/local witnesses, not a scalar stress realization. They disprove a universal local favorable sign on the negative C sector, even with y²>η and Tα>0 and growing Z records. They equally show negative C/y²>η does not force adverse drift. They do not prove infinite cumulative negative drift or unbounded regeneration of one fixed NS datum. The cumulative bound with data-dependent constant remains OPEN. All previous reserves remain untouched.
