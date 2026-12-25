# Unified adaptive source radius: exact derivative and narrow-gap envelope
This is an analytic refinement of the remaining strong scalar source estimate, not a new unconditional closure. All source/receiver/pair allocations of preceding notes retained.

Let Kμ_R=∂³(G−G*ψ_R), G Newton kernel and ψ_R fixed radial smooth unit-mass scaled mollifier. For any positive source radius R and w=z/R, set F(w)=∂³(G*ψ)(w), which is smooth with bounded derivatives on the unit ball (distributional convolution with test function). Scaling yields
K*ψ_R(z)=R^-4 F(w),
∂_R Kμ_R(z)=R^-5[4F(w)+w·∇F(w)].
For |z|>R, Newton averaging gives K*ψ_R(z)=K(z), so the radius derivative vanishes there. The derivative formula extends smoothly for each R>0 (the singular K independent of R has disappeared); the bound is
|∂_R Kμ_R(z)|≤C R^-5 1_{|z|≤R}.
Hence
∫₀∞ sup_{|z|=r}|∂_R Kμ_R(z)| r^5 dr≤ C R^-5 ∫₀^R r^5 dr = C R.
All kernels odd under z→−z; radius derivative preserves oddness.

Let L=L_ad≤Rc actual previous adaptive source cutoff. Its surviving kernel is exact integral Kμ_Rc−Kμ_L=∫_L^Rc ∂_R Kμ_R dR, including support inside L; this is not a literal sharp source annulus. Hold actual original strong mask χ_s(x,z,t) fixed while integrating the auxiliary source-radius parameter R (no new threshold chosen). On actual still-open paired force use the exact signed exchange identity for each derivative kernel, with source stress χ_s δu_i δu_j and matching adjoint receiver difference δΨ̄. The previous interpolation bound gives
||δ_z u||₄²≤C r² Z^(1/4) A2^(3/4), ||δ_z Ψ̄||₂≤C r Z^(3/4) A2^(1/4).
The additional high/low input and receiver complement masks are scalar bounded Fourier projections in L², commute with spatial gradient, so same bound applies; no convolution of a masked stress assumed. Thus after the exact exchange, Hölder in x and angular integration, the absolute source action is bounded by
C Z A2 ∫_L^Rc [∫₀∞ sup_{|z|=r}|∂_R Kμ_R(z)| r^5 dr] dR
≤ C (Rc²−L²) Z A2.
This improves the previous r-radius estimate C Rc² Z A2 by retaining a factor vanishing quadratically with narrow radius gap. It is an instantaneous parameter identity; no time derivative of L(t), input thresholds, pair selectors or strong mask has been taken.

Write a=A2/M² and d²=(Z+a)/(ZA2) as before. On nonzero fluid the estimate is C[(Rc²−L²)/d²](Z+a). The known time budgets would bound this on any subsector with summably bounded ratio, but no such uniform ratio follows from them on the entire current surviving sector. In the adverse scalar-clock relaxation d∼Q^-3/2, L∼s^δ d, fixed surviving Rc>0, the factor may grow like Q³. In full NS trajectories a narrow gap may occur or not; no forced recovery and no conclusion of actual pressure divergence. Merely allocating a fixed constant-factor extra radius by this inequality would restate the existing adaptive estimate, and is not promoted as a new independent closure. This sharper envelope and exact joint caps do not supply the missing signed comparable-scale compensation. No extra D3 debit, no global regularity.