# Nonnegative shift of exact augmented pressure-X storage: actual activation recharge

**DOKAZANO:** exact bounded constant shift makes all decreasing-activation contributions favorable without assuming monotone activation. All increasing-activation cost retained. This is additive refinement of 4d05cda8965f787c6cb113e157cdb87e0c799691, not new dynamics or dissipation.

Use identical actual original alpha bridge and augmented matched-pressure storage from 4d05cda...:
\[
 \mathcal H=z_++X²/2,\quad
 F=X+\kappa\mathcal H+\frac1{2\kappa}
   =\frac{\kappa}{2}(X+1/\kappa)^2+\kappa z_+\ge0,\quad
 S^+=\xi F .
\]
Then S^+=S_aug+ξ/(2κ), with 0≤ξ<1. The endpoint shift is bounded by 1/(2κ) and derivative precisely ξ_s/(2κ), not a new physical allocation. For κ=1/5 the full same augmented signed law reads
\[
\begin{split}
 (I_{\rm thr}+S^+)_s
 &+\xi[\kappa(2+3\chi)-1]z_+
 +\xi(1+\kappa X)z_-\\
 &+\xi[1+\kappa(1+\chi+(\log B)_s)]X²\\
 ={}&\xi\big[R_{T,\rm np}-(1+\chi+L_*)X+
     \kappa 1_{\{z>0\}}J_z+\kappa X(R_X-\hat p)\big]+\xi_s F .
\end{split}
\]
All pressure, F1 E_*, normalization and recoil terms have the same actual sign and meaning as before. Only shifted storage and its activation derivative differ algebraically. In particular movement of B still enters the quadratic coefficient; no second credit for original −ξX².

Because F≥0, on actual decreasing activation ξ_s≤0 the entire last term is nonpositive without any assumption of future sign. Globally
\[
 \xi_s F=(\xi_s)_+F-(\xi_s)_-F
\]
is an exact signed recharge history, includes contacts and arbitrary repeated episodes and no mandatory activation decrease. The adverse increasing-activation recharge remains. If using the old clipped near-threshold sector, treat its owner as existing control and carry new storage boundaries on any additional masks.

On active χ>ℓ_thr(s),
\[
 \xi_s F=(\ell_{\rm thr} F/\chi²)\chi_s-(\ell_{{\rm thr},s}F/\chi).
\]
The term proportional χ_s returns to original ξχ_s with undivided coefficient comparison \(\ell_{\rm thr}F\le\theta\xi\chi²\) if seeking partial absorption ≤θ. No division by ξ near threshold; if comparison fails, actual augmented storage F is large relative activation and χ, but no proved bound paying its recharge from original physical energy or remaining quadratic response. Do not assert positivity or rarity of increasing activation.

**Actual adverse test:** CORE exact finite-history audit 3978cde28010bd277f25597b0e8ca0661522c2f9 (based on actual smooth finite-energy R³ family 5627a352f5e6de0c71e46a6ad76db7d7b72d12d1) finds over each selected actual continuous short window with ν∼σ, t_end=σ^β, 1/3<β<1, original square integral can vanish while H∼σ^-2 and ξ actually increases by a positive O(1) amount. Thus ∫ξ_sH ds∼σ^-2 in that family. Since X is lower order than H there, shifted F∼κH and increasing activation cost similarly large. This is across **different selected data/viscosities**, not a divergent same-fixed-fluid counterexample; a data-dependent constant not contradicted. It rigorously prevents dropping activation because its source is merely a derivative or because added storage has uniform lower endpoint. Negative pressure/jerk/activation compensation remains actual unproved cumulative control.

The shifted endpoint is nonnegative, so prior lower-endpoint obstruction eliminated without reserving any new physical dissipation. Direct remaining signed integral, its adverse left coefficients and increasing activation are still OPEN. F1 and all true centering retained. No J_E/A, ¾D3 expenditure, and no global regularity claim.
