# Exact signed pressure-variance source and observed pressure crossover
This follows the previously proved material-pressure L² transport cancellation (CAUSAL-RAW-STOCK-BUDGET.md). K⁰ = (∇²−IΔ/3)(−Δ)⁻¹ q with q=tr((∇u)²), −Δp=q, K=∇²p, A=∇u. On smooth whole-space or periodic fields, ∫q=0 for periodic case and the pressure is the actual elliptic projection. Define `Q_p=||K⁰||₂²/2`.
```
Q_p′ = −(4/3)∫q tr(A³) − (4/3)∫q S:K
        − (4ν/3)∫q Σ_l tr[(∂_l A)²] − ν||∇K⁰||₂².
```
The material transport commutator cancels exactly globally. This identity is neither an enstrophy nor kinetic-energy dissipation law; Q_p may have either derivative sign. It cannot be counted a second physical viscous reserve.

Further signed integration by parts of the pressure-strain term in the **unweighted full-domain** channel:
```
I = ∫q S_ij K_ij
  = ∫ ∂_k p ∂_k(S_ij K_ij)
  = ∫ (∂_k p)(∂_k S_ij)K_ij − ∫ S_ij K_ik K_jk
    − ∫ (∂_i S_ij) (∂_k p) K_jk.
```
The last integral vanishes since ∂_i S_ij = Δu_j/2 and (∂_k p) K_jk=∂_j |∇p|²/2, by divergence-free u and the boundary conditions. Hence exactly
```
I = ∫ (∂_k p)(∂_k S_ij)K_ij − ∫ S:K².
```
There is a second exact cancellation. Since K is symmetric and ∂_k S_ij=(∂_{ki}u_j+∂_{kj}u_i)/2, the first term equals ∫ p_k p_{ij} ∂_{ki}u_j. Symmetrize in i,k (mixed derivatives commute): p_k p_{ij}+p_i p_{kj}=∂_j(p_i p_k). Therefore this term equals (1/2)∫∂_j(p_i p_k)∂_{ki}u_j=−(1/2)∫p_i p_k∂_{ki}div u=0. Thus the exact full-domain identity is **∫q S:K = −∫S:K²**. The pressure-strain contribution to Q_p′ is +(4/3)∫S:K², and in the pointwise S eigenframe, S:K²=Σ_i λ_i |K e_i|². The sign is determined by the joint weighted strain and Hessian geometry, not by an inherent sign of pressure. A cutoff or moving spatial weight would leave extra boundary derivatives; none are silently discarded.

## The physical diagnostic
Analytic signs were not imposed on the dynamic N160 witness. At fixed K26 (grid160, full polynomial tangent, no output-mode truncation) Q_p′ crosses from +6945.3411 at .055275 to −2145.6789 at .056025. Throughout H>0. At .051525 Q_p′=+47478.11246; at .0597 −51466.36384. The source split identifies the changing pressure-strain covariance, not the small viscous term:
| signed term | .051525 | .0597 |
|---|---:|---:|
| −4/3 ∫q tr A³ | +14.11092 | +19.14503 |
| −4/3 ∫q S:K | +47464.06101 | −51485.44876 |
| mixed viscosity | +.00224135 | +.00281553 |
| pressure-gradient diffusion | −.06171753 | −.06293013 |
The total residuals are about 2.5e-10 and 4.4e-10 absolute. The filtered pressure-norm material derivative also crosses later: +1.66261 at .056025 to −6.13518 at .056775 (this is the actual unnormalized norm component of W′, not Q_p′ or the denominator of a normalized stock). The axial pressure material contribution remains positive and W′ remains positive. Thus the reduction in the pressure variance and norm component does not alone give discharge of the whole coupled stock or bound total J_r. This is a true measured change of signed pressure-strain coupling on the reconstructed tangent fields and a candidate delayed internal redistribution mechanism, not a proof of universal sign or convergence on arbitrary data.

Higher K31 diagnostics on same accepted states confirm the bracket, retaining >99.86% of D across the crossover. At .055275 and .056025 pressure Q_p′ respectively +6945.70716 and −2145.23588. The exact gradient term above is numerically zero to roundoff on the full padded polynomial domain. This is a true physical-space cancellation, not normalization. The sign of the projected strain-weighted tensor contraction remains indefinite for arbitrary fields.

### Refined signed attribution and actual eigenframe geometry
At K31/grid192 the source (4/3)∫S:K² is +47464.18056 at .051525 and −51484.47478 at .0597. Both gradient-term residuals (<2.2e-11 absolute) confirm the exact cancellation. K31 Q_p′ +47478.24598 → −51465.29155; at common .0597 N192 gives −51465.291546764696 (same filtered readout), then −62504.28141 at .06045 (D retained .99615). The norm component of W′ is −36.25423 at .0597 and −44.68413 at .06045, though W′ remains positive.

The full signed pointwise S eigenframe audit of the full Hessian K (not K⁰) computes Σ λ_i |K e_i|² on the same K31 polynomial fields. Integrated positive contribution rises 2,709,914.96→2,955,644.72; magnitude of negative contribution rises 2,674,316.83→2,994,258.08. Their net crosses +35,598.14→−38,613.36, so the negative strain–Hessian-square contraction grows faster than the positive one. The lowest-eigenvalue direction's fraction of full Hessian-square weight rises .33422→.34630; highest rises .33501→.34391, middle falls .33077→.30978. Thus it is the signed coupled contraction, not a prescribed one-way alignment law or viscosity-only suppression, that produces the detected pressure-variance reversal. Eigenframe sum vs direct tensor contraction residual <5.1e-8 absolute, relative to O(10⁶) signed terms. These are local-in-time numerical observations with explicit spatial diagnostic cutoffs, not a general inequality for arbitrary initial data.

This gives a concrete nonlinear pressure-deformation braking channel and a new exact integration-by-parts cancellation. It does not show subsequent discharge of total geometry-pressure stock, does not identify this sign with the entire generic active HF record source, and does not prove O(1+L²) for J_r.
