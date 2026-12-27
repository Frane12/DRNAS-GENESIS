# Independent negative-z density-drift removal audit

Audits GENESIS fc26cddc33574c99fde4bd199417fcf52f52d737. **DOKAZANO:** exact bounded density correction, comparable entropy denominator and reweighted storage equation on each smooth nonzero compact prefix. **OTVORENO:** actual uniform signed original alpha source, including reconstructed ratio derivative and remaining F1/pressure/activation terms.

Use prior raw variables and fixed ε>0, ρ=|ω|²/Z probability density, r=ρ+ε, b=log(1+ρ/ε), B=∫ρb>0. Let ℒ=D_t−νΔ, ℒρ=2g, s'=2νc, K=C_p+ν(mB+D_b+I_F/2), X=K/(νcB), D_*=(D_b+I_F/2)/(cB), with actual exact X_s=z−p̂+R_X−[1+χ+(logB)_s]X. The previous density law is (log B)_s=X+L_*, with
  L_B=-2ν I_F-4νD_b+2∫gρ/r−νε∫|∇ρ|²/r²,
  L_*=L_B/(2νcB).
No lower terminal bound of B assumed.

## Exact convex correction C0 and entropy B_e

Define f(ρ)=ρ−ε log(1+ρ/ε). Pointwise 0≤f≤ρ (log(1+h)≤h), f'=ρ/r, f''=ε/r². Thus C0=∫f(ρ)∈[0,1], never integrates a bare ε over infinite volume. Full chain ℒf=2g f'−νf''|∇ρ|², global incompressible integration and time change give
  (C0)_s=[2∫gρ/r−νε∫|∇ρ|²/r²]/(2νc).
Spatial cutoff justified on smooth compact prefixes: f≤ρ∈L¹, derivative bounded, these regulated gradient integrals finite (ε fixed); no uncontrolled terminal step. Therefore exactly
  L_*=-2D_*+(C0)_s/B.
The boundedness of C0 alone does not bound its time derivative or a weighted integral (C0)_s X/B.

Set B_e=B−C0=∫[(ρ+ε)b−ρ]. For h=ρ/ε, log(1+h)−2h/(2+h) has derivative h²/[(1+h)(2+h)²]≥0 and initial zero, so (ε+ρ/2)b≥ρ. Consequently pointwise integrable B_e density ≥ρb/2, and ≤ρb since C0≥0:
  B/2≤B_e≤B,  B_e>0 on nonzero compact prefix.
No separate uniform lower B_e. B_s=B(X+L_*)=B(X−2D_*)+(C0)_s, so (B_e)_s=B(X−2D_*) exactly. Let λ=B/B_e∈[1,2], X_e=λX=K/(νcB_e). Then
  (log B_e)_s=λ(X−2D_*)=X_e−2λD_*,
  (X_e)_s=λ(z−p̂+R_X)−(1+χ+X_e−2λD_*)X_e.
This follows directly by differentiating K/(νcB_e), with K_s/(νcB)=z−p̂+R_X and (log c)_s=1+χ. The coefficient −X_e² is exact; F1 +2λD_*X_e remains. This is diagnostic change of divisor, not an additional physical square to spend with original −ξX².

Returning to original variable requires
  X_s=(X_e)_s/λ−(λ_s/λ)X,
with λ_s=(C0)_s/B_e−(λ−1)(log B_e)_s. Bounded λ in [1,2] and C0 in [0,1] does not control either derivative term, signed weighted return or full cumulative I_b. In particular any original storage expression ξX or ξ(X+5)^2/10 has the actual ratio derivative if rewritten into X_e. No new I closure or uniform coercive source bound inferred.

## Negative matched-pressure exact refill and coupled source

Original shifted Splus=ξ[(X+5)^2/10+z_+/5]. On z≤0 a.e. derivative z_+=0 (AC level-set derivative including contact), so exact
  Splus_s=ξ_s (X+5)^2/10 + ξ(X+5)[R_X−p̂−|z|−β_X X]/5,
  β_X=1+χ+(log B)_s.
Thus matched z opposes positive-X quadratic recharge, but for X<-5 the sign of its contribution to this shifted stock reverses; at X=−5 quadratic derivative zero without division. Underlying raw K pressure input is y=z−p̂, not z alone. Raw K rise cannot be inferred merely from normalized X rise. On actual interval z≤0,X>0,
  ∫(R_X−p̂)/(X+5) ds
  = log[(X(b)+5)/(X(a)+5)] +∫[|z|+β_X X]/(X+5) ds.
If actual β_X≥0 and X increases between endpoints, RHS strictly positive; otherwise signed normalization retained. In joint original I+S ledger the term −ξ(1+X/5)|z| and −ξ[1+β_X/5]X² match previous augmented law exactly, with all R_T,np and original mixed/threshold returns retained. No infer whole signed nonlinear source positivity from this logarithmic condition alone.

Actual reweighted conditional sector z≤0,X_e>0 follows immediately from exact X_e_s above: if 1+χ+X_e−2λD_*≥0 and λ(R_X−p̂)≤λ|z|+(1+χ+X_e−2λD_*)X_e then X_e_s≤0, no assertion universal residence or necessary reversal. X_e and X ratios comparable in value, not derivative. Raw K and BX derivative tests as archived are exact; no automatic sign transfer.

For x_p=C_p/(νcB), D=m/c+D_*, X=x_p+D, prior exact x_p_s=y+J_p−(1+2χ+(logB)_s)x_p−π(X−E_*), π=χ+m/c. Subtracting X and x_p laws algebraically yields
  R_X−p̂=J_p−p̂−χ x_p−π(X−E_*)+D_s+β_X D,
  R_X−p̂−β_X X=J_p−p̂−(1+2χ+(logB)_s)x_p−π(X−E_*)+D_s.
These are exact rearrangements only. The opposite shared term when D_s expanded cannot be counted separately as a new independent damping. All pressure and F1 retained.

The chain G_X=log(1+X_+/5) locally AC gives derivative 1_{X>0} X_s/(X+5) and product with ξ retains ξ_s G_X. On compact prefixes disjoint z<0 open intervals are countably many, signed integrals absolutely summable there by regularity, endpoint differences telescope only on contiguous pieces or with gaps accounted. For moving locally AC threshold ξ=(χ−b_thr)/χ active, zero otherwise, no division off mask. If threshold only BV, retain actual Stieltjes derivative/jumps, not ξ_s ds alone. No terminal summability follows from fixed-prefix estimates.

All displayed algebra passes; no claim of universal local signal, bounded C0 derivative, original I closure from comparable entropy divisor, or fixed-data global cumulative estimate. No new J_E/A,¾D3. GLOBAL REGULARITY — OPEN.
