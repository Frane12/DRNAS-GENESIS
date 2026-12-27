# Exact augmented original alpha ledger: matched pressure cancellation and uniform lower endpoint

**DOKAZANO:** using actual matched pressure dynamics, a joint unweighted X-pressure storage gives a uniform lower endpoint without assuming a lower bound of B or bounded X. It cancels the shared pressure↔X transfer and moves the positive matched pressure source of original alpha into an exact nonnegative coefficient on active mask. **OTVORENO:** new actual pressure-jerk/non-pressure/activation/normalization and adverse-X integral. No global regularity claim. This is source reduction, not presumption of self-braking.

## Actual variables and pressure–X link

Keep prior dd4d80..., b029..., dd3b442... and cde409... definitions on same full NS history. Original s=log(U0/U), χ=k/(νc), ξ actual threshold (0≤ξ<1, zero outside χ>ℓ_thr≥1). K actual covariance–gradient storage, B actual density log mean, X=K/(ν c B), L_*=L_B/(2νcB), \((\log B)_s=X+L_*\). B>0 on each regular prefix, no uniform bound. F1 terms retained in D_b,I and E_*=(I/2+2D_b)/(cB).

Actual pressure matched source scalar z=p̂+y=(∫b z_p/B)/(2ν²c²), not kinetic energy or enstrophy. z may have either sign. Let J_z=J0+J_W−L_*y+p̂E_* (actual full jerk/center/F1 forcing from original material Poisson law and covariance, definitions in dd3b...). Then
\[
 z_s=J_z-(2+3\chi+X)z,\qquad
 X_s=z-\hat p+R_X-(1+\chi+X+L_*)X.
\]
R_X is the actual signed nonpressure K′ source, not a bounded assumed error. Original signed alpha bridge with all b-weighted physical sources:
\[
 (I_{\rm thr}+\xi X)_s=\xi[z+R_{T,\rm np}-(1+\chi+L_*)X-X²]+\xi_s X,
\]
where \(R_{T,\rm np}=(a0/(2νc))\mathcal R_b-z\), a0=1/(ν c B), \(\mathcal R_b\) exact dd4d80... after μ/B matching. Bound not assumed. This retains F1 and true mixed viscosity; in this matching higher Hess coefficient is b, not b+B.

## Exact shared transfer and coercive endpoint

Define \(\mathcal H=z_++X²/2\), positive-part z_+=max(z,0), z_-=max(−z,0). AC on a compact regular prefix with derivative convention 1_{z>0} a.e. through arbitrary contacts. Combine true z and X equations. The shared transfer −Xz_+ from actual pressure damping and +Xz from X² derivative cancel on z≥0, leaving signed −Xz_- on complement. Thus
\[
 \mathcal H_s+(2+3\chi)z_++[1+\chi+(\log B)_s]X²
 =1_{\{z>0\}}J_z+X(R_X-\hat p)-Xz_- .
\]
This is one unweighted joint storage identity. Unlike earlier B-scaled oscillator, the storage directly contains X² (no uniform B floor needed). Its derivative still includes actual (log B)_s and all true forcing; not a new independent physical dissipation.

For κ>0 fixed, define augmented endpoint \(\mathcal S_\kappa=\xi(X+\kappa\mathcal H)\). Exact uniform lower bound
\[
 \mathcal S_\kappa=\xi[\tfrac{\kappa}{2}(X+1/\kappa)^2+\kappa z_+-1/(2\kappa)]\ge-1/(2\kappa).
\]
No need X bounded, B floor, pressure sign, ξ floor or finite threshold crossings. Initial endpoint finite for actual smooth data. Thus prior lower endpoint obstruction for ξX genuinely removed by this exact storage, not by an assumption. No claim upper bound of storage.

## Augmented full original signed ledger

Adding κ times ξ times exact H law plus κξ_s H to original bridge yields:
\[
\begin{split}
 (I_{\rm thr}+\mathcal S_\kappa)_s
 &+\xi[\kappa(2+3\chi)-1]z_+
 +\xi(1+\kappa X)z_-\\
 &+\xi[1+\kappa(1+\chi+(\log B)_s)]X²\\
 ={}&\xi\big[R_{T,\rm np}-(1+\chi+L_*)X+
     \kappa 1_{\{z>0\}}J_z+\kappa X(R_X-\hat p)\big]\\
 &+\xi_s(X+\kappa\mathcal H).
\end{split}
\]
All signs exact, no assumption of uniform activation or local monotonicity. In particular original positive matched pressure source ξz is accounted once, transformed to signed coefficients above. The new κ1_{z>0}J_z is the actual pressure Hessian jerk + centered pressure/F1 forcing from differentiating z; therefore pressure has been traded for a sharper **causal derivative source**, not proved harmless by algebra. No other jerk term deleted.

Choose κ=1/5. On active χ>ℓ_thr≥1,
\[
 [\kappa(2+3\chi)-1]=3(\chi-1)/5\ge0
\]
so the positive matched pressure feeding is precisely absorbed into this nonnegative coefficient at every active time. Negative matched pressure remains favorable when X≥−5, otherwise retain adverse term. If (log B)_s≥−(1+χ), all left quadratic X² coefficient at least one: original unit square retained once, not spent twice. If \((\log B)_s\ge-(6+\chi)\), coefficient merely nonnegative. No imposed B monotonicity or obligation to satisfy these sectors. Adverse exact terms to retain in direct upper estimate are
\[
 \xi[-(1+\kappa X)]_+ z_-+
 \xi[-1-\kappa(1+\chi+(\log B)_s)]_+ X².
\]
Whole signed equation may exhibit compensation even when one local coefficient adverse; do not throw away other left reaction automatically.

Since \(\mathcal S_{1/5}\ge-5/2\), the current direct remaining task is a uniform upper cumulative bound on the actual right-hand side plus any adverse left excess (or weaker sufficient signed deficit), without a separate endpoint lower-bound assumption. This does not yet bound it. In particular \(\xi_s(X+\kappa\mathcal H)\) includes actual threshold motion; B motion, J_z and true remaining pressure/non-pressure forcing may be adverse. No numerical sign or finite-prefix envelope solves this.

## Actual geometry of negative-pressure adverse X

Recall D_*=(D_b+I/2)/(cB), m/c denoted K_rec in alpha context, ζ=d0 V_S,d0=U²/(2ν²Z³), V_S=||q−pω||₂² and p=P/Z, k=Y/Z. Exact
\[
 X=m/c+D_*+\frac{\int W(j-pρ)}{\nu c B}.
\]
Thus X<−5 requires true centered stretching covariance \(\int W(j-pρ)<-\nu c B(5+m/c+D_*)\), and by original Cauchy
\[
 2\zeta\,\mathrm{Var}_{\rho}(b)>B²(5+m/c+D_*)² .
\]
This is a necessary adverse-geometry condition, not proof it must weaken. No uniform bound Var/B², ζ, m/c or activation is assumed. The proof explicitly includes such cases and asks for their true time evolution, not an instantaneous impossibility.

An alternative clipped endpoint illustrates a tradeoff, not a claimed stronger closure. Let F(X)=X+κX²/2 on X≥−1/κ and constant −1/(2κ) below, so F′=(1+κX)_+≥0. Storage ξ[F(X)+κ z_+] retains uniform lower endpoint and negative-pressure coefficient −ξ F′ z_- favorable everywhere, while positive-pressure damping coefficient is ξ[κ(2+3χ+X)−F′] z_+. But for X<−1/κ the added derivative F−X exactly cancels the original negative −ξX² contribution, so no square can be claimed or reused there; positive pressure would then require X≥−(2+3χ). Do not combine this alternative as independent credit with the primary quadratic ledger above.

All actual active episodes, arbitrary recrossing, and final incomplete interval covered by AC chain rules. Off active ξ=0 (a.e. derivative zero on plateau); no reset of X,z or physical fields. At new masks introduced for estimation keep boundary transfers. No extra J_E/A, ¾D3; no reuse of B part of prior b+B square; F1 and all true centering retained. Exact reduction of one signed pressure/endpoint sector, not global regularity proof.
