# Actual density correction C0: fixed-data late limit and finite total variation on true records

**DOKAZANO, ν>0, fixed admissible smooth H¹ datum, finite T* horizon.** Companion to 9692055... fixed-fluid passive amplitude entropy floor. We prove C0→1 along any sequence Z→∞ and a uniform bound of actual |C0′| on either true enstrophy or product record contact history. This does not give its entire-history total variation or weighted unbounded storage return. No new J_E/A,¾D3. Convex amplitude estimate is an alternative single use of original scalar Kato entropy source, not a second derivative credit stacked with earlier orientation entropy.

Use normalized density ρ=|ω|²/Z, \(\int\rho=1,\epsilon>0,\ b=\log(1+\rho/\epsilon),r=\rho+\epsilon,\ B=\int\rho b,\ C_0=\int[\rho-\epsilon b]\in[0,1],\ B_e=B-C_0\). Notation f=|ω|, \(Z_a=\|a_0\|²_2,\ M_h=\|f_0-a_0\|_1+U_0/(2\sqrt2\nu)\), actual passive scalar a and h=(f−a)_+ from existing fixed datum proof, common H={f>2a}. All actual times satisfy
\[
\int_{H^c}\rho\le4Z_a/Z,\quad
\int_H\sqrt\rho\le2M_h/\sqrt Z .
\]
This covers arbitrary H¹ data with a0=f0, or L² tail a0; for ω0 L¹ take a=0, M1 actual bound sharper.

## 1. Quantitative late density correction and λ

Since \(\log(1+t)\le\sqrt t\) for t≥0 (derivative 1/(1+t)≤1/(2√t), equality limit at 0), and \(\log(1+t)\le t\), split H,H^c:
\[
0\le 1-C_0=\epsilon\int b
\le4Z_a/Z+2\sqrt\epsilon M_h/\sqrt Z .\tag{1}
\]
On H^c use εb≤ρ, on H use εb≤√ε√ρ. Similarly
\[
D_0:=\epsilon\int\rho/r
=\int\rho\frac{\epsilon}{\rho+\epsilon}
\le4Z_a/Z+2\sqrt\epsilon M_h/\sqrt Z
\tag{2}
\]
since ε/(ρ+ε)≤min(1,√ε/√ρ), with probability zero at ρ=0. L¹ vorticity branch bounds (1),(2) by \(\sqrt\epsilon M_1/\sqrt Z\).

Any finite maximal time T* for a local smooth H¹ NS solution would have Z(t)→∞, not merely limsup: any bounded H¹ subsequence approaching T* has uniform local strong extension time from those actual solutions, contradicting maximality. U≤U0; the local time constant depends on bound and ν, not higher future norms. Thus for such hypothetical singular history, C0→1, Be→∞ by 9692055..., and \(\lambda=B/B_e=1+C_0/B_e\to1\) along **all** sufficiently late times; moreover λ−1=(1−o(1))/Be. No assumption U positive lower or record monotonicity needed. At true growing records additionally Be comparable to log Z, so λ−1 comparable to 1/log Z, not automatically a negligible effect integrated against arbitrary unbounded source.

## 2. Exact signed C0 derivative

Use \(\mathscr L=\partial_t+u·∇−\nu\Delta,\ \mathscr L\rho=2g,\ g=j-k\rho-\nu d,\ j=\omega·S\omega/Z,\ k=(P-\nu A)/Z,\ d=|\nabla\omega|²/Z\), \(\int g=0\). Convex C0 derivative and cancellation:
\[
C_0'=2\int g\,\rho/r-\nu\epsilon\int|\nabla\rho|²/r²
=-2\epsilon\int j/r+2kD_0+V_C,
\qquad V_C=2\nu\epsilon\int d/r-\nu\epsilon\int|\nabla\rho|²/r² .
\tag{3}
\]
Stretch term absolutely bounded on full actual history:
\[
|\epsilon\int j/r|\le\|S\|_2\|\epsilon\rho/r\|_2\le\sqrt{\epsilon Z/2},
\]
because \((\epsilon\rho/r)^2\le\epsilon\rho\). Its time integral finite on finite T* by original \(\int Z\le U0/(2ν)\).

For viscous term set \(\delta^2=\epsilon Z\). On f>0, n=ω/f, exact decomposition
\[
V_C=2\nu\epsilon\int\left[
\frac{\delta²-f²}{(\delta²+f²)^2}|\nabla f|²+
\frac{f²}{\delta²+f²}|\nabla n|²\right].
\]
This shows selective radial sign, no universal sign. At zeros do NOT divide by f: one can directly write
\[
V_C=2\nu\epsilon\int\left[\frac{|\nabla\omega|²}{f²+\delta²}
-\frac{2\sum_j(\omega·\partial_j\omega)^2}{(f²+\delta²)^2}\right],
\quad
|V_C|\le2\nu\epsilon\int\frac{|\nabla\omega|²}{f²+\delta²}.
\tag{4}
\]
Last inequality from \(0\le 2\sum(\omega·∂ω)^2/(f²+\delta²)^2\le2|\nablaω|²/(f²+\delta²)\), pointwise difference magnitude≤the first term, including f=0.

## 3. A single actual monotone amplitude test covering both radial and orientation terms

For δ>0 use convex vector function
\[
\Phi_\delta(w)=|w|-\delta\log(1+|w|/\delta),
\quad 0\le\Phi_\delta(w)\le |w|²/(2\delta),\quad |D_w\Phi_\delta|\le1.
\]
At radial f=|w|, radial Hessian eigenvalue δ/(f+δ)^2, transverse 1/(f+δ), at zero both 1/δ by C² extension (radial derivative f/(f+δ)); no orientation division needed. In particular
\[
D_w²\Phi_\delta(w)[v,v]\ge\frac{\delta}{(f+\delta)^2}|v|²
\ge\frac{\delta}{2(f²+\delta²)}|v|² .
\tag{5}
\]
Parameter derivative \(\partial_\delta\Phi_\delta=-\log(1+f/\delta)+f/(f+\delta)\le0\), absolute ≤f²/(2δ²) by integrating derivative t/(1+t)^2≤t. Let δ(t)>0 AC nondecreasing. Exact full material integrated chain law on smooth prefix
\[
\frac d{dt}\int\Phi_{\delta(t)}(\omega)+
\nu\int\sum_jD²\Phi_{\delta(t)}(\omega)[\partial_j\omega,\partial_j\omega]
=\int D\Phi_{\delta(t)}(\omega)·S\omega
+\delta'(t)\int\partial_\delta\Phi_{\delta(t)}(\omega).
\]
Use actual nonpositive δ′ return, bounded source ∫|Sω|≤Z/√2, nonnegative endpoint, integrable cutoff control from Φ≤f²/(2δ0), to obtain uniform
\[
\int_0^t \nu\int D²\Phi_{\delta(\tau)}(\omega)[\nabla\omega,\nabla\omega]\,d\tau
\le Z0/(2\delta(0))+U0/(2\sqrt2\nu).
\tag{6}
\]
This is one convex physical scalar budget; no simultaneous addition to another orientation Hessian reserve. Viscosity in (6) is the same physical smoothing, not new independent energy supply. It works without ω L¹ by finite regularized amplitude test and uses full original energy only to bound source. Moving parameter derivative retained sign from choice of nondecreasing record envelope, not assumed monotonic physical amplitude.

## 4. True records: absolute C0 variation uniformly finite

Enstrophy record use \(\bar Z(t)=\max_{s\le t}Z(s)\). Product record use \(M_B(t)=\max_{s\le t} U(s)Z(s),\ \bar Z(t)=M_B(t)/U(t)\). Both \(\bar Z\ge Z>0\), nondecreasing AC on compact smooth prefix because U nonincreasing positive; \(\bar Z(0)=Z0\). Define exact corresponding contact set E={Z=\bar Z}; contains actual record-growth set, includes contacts and plateaus. Derivatives of Z and barZ equal a.e. on equality set by AC zero-set derivative lemma. Thus Z′≥0 on E a.e., and \(k dt=\tfrac12d\log Z=\tfrac12d\log\bar Z\) there. No claim sign off E. Choose globally \(\delta(t)=\sqrt{\epsilon\bar Z(t)}\) nondecreasing; on E this is exactly local δ²=εZ used in (3),(4). One envelope per alternative record analysis; do not sum two budgets as if independent.

From (4),(5),(6):
\[
\int_E |V_C|dt
\le4\frac{\epsilon}{\delta(0)}
\left[\frac{Z0}{2\delta(0)}+\frac{U0}{2\sqrt2\nu}\right].
\]
This controls the **entire** signed radial/angle viscous term in total variation, not only positive part. Normalization return \(2kD_0\) on record contact nonnegative and finite by (2):
\[
\begin{aligned}
\int_E |2kD_0|dt
&\le\int_0^t[4Z_a/\bar Z+2\sqrt\epsilon M_h/\sqrt{\bar Z}]\,d\log \bar Z\\
&\le 4Z_a/Z0+4\sqrt\epsilon M_h/\sqrt{Z0}.
\end{aligned}
\]
First equality uses Lebesgue integral \((\log\bar Z)'dt\), no assumption finite episodes. Thus across arbitrary true contact set, including possible infinitely many returns,
\[
\boxed{\int_{E\cap[0,t]}|C_0'|dt
\le2\sqrt{\epsilon/2}\sqrt{T^*U0/(2\nu)}
+4Z_a/Z0+4\sqrt\epsilon M_h/\sqrt{Z0}
+4\epsilon/\delta0\,[Z0/(2\delta0)+U0/(2\sqrt2\nu)] .}
\tag{7}
\]
Finite for hypothetical finite T*, fixed datum, ν, ε. For L¹ case replace normalization constants by the sharper M1 and skip passive tail. Denominators Z0 positive for nonzero solenoidal finite-energy data (if ω0=0 then u0=0), U0 positive. No future bound B,A,Z. The transformation to original clock exactly preserves variation \(\int_E |(C_0)_s|ds=\int_E|C_0'|dt\). All endpoints and full history included in convex test before selecting E; not a reset each interval.

One may similarly control |V_C| whenever Z≥θ barZ (fixed θ>0): denominator f²+εZ≥θ(f²+εbarZ), multiply constant 1/θ. But normalization return in (3) involves signed k and total |dlog Z| off true contacts, not monotone. No full variation bound for C0 on near-record or arbitrary all-time complement has been proved by this method. Convergence C0→1 does not imply finite total variation outside records.

## 5. Precise transfer to entropy normalization and remaining obstruction

Exact \(\lambda=B/B_e\in[1,2]\),
\[
(\lambda-1)_s=(C_0)_s/B_e-(\lambda-1)(Y-2D_e),
\quad
\lambda_s/\lambda=(C_0)_s/B+(1-\lambda)(X-2D_*).
\]
By fixed datum entropy floor, B_e has a positive uniform lower on all true contact states (Z=barZ≥Z0); hence actual record \(\int |(C_0)_s|/B_e\,ds\) finite from (7). On selector \(|Y|/B\le C\) within true contacts, actual weighted derivative return \( \int \xi\,Y(C_0)_s/B\,ds\) is absolutely bounded using (7), with no division by ξ. This is a genuine restricted sector; complementary unbounded coefficient, off-record movement and entropy log derivative remain signed, no uniform assumption. Small λ−1 at large Z is not an integrable source estimate without true joint R_X, activation, F1. For example substituting \(R_X=(Y_s-z+\hat p+a_eY)/\lambda\) in unmatched \((\lambda-1)R_X\) and integrating Y_s by parts yields weight \(\theta=C_0/B\), exact \(\theta_s=(C_0)_s/B-\theta(X+L_*)\), and actual Y-weighted return. Endpoint convergence of C0 and finite record variation do not bound this when Y unbounded or omitted gaps.

No divergent harmonic deficit inferred solely from coefficient 1/log Z; actual joint source may still compensate. All-history original ledger J/f14483d remains primary, with complete masks and adverse complement. The present theorem genuinely controls a specific normalization-derivative component on true records and strengthens endpoint constraints for arbitrary fixed datum. It does not settle repeated physical entropy recreation, pressure covariance or critical common source.

**GLOBAL REGULARITY — OPEN.**
