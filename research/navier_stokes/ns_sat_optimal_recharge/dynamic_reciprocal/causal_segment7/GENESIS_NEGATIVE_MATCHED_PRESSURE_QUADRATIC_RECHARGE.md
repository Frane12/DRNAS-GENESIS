# Negative matched pressure does not exclude quadratic recharge

Scope: exact smooth full NS identities on each admissible compact prefix, same fixed initial field, same actual clock s=log(U0/U), ds/dt=2νc. This note uses the prior matched alpha–covariance law (dd4d80d..., b029bac..., dd3b442..., cde409e..., 4d05cda..., bd60854..., 3557dba...). No claim of global control. No J_E/A or ¾D3 reallocation.

## 1. Original exact storage and actual recharge

Let U=||u||²,Z=||ω||²,A=||∇ω||²,c=Z/U,k=(P−νA)/Z,χ=k/(νc), ξ=(χ−1)_+/χ on χ>1 and zero otherwise. For moving threshold b_thr≥1 replace numerator by χ−b_thr. Preserve actual derivative of ξ, no division by ξ. Let ρ=|ω|²/Z, r=ρ+ε, b=log(1+ρ/ε), B=∫ρ b>0, `d=|∇ω|²/Z, g=ω·Sω/Z−kρ−νd`. The real signed storage K is
\[
 K=C_p+\nu(mB+D_b+I_F/2),\quad C_p=\int b(j-p\rho),\quad
 j=\omega\cdot S\omega/Z,\quad p=P/Z,\ m=A/Z,
 \quad D_b=\int b d,\ I_F=\int|\nabla\rho|^2/r.
\]
Use X=K/(νcB), D_*=(D_b+I_F/2)/(cB), E_*=(2D_b+I_F/2)/(cB), L_*=L_B/(2νcB). From original exact laws,
\[
 (\log B)_s=X+L_*,\quad (\log c)_s=1+\chi,\quad
 X_s=z-\widehat p+R_X-(1+\chi+(\log B)_s)X.
\]
Here z=hat p+y is the full matched signed pressure feeding; R_X is the remaining full signed covariance/F1 source in K' normalized by 2ν²c²B, not assumed positive or independently forbidden to cancel. Original \(\hat p=P_0/(2ν²c²)\) and y=P_W/(2ν²c²B) with actual pressure contractions. In particular K_s/(νcB)=z−hat p+R_X is the true signed physical covariance-storage change, and (BX)_s/B=z−hat p+R_X−(1+χ)X. Thus a rise of X is NOT necessarily a rise of K or BX.

At κ=1/5 the shifted augmented endpoint stock is
\[
 \mathcal S^+=\xi[X+(z_++X^2/2)/5+5/2]
 =\xi[(X+5)^2/10+z_+/5]\ge0.
\]
On z<0, and a.e. on z=0 (z_+'=0 there for AC z), its derivative is exactly
\[
 (\mathcal S^+)_s=\xi_s (X+5)^2/10
 +\xi(X+5)[R_X-\widehat p-|z|-(1+\chi+(\log B)_s)X]/5.
\]
On z>0 add \(\xi_s z/5+\xi z_s/5\) and restore signed z; original full law then holds. In particular z<0 and X>0: matched pressure is strictly adverse to quadratic recharge, not its direct source. On X<−5, same pressure is favorable to increasing this *quadratic* stock; do not extend positive-X conclusion to that sector. At X=−5 no division is used and the quadratic derivative vanishes. At inactive χ≤b_thr the storage vanishes; activation contact uses AC chain rule, not reset. No conclusion about sign of pressure in underlying unweighted K except its signed z−hat p decomposition.

For any actual closed interval a→b lying on z≤0,X>0, the complete necessary logarithmic recharge law is
\[
 \int_a^b\frac{R_X-\widehat p}{X+5}\,ds
 =\log\frac{X(b)+5}{X(a)+5}
 +\int_a^b\frac{|z|+(1+\chi+(\log B)_s)X}{X+5}\,ds. \tag{1}
\]
If actual drift 1+χ+(log B)_s≥0 on this interval, a rise of X requires strictly positive actual nonmatched input integral, larger than its logarithmic increase by the actual pressure debit. If drift is negative, its signed contribution remains: no inferred nonmatched input necessity without that condition. On signed net joint alpha+stock, retain the original I law without counting this pressure debit separately:
\[
(I+\mathcal S^+)_s
=\xi[R_{T,np}-(1+\chi+L_*)X+\tfrac15 X(R_X-\hat p)]
-\xi(1+X/5)|z|
-\xi[1+(1+\chi+(\log B)_s)/5]X^2
+\xi_s (X+5)^2/10
\]
on z≤0, with actual R_{T,np} from earlier exact μ/B bridge. X≥0 makes the pressure term favorable. Nonnegative drift makes the original unit −ξX² preserved in this ledger (not an extra reserve). The term R_X−hat p cannot be given another independent estimate by counting this square a second time. Likewise F1 and all threshold movement terms remain. Even if (1) is positive, it does not imply the whole combined R_{T,np}+(X/5)(R_X−hat p) integral is positive.

## 2. Bounded density correction: exact removal of its derivative

The actual L_B is
\[
L_B=-2ν I_F-4νD_b+2\int g\,\rho/r-\nu\epsilon\int|\nabla\rho|^2/r^2 .
\]
There is a useful exact separation, not a new unproved inequality. Let
\[
 C_0=\int[\rho-\epsilon\log(1+\rho/\epsilon)],\qquad 0\le C_0\le 1.
\]
Since material density equation is (D_t−νΔ)ρ=2g, \(\int\rho=1\), its exact convex test gives
\[
 (C_0)_s=\frac{2\int g\rho/r-\nu\epsilon\int|\nabla\rho|^2/r^2}{2νc},
 \quad L_*=-2D_*+(C_0)_s/B.
\]
There is no integration of a constant over R³ here: integrand nonnegative ≤ρ, derivative at ρ=0 is zero. For ε>0 all derivative tests are justified by standard smooth integrable field on the compact prefix; spatial integration by parts can be cutoff then limit. This shows precisely which normalization term is a derivative of a bounded density observable. One cannot independently bound ∫(C_0)_s X/B merely from bounded C_0.

Define entropy part \(B_e=B-C_0=\int[(\rho+\epsilon)b-\rho]\). For h=ρ/ε≥0, elementary log(1+h)≥2h/(2+h) (derivative difference h²/[(1+h)(2+h)²]≥0), hence
\[
 B/2\le B_e\le B,\qquad
 (B_e)_s=B(X-2D_*).
\]
Proof: B_e≥B/2 is pointwise (ε+ρ/2)b≥ρ. This holds also on R³, requires no lower bound for B. On every nonzero smooth prefix B_e>0. Thus the exact dimensionless recharge diagnostic \(X_e=K/(\nu c B_e)=\lambda X,\ \lambda=B/B_e\in[1,2]\) satisfies
\[
(X_e)_s=\lambda(z-\widehat p+R_X)
 -(1+\chi+X_e-2\lambda D_*)X_e. \tag{2}
\]
No derivative of C0 remains in (2), and the response \(-X_e^2\) is explicit, with **F1 fully retained** as \(2\lambda D_* X_e\). This bounded change of normalization identifies whether density-centering movement, entropy growth or actual nonmatched source sustains recharge. It is not a new independent square to add to original alpha ledger. If one returns to X=X_e/λ, the exact λ_s term returns, so this alone does not close I. The genuine pointwise conditional sector for (2) on z≤0,X_e>0 is:
\[
 1+\chi+X_e\ge2\lambda D_*,\qquad
 \lambda(R_X-\hat p)\le\lambda|z|+(1+\chi+X_e-2\lambda D_*)X_e
 \quad\Longrightarrow\quad (X_e)_s\le0.
\]
Strict rise requires violation of the second threshold if first holds. In particular if entropy drift itself nonnegative (X≥2D_*), even smaller known c-growth/pressure threshold applies. These are explicit diagnostic sectors, not claims all fluid paths enter them. If \(X<2D_*\), entropy reduction may contribute normalized recharge without an increase of raw K. No universal sign of \(\lambda_s\) or D_* is presumed.

## 3. Coupling to the actual covariance, not pressure alone

Define x_p=C_p/(νcB), D=m/c+D_*≥0, π=p/(νc)=χ+m/c. Then X=x_p+D. Prior covariance law \(x_{p,s}=y+J_p-(1+2χ+(\log B)_s)x_p-\pi(X-E_*)\) implies exactly
\[
R_X-\hat p=J_p-\hat p-\chi x_p-\pi(X-E_*)
 +D_s+(1+\chi+(\log B)_s)D .
\]
This is the actual nonmatched signed source in (1), including changes of physical F1 D, not a pressure-only inequality. Subtracting the X drift before estimating gives the still signed combination
\[
 R_X-\hat p-(1+\chi+(\log B)_s)X
 =J_p-\hat p-(1+2χ+(\log B)_s)x_p-\pi(X-E_*)+D_s.
\]
The term \(-\pi X\) is not another independently usable damping: when D_s is expanded it returns the opposite common term from the shared covariance/gradient dynamics. Existing archive explicitly audits this cancellation. Every variance, pressure jerk and deformation source in J_p/R_X remains exactly from original NS.

## 4. Countably many cycles and scope of observed witness

For fixed threshold ξ=(χ−1)_+/χ, exact globally AC scalar G_X=log(1+X_+/5) has derivative 1_{X>0} X_s/(X+5); \((\xi G_X)_s=\xi_s G_X+\xi1_{X>0}X_s/(X+5)\). This holds at contacts and countable accumulations (AC chain and product rules); ξ_s is the actual signed derivative. Integrate with disjoint z<0 episodes to sum (1) and their actual endpoints. Signed differences telescope on contiguous pieces, not between distinct episodes whose gaps are omitted. On a compact prefix all terms locally integrable; no global summability or finite number of episodes assumed. At moving threshold include derivative of threshold in ξ_s. The missing uniform estimate is still the **joint** signed remainder in the original I+S ledger including actual activation, nonmatched covariance/F1 and z pressure; (2) isolates the density correction but does not replace that missing estimate.

Given witness rounded summary X:88.65→96.11, χ:307→269, z<0, on a→b≈1.8→2, ξ falls at endpoints. Thus using f(X)=(X+5)²/10,
\[
\Delta\mathcal S^+=\xi_b[f(X_b)-f(X_a)]+f(X_a)(\xi_b-\xi_a).
\]
Rounded preview ~+144.751 from stock change and −0.404 from endpoint activation, net ~+144.347. Exact activation need not decrease throughout; this is endpoint algebra. The reported storage 871.734→1016.075 is consistent with **unshifted** ξ(X+X²/10), not shifted +2.5ξ (same differences up to the small activation shift). Raw covariance K grows only if \(c_bB_bX_b>c_aB_aX_a\); need actual same-field B,c before deciding whether normalized X increase represents genuine K growth. Required pressure and covariance diagnostic time series: B,C0,B_e,c,K,x_p,D_*,E_*,J_p,\(\widehat p\),z,R_X, χ and ξ, collectively signed. Do not infer this from approximate X/χ alone. Separate real regeneration of K, normalized entropy/density correction, and activation.

**GLOBAL REGULARITY — OPEN.** No new dissipation, no assumed monotonicity, no claim of full critical signed absorption.
