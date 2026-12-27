# Entropy-normalized matched pressure, original signed alpha and actual joint source

This is an **alternative exact allocation of the same ledger** to previous original normalization (dd4d80d..., b029bac..., dd3b442...,4d05cda...,fc26cdd...). It removes the explicit derivative of a bounded density observable from both the variance and matched pressure responses, preserves the original I and nonnegative augmented endpoint, and identifies the price of changing normalization. It does NOT prove uniform regularity. No new J_E/A, no new ¾D3.

## 1. Definitions and exact change of coordinates

On any smooth nonzero compact prefix, \(U=\|u\|^2,Z=\|\omega\|^2,c=Z/U,k=(P-\nu A)/Z,\chi=k/(\nu c)\), clock \(ds/dt=2\nu c\). Original activated \(\xi=(\chi-b_{\rm thr})_+/\chi\) on χ>b_thr≥1, zero elsewhere, with signed derivative (moving threshold allowed AC). Original signed alpha input \(I_s=\xi(R_{T,np}+\widehat p-R_X)\); this is the exact μ/B identity from original source, not a new estimate. Here \(R_{T,np}=(a_0\mathcal R_b)/(2νc)-z\), \(a_0=1/(\nu c B)\). Use previous actual density b=log(1+ρ/ε), ρ=|ω|²/Z, \(\int\rho=1\), B=∫ρb>0, gradient terms \(D_b=\int b|\nabla\omega|²/Z,\ I_F=\int|\nabla\rho|²/(\rho+\epsilon)\). 
\[
D_*=(D_b+I_F/2)/(cB),\quad E_*=(2D_b+I_F/2)/(cB),\quad
X=K/(\nu cB).
\]
Previous exact pressure laws:
\[
\begin{aligned}
(\log B)_s&=X+L_*,
&\widehat p_s&=J_0-(2+3\chi)\widehat p,\\
y_s&=J_W-(2+3\chi+X+L_*)y-\widehat p X+\widehat p E_*,
&X_s&=y+R_X-(1+\chi+X+L_*)X.
\end{aligned}
\]
\(z=\widehat p+y\), where \(\widehat p=P_0/(2ν² c²)\), \(y=P_W/(2ν² c²B)\). \(J_0,J_W\) retain full pressure material-Hessian response and mixed density/viscous derivatives; not independent hypothetical forcing. No signs assumed.

Let \(C_0=\int[\rho-\epsilon b]\in[0,1]\), \(B_e=B-C_0=\int[(\rho+\epsilon)b-\rho]\), as derived fc26cdd... . Exactly \(B/2\le B_e\le B\), positive wherever nonzero, no uniform floor on R³; \((B_e)_s=B(X-2D_*)\), \(L_*=-2D_*+(C_0)_s/B\).
Define
\[
\lambda=B/B_e\in[1,2],\quad Y=\lambda X,\quad D_e=\lambda D_*,
\quad a_e=1+\chi+Y-2D_e .
\]
Then \((\log B_e)_s=Y-2D_e\), and
\[
\lambda_s/\lambda=(1-\lambda)(X-2D_*)+(C_0)_s/B.
\]
Define **entropy-matched pressure**
\[
z_e=\widehat p+\lambda y
=\frac{F-C_0 P_0}{2\nu^2c^2 B_e},
\qquad F=\int b\,z_p,\quad z_p=-\omega\cdot H_p\omega/Z,\quad P_0=\int z_p .
\]
Indeed \(P_W=F-BP_0\), so this is not \(\lambda z\): \(z_e=\lambda z-(\lambda-1)\widehat p\). Pressure weights differ by the exact subtraction \(C_0 P_0\); no equality of signs presumed. If z≤0 and \(\widehat p\ge0\), then z_e≤0; if z≥0 and \(\widehat p\le0\), then z_e≥0. Other combinations require actual sign.

## 2. Coupled entropy response, exact cancellation of C0 derivative

Derive \(Y_s=\lambda(X_s)+\lambda_s X\). The combined \(L_*\) and \(\lambda_s\) terms equal \(-(Y-2D_e)Y\). Thus
\[
Y_s=z_e-\widehat p+\lambda R_X-a_eY. \tag{1}
\]
Similarly \(y_e=\lambda y\) has
\[
(y_e)_s=\lambda J_W-(2+3\chi+Y-2D_e)y_e-\widehat p Y+\lambda\widehat p E_* .
\]
Adding exact \(\widehat p_s\) gives
\[
(z_e)_s=J_e-(2+3\chi+Y-2D_e)z_e,\qquad
J_e=J_0+\lambda J_W+\lambda\widehat p(E_*-2D_*).
\tag{2}
\]
Here \(E_*-2D_*=-I_F/(2cB)\) exactly, retaining true signed F1 return in J_e. In particular this source can have either sign, since \(\widehat p\) signed. Both (1),(2) contain no explicit C0_s or λ_s. Their common \(Y z_e\) opposing exchange is now exact in entropy normalization.

Set \(H_e=(z_e)_++Y²/2\). AC chain rule, including z_e=0 contacts (derivative of positive part zero a.e. there), yields
\[
(H_e)_s+(2+3\chi-2D_e)(z_e)_++a_eY²
=1_{z_e>0}J_e+Y(\lambda R_X-\widehat p)-Y(z_e)_- . \tag{3}
\]
The term \(-Y(z_e)_+\) from pressure evolution cancels \(+Y z_e\) from quadratic storage, leaving only signed \(-Y(z_e)_-\). This is one internal exchange, not a new irreversible debit.

## 3. Original alpha ledger and alternative nonnegative endpoint

Keep exact original I, not an entropy-rescaled source. Adding \((\xi Y)_s\) to it uses (1); **mean pressure \(\widehat p\) cancels**:
\[
(I+\xi Y)_s=\xi[R_{T,np}+(\lambda-1)R_X+z_e-a_eY]+\xi_sY.
\]
Hence with κ=1/5,
\[
F_e=Y+\kappa H_e+1/(2\kappa)=(Y+5)^2/10+(z_e)_+/5\ge0,\quad S_e=\xi F_e\ge0,
\]
and (3),
\[
\begin{aligned}
(I+S_e)_s
&+\xi\frac{3\chi-3-2D_e}{5}(z_e)_+
+\xi(1+Y/5)(z_e)_-
+\xi(1+a_e/5)Y²\\
&=\xi\left[
R_{T,np}+(\lambda-1)R_X-(1+\chi-2D_e)Y
+\frac15 1_{z_e>0}J_e+\frac15Y(\lambda R_X-\widehat p)
\right]+\xi_sF_e. \tag{4}
\end{aligned}
\]
This is an exact signed equation for the ORIGINAL I with a different lower-bounded endpoint. It applies for both pressure signs, without division by ξ, Y, or z_e. It uses no λ_s, C0_s. Density correction now replaced by a bounded multiplicative change in actual source weights; in particular \((\lambda-1)R_X\) is genuine unmatched coefficient, not omitted. Preserve F1 \(D_e,E_*-2D_*\), pressure jerk and moving mask. The endpoint remains nonnegative even if B_e→0, although associated coefficients need not remain bounded.

**Favorable allocations.** On χ>b_thr≥1, D_e≤3(χ−1)/2 the positive-pressure coefficient is nonnegative. On Y≥−5 the negative-pressure coefficient is nonnegative. On a_e≥0 the original unit \(\xi Y²\) debit (in this alternative normalization) is retained, no extra reserve. Decreasing activation ξ_s≤0 gives nonpositive ξ_sF_e exactly. The simultaneous intersection is a genuine sign-favorable sector of the new ledger, not proof the right side is bounded. In negative-pressure positive-Y sector, (1) shows actual rise requires \(\lambda R_X-\widehat p>a_e Y+|z_e|\). Normalization drift a_e can be negative, so no universal conclusion. On Y<−5 pressure term can have adverse sign. On D_e large, F1 return can defeat pressure coefficient. No assumption of reaching favorable sectors.

On inactive mask ξ=0, derivative vanishes a.e.; no reset of physical state. At arbitrary countable z_e sign/activation transitions the AC chain rule and global primitive integrate across full history; all incomplete terminal pieces retain endpoint. Decomposing positive and negative masks after exact internal cancellation is allowed; discarding the signed source on their gaps is not.

## 4. Why matching original source exactly would restore removed normalization derivative

The original linear storage cancels the −R_X in I_s with +R_X in X_s. In entropy coordinates +λR_X occurs instead. In a direct C¹ storage correction \(f(Y,z_e,\lambda)\), with λ_s having no explicitly separated R_X, matching the original coefficient via Y_s requires \(\lambda f_Y=1\), hence \(f=Y/\lambda+\psi(z_e,\lambda)\). Retaining exactly the original linear-plus-quadratic coefficient would require \(\lambda f_Y=1+\kappa X\), hence \(f=Y/\lambda+\kappa Y²/(2\lambda²)+\psi(z_e,\lambda)\). In either case f_λ cannot vanish for all Y. The exact λ_s has the removed C0_s/B. This is a structural coefficient obstruction to **simple algebraic reweighting**, not a no-go theorem for arbitrary dynamical identities: R_X,J_e and F1 may be jointly constrained by full NS, which remains the actual question. Using f=Y/λ merely restores the original normalized ledger, not a new cancellation. A density term bounded at endpoints does not bound its integral under singularly changing weights.

## 5. Cumulative limit and first remaining source

For each compact smooth prefix all above quantities AC in s, epsilon fixed positive test; on R³ integration by parts by cutoff with physical smooth norms. Nonzero U,Z,B_e suffice pointwise, no assumption their future positive lower. If U→0 at finite hypothetical singular T*, s→∞; if U→U*>0, s has finite upper limit, but neither finite s nor bounded λ proves integrability of (4)'s actual weighted source. No assumption time remains after T* to calm. The signed endpoint S_e≥0 makes (4) a valid **alternative** way to upper-bound original I or its record deficit only if the combined actual source minus actual left response can be bounded uniformly on the same history to T*. Explicit left coefficients and exact right side (4) are the remaining obligation; a bound of λ alone does not close it, nor does pressure sign alone. Do not retain both old and new storage debit as independent contributions.

The real test for NEMESIS is the joint signed ledger (4), simultaneously with actual old ledger (as cross-check, not sum): \(B,C_0,B_e,\lambda,X,Y,D_*,D_e,I_F,\widehat p,z,z_e,R_X,J_0,J_W,J_e,R_{T,np},\xi_s\). In the negative-z actual refill witness distinguish z_e sign, true K change, entropy normalization, and covariance/F1 contribution before estimating. No new higher norm assumption.

**GLOBAL REGULARITY — OPEN**, exact improvement in cancellation and endpoint, no proof of uniform joint source control.
