# FEED-GATE10 — neighbouring-band feeding and cumulative tail-dissipation gate
2026-12-13. Extends RENEWAL-ENERGY09 (6349dff2fc1b07cb6e91bcf7de783043fd1a56cd), HYBRID-RENEWAL08, FT31-SHARP-TURN01 and the STRAIN13 tail-work identity in the user-supplied continuation criterion. Read ENERGY09, listed 10 open PRs, and rechecked main at 4c1d820e179ab570ee51b0180f7140e62d6b2169 (parallel STATUS.md update read). No claim of bibliographic novelty. This is a sufficient conditional bound, not a proof of arbitrary-data regularity.

## FG10.1 Exact tail balance and adjacent-band source (R³)
Assume unforced smooth real solenoidal finite-energy NS on [t0,T), finite T, ν>0, sufficient regularity for H¹ and H² identities. Fixed dyadic m>0, unitary Fourier transform, physical Lebesgue norms. Write v=P_<m u, w=P_>=m u, U_w=||w||₂², G_w=||grad w||₂², G=||grad u||₂², U=||u||₂², S_v=sym grad v. With J=-<w,(u.grad)u>, integration by parts gives
U_w'/2+νG_w=J=-<w,(v.grad)v>-integral w^T S_v w dx.
Transport by u of w integrates to zero; pressure and Fourier projection cancel against divergence-free w. Define b=||P_>=m P_Leray[(v.grad)v]||₂ and ℓ=||(-λ_min(S_v))_+||∞. Then J<=b sqrt(U_w)+ℓ U_w, G_w>=m²U_w. With l=P_<m/2 u, q=v-l, the low-low product (l.grad)l has support |ξ|<m. Exactly
b=||P_>=m P_Leray[(v.grad)q+(q.grad)l]||₂
<=||v||∞||grad q||₂+||q||₂||grad l||∞.
No assumption of monotone transfer or a constant sign for the compression term.

## FG10.2 Energy-clock bridge
Use ENERGY09: G'+2νP_v <= aG+cν h G_w³, cν=1/(13824π⁴ν³), h=(256/27)H_beta(z_opt), Ψ=max(h,0) in [0,1], f=G_w/G. Here a=2L(1+sqrt(f)+f), L=||grad v||∞,F; alternatively any larger nonnegative a, e.g. 6L (only low observable), is valid. Set A(t)=integral_{t0}^t a. Fixed m and energy bound A uniformly on finite T. Define the *weighted* active budget B(t)=integral e^A Ψ f³ (-dU). Since -dU=2νG dt, Ψ f²<=1, B(t)<=R(t):=2ν integral e^A G_w dt. All integrals start at t0. For finite T, R(T)<infinity by energy and bounded A. Differentiate E_w=e^A U_w:
E_w'+2ν e^A G_w <= e^A[(a+2ℓ)U_w+2b sqrt(U_w)].
Let d=1-sup_{t0<=s<T}(a+2ℓ)/(2νm²). If d>0, define Q(t)=integral e^A b²/(2νm²) dt. Then
d R(t) <= U_w(t0)-E_w(t)+2 sqrt(Q(t) R(t)).
The Cauchy step uses integral e^A U_w <= R/(2νm²). Discard -E_w(t)<=0 and solve the quadratic in sqrt(R):
B(T)<=R(T)<= (sqrt(Q(T))+sqrt(Q(T)+d U_w(t0)))²/d².
Boundary cases Q=0 and U_w(t0)=0 give U_w(t0)/d and 4Q/d² respectively. This bound is valid for d>0 only. Hence a sufficient H¹ continuation gate on R³ is
G(t0) (sqrt(Q)+sqrt(Q+d U_w(t0)))²/d² < 27648π⁴ν⁴.
The earlier ENERGY09 criterion remains valid when the new gate is not applicable.

## FG10.3 Fallback without positive reserve
For y=sqrt(U_w), the tail balance and Poincaré on w give upper Dini comparison y'<= (ℓ-νm²)y+b where y>0, extended at zero by the norm derivative of the projected PDE (there w=0 and w_t=-P_>=m P_Leray[(v.grad)v]). Thus y(t)<=Y(t) solving Y'=(ℓ-νm²)Y+b, Y(t0)=sqrt(U_w(t0)), or use any verified majorants in the scalar comparison. Integrate the E_w balance without absorbing:
B(T)<=U_w(t0)+integral e^A[(a+2ℓ)Y²+2bY] dt.
This may be combined by minimum with the ENERGY09 energy-drop cap and, when d>0, FG10.2. It does not need d>0, but can be very loose. For a fully data-based coarse bound use L<=L0=(2π)^(-3/2)sqrt(4πm⁵/5)||u(t0)||₂, a<=6L0, ℓ<=L0 and b<=||v||∞||grad v||₂ <=(2π)^(-3/2)sqrt(4πm³/3) m U(t0); taking larger nonnegative envelopes is valid. Increasing m does not guarantee d>0 or small budget, because L0 grows like m^(5/2). No uniform smallness conclusion for arbitrary data.
Dimensions: U_w and Q=L⁵/time²; b=L^(5/2)/time²; G=L³/time²; a,ℓ,νm²=1/time; A,d dimensionless; G*B and ν⁴=L⁸/time⁴.

## FG10.4 Archived periodic Galerkin replay, NOT an R³ certificate
Read three original FT31-J ZIPs (run 48820922888), SHA-256 verified against previous audit:
n96 d34b613ff4855ad58b10a9323a3cbbfb06b29cee5a9e1584f98a1a5a88bff7ff
n96fine 2cf7e60e422af8440f44324308bc4d80a535d0bd2abcbf2ab302da74fc8634be
n128fine bf51f89b014e320c423e9264eff5f1b9de6e3f84d9f525f280a554a5ce9a2bb1.
Three stored states t=9.1, ν=.003, cuts m=4,8,16, nine instantaneous operator evaluations. Periodic normalized spatial means and original strict cubic Galerkin mask, FFT in double precision; no new time integration. Direct nonlinear projection J vs split: max absolute defect 1.0408340855860843e-17. Direct low source vs adjacent-band source: max L² defect 7.371827895292211e-16. Compression positive 8/9, negative 1/9; at m=16 values +0.000917310715284 (N96 coarse), +0.000918544927183 (N96 fine), -0.000406074239572 (N128 fine). Sign is not spatially converged. At N128fine,m=16: J=.0392272136107473, generation=.0396332878503196, compression=-.000406074239572, J-νG_w=.00209830709186137. Maximum across nine J/(b sqrt(U_w)+L_Fourier U_w) .008292838277769823; Fourier l1 majorant L_Fourier bounds gradient pointwise (up to unvalidated roundoff). Capacity is very loose; this ratio is a diagnostic not a universal bound. Using G of the prior FT31 checkpoint replay, L>=sqrt(G_v) in normalized torus units. The lower bound sqrt(G_v)(1+sqrt(f)+f)/(νm²) for (a+2ℓ)/(2νm²) ranges 12.440736241856566 to 113.3315695346339 at these nine cases. Thus the positive-reserve premise fails even at the sampled state for all nine with ENERGY09 a; no claim that FG10.2 passes. No time integral or interval certification here. R³ and T³ constants not interchanged.
Local replay script check.py SHA256 8dc87873d6c4b72588a47bc873cb66b0a03d8cc5dbc6b8864c54f738aec60064; result.json SHA256 75df2b0fc2303e48c9ea290d56d55215cefc5f5f101146b3da4dea50f226f1fe. Reproduce: python check.py --root DIR --out result.json with the above three ft31j-{tag}.zip files, NumPy and SciPy. Local package preserves code and output. Prior G values: FT31-SHARP-TURN01 results.json. No native Core or CI dispatch, no fresh DNS. No expert peer review. Independent cutoff and checkpoint selection. Main changes only new finding. The parallel local TAIL-POOL09 candidate was not independently audited/merged here. Universal regularity remains OPEN. Next: reduce the capacity by signed alignment and certify the low-source time integral; test actual d and fallback over entire stored paths, not only one time.
