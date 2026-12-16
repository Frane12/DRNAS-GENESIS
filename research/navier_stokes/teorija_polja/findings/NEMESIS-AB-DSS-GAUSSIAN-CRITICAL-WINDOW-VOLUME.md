# NEMESIS — DSS Gaussian critical window and signed volume-pressure cycle ledger
17 Dec 2026 local. Prewrite HEAD c6d1ad125ab2754ec619052062f11e70314aa85d. Additive to ee5d5688 and 8a1a53e5, and DRNAS_Polje_i_prijenos.pdf sections 2–5. Distinct from P0 REV3 full-viscosity critical overlap (index c6d1ad12). No bibliographic novelty claim.

Let tau=T-t, s=log(T/tau), W a hypothetical nonzero smooth rotated DSS profile with period L, W=O(r^-1), grad W=O(r^-2), q=O(r^-2) and sufficient higher derivatives/decay for all pairings below. The unforced equation is W_s+(W+y.grad W)/2+(W.grad)W=-grad q+nu Delta W. Fix sigma>0 in similarity space and H=exp(sigma Delta), U=HW, e=|W|²/2, stress T=H(W tensor W)-U tensor U, k=tr T/2. Write Q=int k, Z=int k², V=Q²/Z, Y=||grad W||², Y_sigma=||grad U||². W need not be L2: Q is finite by heat covariance identity T=2 int_0^sigma exp((sigma-r)Delta)[grad H_r W (grad H_r W)^T] dr; thus Q=int_0^sigma ||grad H_r W||² dr<sigma Y for nonzero profile, by strict Fourier heat contraction of grad W in L2. k and its products are integrable by decay; for fixed sigma, k=O(r^-4) via the covariance or Gaussian increments. Q,Z,V positive and periodic under the orthogonal recurrence. Physical filter is exp(sigma tau Delta_x), so Q_phys=tau^(1/2)Q, V_phys=tau^(3/2)V, Q_phys/V_phys=tau^-1 Q/V. Finite energy alone does not exclude concentration.

Exact commutator H(y.grad f)=y.grad Hf+2sigma Delta Hf, from the Gaussian kernel or [Delta,y.grad]=2Delta. Applying H to both full velocity and full energy equations gives effective resolved diffusivity nu-sigma. Subtract the resolved energy:
    k_s+k+(y.grad k)/2+div F=(nu-sigma)Delta k+P-D,
    P=-sym(grad U):T,
    D=nu H(|grad W|²)-(nu-sigma)|grad U|²,
    F=H[(e+q)W]-(|U|²/2+Hq)U-T U.
D>=0 for all sigma by Jensen, and int D=nu Y-(nu-sigma)Y_sigma. For sigma>nu the diagnostic diffusion coefficient becomes negative; this is a filter-width effect, not physical negative viscosity. At sigma=nu the explicit Laplacian of k cancels exactly, while D=nu H(|grad W|²) remains positive. Do not drop D.

Spatial integration gives Q'=Q/2+Pi-nu Y+(nu-sigma)Y_sigma, Pi=int P. Thus for 0<sigma<=nu,
    (1/L) int_0^L Pi/Q ds
    = (1/L) int_0^L [nu Y-(nu-sigma)Y_sigma]/Q ds - 1/2
    > 1/2,
since numerator >=sigma Y>Q. With DRNAS signed stress anisotropy A and global tensor cosine C defined in the uploaded note, Pi/Q=(2/sqrt(3)) A C sqrt(Y_sigma/V), valid with finite grad norms and covariance. Hence
    mean_s [A C sqrt(Y_sigma/V)] > sqrt(3)/4
for every 0<sigma<=nu. At critical width sigma=nu the exact right hand side before lower bounding is mean(nu Y/Q)-1/2. This is a dimensionless similarity-time threshold, not the physical 7/24 or high-output force threshold. No absolute replacement of C. A certified upper bound <=sqrt(3)/4 would refute a nonzero periodic profile under hypotheses. No such upper bound obtained.

For the volume ledger, multiply local k equation by 2k and integrate, using divergence y=3:
    Z'=-Z/2+2 int grad k.F+2 int k(P-D)-2(nu-sigma)||grad k||².
Thus at sigma=nu, periodicity implies
    mean_s [ (int grad k.F+int k(P-D))/Z ] = 1/4.
Split F=F_p+F_adv, F_p=H(qW)-(Hq)U. Exactly
    (log V)'=3/2+2(Pi-int D)/Q
             -2[int grad k.F+int k(P-D)-(nu-sigma)||grad k||²]/Z.
The pressure contribution to log V is -2 int grad k.F_p/Z. No definite sign is implied by the L4 pressure work in 8a1a53e5. In particular a positive contribution to V in some physical simulations does not contradict a positive L4 pressure work. Both are different test functions. At critical width and over a period, the total intrinsic log V change is zero, while physical volume log change is -3L/2. The signed ledger must retain advection, stress work and dissipation; pressure alone cannot be inferred. Necessary conditions are equivalent to identities of a genuine profile, not an independent existence proof.

Operational: actual main index c6d1ad12 checked; recent run IDs unchanged (latest 49915322266). AB public README re-fetched: certificate and interval computation absent from repository. No actual profile data, no DNS, no grid/dt or interval test, no dispatch. Next priority is to bound the signed geometric cycle integrand independently on certified profile data (or analytic upper bound using actual equation, not symmetry alone). No contradiction established; global R3 open from this work.
