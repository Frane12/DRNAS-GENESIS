# YOYO: sharper inactive concentration clock and mixed adaptive-history coefficients

Final substantive overnight refinement, independent NEMESIS proof audit. This note REPLACES the exponent and Young allocations of YOYO-ROTATION-CONCENTRATION-TRANSFER.md; no duplicate reserve/term charge. All full R³ unforced smooth strong NS, same initial data and previous clocks. No new simulation or remote write. Still not global regularity.

## W. Sharpen all-phase exponent β from 55/24 to 35/16

Use the previous physical L=κ M^-β √V with V=∫r⁴, f=r², d_f=||∇f||₂², X=d_f/√V, Y_dir=∫r⁴|∇ξ|²/√V. Keep exact V′ and normalization, active reserve argument unchanged for every β≥3/2 (choose κ²≤Z0^(2β−3)/512 with new β). The previous inactive interpolation was valid but not optimal. The actual fourth-moment dissipation also obeys Nash:
√V=||f||₂≤C(2Z)^(2/5)||∇f||₂^(3/5),
so X≥c V^(7/6)Z^-4/3. Therefore
V^(5/24) X^(1/4)≤ C X^(3/7) Z^(5/21).
Previous exact inactive L′ growth term ≤Cκ M^-β W3^(1/3) V^(5/24)X^(1/4) now bounded by Cκ M^-β W3^(1/3) Z^(5/21) X^(3/7). Young with conjugates 7/3,7/4 spends κν/2 M^-β X and leaves
C κν^-3/4 M^-β W3^(7/12) Z^(5/12).
Use inactivity W3^(7/12)≤C δ^(7/4) M^(7/3) and previously proved GN W3^(7/12)≤C Z^(7/48)D^(21/16), interpolate latter weight θ=1/4:
C κν^-3/4 δ^(21/16) M^(7/4−β) Z^(29/64) D^(21/64).
At β=35/16 this is exactly C κν^-3/4 δ^(21/16) (AD)^(21/64) Z^(43/64), uniformly integrable with C_D^(21/64) C_E^(43/64). Active/inactive transitions not differentiated or reset. This improves the *actual* pending pressure/gradient absorption capacity without altering any earlier direct-source or pressure masks. The same physical sinks survive. In particular g rate of historical² cross in U,V now has M^(-8+2β)=M^-29/8 instead of M^-41/12. Rebuild all relevant L constants using this sharper β; do not sum both L ledgers.

## X. Close mixed fixed-history × adaptive-history coefficients, not merely fixed-history squared

Fixed-lag reference strain S_B is uniformly bounded B0. Adaptive gradient reference strain S_{b_g} satisfies ||S_{b_g}||∞²≤C R^(10/7), R=M/Z0, by the already proved endpoint smoothing derivative m=1, with L_heat~R^-2/7 and low output cutoff Λ_grad~R^2/7: Fourier bound L_heat^-5 and Λ_grad^5 have exactly exponent 10/7. This includes actual heat/affine history (not just current low frequencies). Define H=b_g−B as velocity difference between two previously exact reference fields, N=c_g actual recent velocity relative to adaptive reference. Then full S=S_B+S_H+S_N, α_B,α_H,α_N their directional contractions against FULL ξ, and previously fixed-recent α_C=α_H+α_N. ||α_H||∞≤C R^(5/7), including fixed reference subtraction.

Expand a²=1_{α>0}(α_B+α_H+α_N)². Prior U,V closed B². The distinct coefficient 2α_Bα_H now satisfies square ≤C R^(10/7). For the actual surviving high-pressure cross with ℓ_c=Δc_g and actual Q_c (two recent gradient tensor), use exactly former treatment with B0² replaced by absolute mixed coefficient bound C R^5/7. In both:
* Full curl/gradient Cauchy with ∫r²|G|²=√V(X/4+Y_dir), adaptive g_b≤CM/Z0.
* First product Young spends κν/8 each on M^-β(X+Y_dir); integrable Grönwall rate multiplying L has M^(-8+2β+10/7)=M^(-123/56)<M^-2 up to fixed Z0 factor, multiplied by ||∇p_R||₂² or D+D_v,g, respectively. Prior exact weighted clocks pay both.
* Correction from G_b is ≤C M^(-3+5/7)√Z times ||∇p_R||₂ or √(D+D_v,g), and Cauchy splitting M^-2 on latter squared quantities leaves M^-18/7 Z, finite.

Reallocate prior two B² Young steps to κν/8 each as well; four steps total κν/2 on X+Ydir. This keeps at least κν/2 M^-β X +3κν/2 M^-β Ydir in all phases after inactive debit. No extra rotation/W4/angle consumption. B² and 2BH exact distinct terms under full α>0, not two alternative splits or duplicate charges. In remaining cross and Q_c the H², 2BN, 2HN, N² terms are still open.

For T_c both recent gradient factors, expand full S and a², a³ using the same fixed/adaptive/recent decomposition. Every strain monomial of degree three containing only B and H with at least one B has sup norm ≤C R^(10/7), because at most two H factors. Its absolute K weighted T_c debit is bounded by C M^(-4+10/7)(D+D_v,g)≤C M^-2(D+D_v,g), finite by same adaptive clock. Previously all-B term remains paid; newly close only the distinct B/H monomials with one or two H. Pure H³ not claimed paid from this bound (M^-13/7 D is not covered by M^-2D clock); terms with N remain open.

Thus exact joined-stock budget survives with the same coercive record j/128, rotation/W4 and geometric sinks, finite integrable data-dependent Grönwall coefficient, fewer real open terms. No absolute bound on L or residual is assumed. The signed-prefix condition retains same validity under monotone integrating factor as prior U. This is a true further closure of the mixed *history* coefficients, not of all mixed high-frequency terms.

## Y. Explicit local negative control for tempting instantaneous pure geometric absorption

NEMESIS constructed smooth solenoidal local polynomial jet
u(x,y,z)=(-x−(r0/2)y, −y+(r0/2)x, 2z+b y²/2), r0>0.
At origin, ω=(0,0,r0), S=diag(−1,−1,2), α=2, G=(∂jω_i) has only G_12=b and ∇r=∇α=0. Q=Σ G_ij (∂j S_ik)ω_k=0, T=6a²S:GGᵀ−4a³|G|²=−56 b², hence its sign in K's viscous budget is adverse. Local directional density r⁴|∇ξ|²=r0² b², W4 density r0² a⁴ and rotational density r0⁴a² all vanish as r0→0 at fixed b, while adverse T does not. Compactification preserves this genuine admissible initial velocity jet: each homogeneous divergence-free polynomial u_m has vector potential −x×u_m/(m+2) since curl(x×u_m)=−(m+2)u_m. Curl a smooth cutoff of summed potentials equal to one near origin. This is an exact smooth compact solenoidal initial field; no inference to its later solution or actual adaptive reference split. When assigning equal local S_B=S_C=S/2 for algebraic checking of mixed coefficients, this is strictly an algebraic split, not a verified YOYO-history state. Hence no universal pointwise local absorption by just these local reserves follows from incompressibility and geometry alone; no counterexample to cumulative NS regularity or to a genuinely time-dependent cancellation. This negative control is why closing only the actual history terms above is the honest outcome.

No new DNS, no remote writes. All remaining recent pressure reflection-gradient, recent strain square, turning and unresolved mixed/high gradient tensors need a real signed cumulative cap. Do not equate exact algebraic tests or extra sinks with a closed global proof.
