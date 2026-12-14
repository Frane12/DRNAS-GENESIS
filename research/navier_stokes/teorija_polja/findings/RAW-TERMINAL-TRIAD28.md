# RAW-TERMINAL-TRIAD28 — terminal localization to high-input/high-output triads

14.12.2026. Targeted continuation of RAW-TERMINAL-FORCE27 and RAW-TERMINAL-MEMORY26; inherits the first-hit threshold and continuation premises of RAW-FIXED-HIT14. Smooth real solenoidal unforced NS on R³, ν>0, sufficient decay and regularity on smooth prefixes, physical L² and unitary Fourier transform. Separate normalized T³ checks. General R³ regularity OPEN; no bibliographic novelty claim.

## 1. Exact split and weighted convolution
Write A=−Δ, Λ=A^(1/2), N(u)=−Π div(u⊗u). Let r=|ξ|, m_K(r)=r³/(r²+K²), w_K(r)=sqrt(m_K(r)), H_K=||w_K(Λ)u||²/2. For [a,T], d=T−a>0, define the quadratic norm of a projected force F:
B(F)=∫_a^T∫ [r/(r²+K²)](1−exp(−2νdr²)) |Fhat(ξ,t)|² dξdt.
FORCE27 gives J(F)=∫_a^T w_K(Λ)exp(−ν(T−t)A)F(t)dt, with ||J(F)||²≤B(F)/(2ν). No additional viscous cost. For l=P_{r≤L}u, z=u−l, define N_HH=N(z), N_L=N(u)−N(z)=−Π[(l·∇)u+(z·∇)l]. Split N_HH further into N_HHL=P_{r≤R}N_HH and N_HHH=P_{r>R}N_HH. Exact force splits, not separate evolutions. The two HH output supports are orthogonal; N_L may interfere with either. B(N) need not equal their sum.

The radial w is increasing. For p,q∈R³, using the decreasing denominator factor (r²+K²)^(-1/2) at the scalar sum and convexity of r^(3/2),
w(|p+q|) ≤ w(|p|+|q|) ≤ sqrt(2)[w(|p|)+w(|q|)].
The sqrt(2) is approached for equal parallel inputs deep below K. Thus in |p|≤|q|, w(|p+q|)≤2sqrt(2)w(|q|). The Fourier divergence contraction has norm ≤r and Leray norm ≤1; c_F=(2π)^(-3/2). For min(|p|,|q|)≤L, use the two sorted regions and scalar absolute velocity majorants. Young's inequality yields
||w_K(Λ)Λ^(-1) N_L||₂ ≤ 4sqrt(2)c_F ||lhat||₁ ||w_K uhat||₂.
Using ||lhat||₁²≤(4π/3)L³·2E(t), E=||u||²/2, and dropping the heat factor ≤1:
B(N_L)≤64 c_F²∫ ||lhat||₁²H_K dt ≤ [64/(3π²)] L³∫ E(t)H_K(t)dt.
On a first-hit interval H_K≤h_* and E≤E(s), so B(N_L)≤64 E(s)h_* L³ d/(3π²). No assumption on instantaneous transfer signs.

## 2. Low output of two high inputs
For every ξ, |Nhat_HH|≤c_F r ||zhat||₂²≤2c_F r E(s). Integrate output ball and use m_K≤r³/K² and 1−exp(−x)≤min(1,x):
B(N_HHL) ≤ min{E(s)² d R⁶/(3π² K²), ν E(s)² d² R⁸/(2π² K²)}.
The same estimate applies to low outputs of complete N. These are physical R³ Fourier-ball constants, not normalized T³ constants.

## 3. Necessary triple-high terminal response
Fix one trajectory. Inherit FIXED-HIT14 small critical threshold h_*>0 independent of K, the associated H¹ continuation premise, and first-hit times T_K→T* if a finite maximal strong-solution endpoint T* exists. MEMORY26 selects a_K with d_K=T_K−a_K=o(K^(-4/3)) and G_K(T_K;a_K)→0. Use fixed dimensional references K_ref,L_ref,R_ref>0 and set L_K=L_ref(K/K_ref)^(4/9), R_K=R_ref(K/K_ref)^(7/12). Then L_K³d_K→0 and d_K²R_K⁸/K²→0. Hence B(N_L),B(N_HHL)→0. FORCE27 gives J(N)=w_K u(T_K)−w_K exp(−νd_K A)u(a_K), whose norm tends to sqrt(2h_*). By linearity and the two vanishing bounds,
||J(N_HHH)||₂ → sqrt(2h_*),
liminf_{K→∞} B(N_HHH) ≥ 4νh_*.
An eventual uniform strict gap below 4νh_* in this remaining force budget excludes that endpoint under inherited premises. The three Fourier legs exceed growing cutoffs in the surviving response; not necessarily comparable in magnitude or all above K. This is a necessary response localization, not a proof of absent high-high transfer or global regularity.

An optional dissipative sufficient cap follows by the same weighted convolution for z alone. Let D_{>L}=∫_{r>L}r²|uhat|², D_{K,>L}=∫_{r>L}r⁴/(r²+K²)|uhat|². If S_1,S_{1/2} are the homogeneous R³ Sobolev constants for dot H¹→L⁶ and dot H^(1/2)→L³, apply Hölder to inverse Fourier transforms of |zhat| and w_K|zhat|, whose Sobolev norms are those of z and weighted z. Then
B(N_HHH)≤B(N_HH)≤8 S_1² S_{1/2}²∫ D_{>L}D_{K,>L}dt.
Hence at the hypothetical endpoint liminf of this last integral ≥νh_*/(2 S_1² S_{1/2}²). Energy only controls ∫D, not this product. Analytic cap; not numerically exercised using R³ constants. No unconditional upper bound.

## 4. Executed tests
Verified all six SHA256 entries of parent FORCE27 archive. Parent solver copied unchanged. Python/NumPy/SciPy, normalized T³, full retained projected rotational quadratic PDE operator with component 3|k_i|<n dealiasing, RK4, ν=.02, T=.05. Eight configurations: phase pair +1/−1 on 24³ and 32³ dt=.005; phase −1 on 32³ dt=.0025; random seed 41628 on 24³ and 32³ dt=.005 and 32³ dt=.0025. Seven parent configurations replayed, one additional temporal refinement, no new independent initial family. K={2,4,8,16,32,64}, input L={1,1.5,2.1}, output R={2,4}, starts a={0,.025,.04}. Used exact Fourier masks, N_L=N−N_HH, and independently reconstructed projected advection for N_L and N_HH at initial/final states. Periodic caps use lattice counts/sums, not R³ ball constants. Time integrals use RK4 stage quadrature. Checked both pointwise low-input caps, low-output cap, integrated component bounds, norm triangle, component and full vector Duhamel ledgers. 22032 pointwise cut/channel groups, 864 window/cut groups (each multiple checks), all pass. Scalar quasi-subadditivity: 20000 random vector pairs + 1000 parallel tests; max ratio .9886563445624806 for random, parallel 1+2.22e-16 roundoff; analytic proof above.

Max independent advection versus rotation coefficient defect 1.659302030276669e-15; full vector Duhamel ledger defect 1.2026575706728623e-11; split integrated-vector defect 5.808414280864047e-17. All component gap/budget ratios ≤.9999876909281242. Max sampled Q-edge fraction (fourth-moment fraction on max component ≥floor(n/3)−1) 1.6718684232989354e-6; all below .001 diagnostic. Max actual no-heat low-input force square / local discrete cap .006176805469921286; max integrated low-input budget / coarse discrete cap 2.561971544117624e-6; max integrated HH low-output budget / discrete energy cap .0014346246261956023. Bounds deliberately conservative.

At K=8, L=1.5, R=2, a=.025, 32³:
|case|dt|B(full)|B(low input)|B(HH low output)|B(HH high output)|sqrt(B(HHH)/B(full))|
|---|---:|---:|---:|---:|---:|---:|
|phase +1|.005|8.82570500478686e-6|8.794391605497803e-6|5.874394756632708e-10|3.0603470400345534e-8|.058885807549784196|
|phase −1|.0025|.00012956508827346688|.00012953285895623762|5.941011322559781e-10|3.0719611022427287e-8|.015397983804520156|
|random 41628|.0025|3.948745543215341e-5|9.92427241421813e-6|3.7405384064442e-7|2.8169574679657256e-5|.8446184627036837|

Random case has substantial triple-high forcing on a regular window. Budget ratios are not exclusive shares due to cross terms. Matched 24→32 maximum absolute HHH budget difference 1.68874045940287e-15 for phase pair and 1.0418320215864127e-10 for seed41628. Matched dt halving on 32³ gives 7.734728961104279e-14 and 6.630981896384169e-12 respectively (phase −1, random). Sampled diagnostics, not interval-certified time quadrature, continuum resolution or a singular endpoint test. No new R³ DNS, native CORE dispatch, PDF revision, scheduler change or proof-ledger admission.

## 5. Provenance
Initial main 73b9fadd76b340b5754ea77948648dd5872bd680. Preserve parallel SIGNED-SEGMENT26 and subsequent changes. Original parent code SHA256 f0dfbe1641c06cd16776bc96d1ede5e7cb79d558e0ac43d6823fbc6edc4135ed; check28.py SHA256 01c4855f9c8c9259a6a4af5b34c3ac98b4087d1f1d8258b6e3fc5ac133dc0f5e; result.json SHA256 000a117dd834fcf8c8b13a8c3cbe04e4e9470a143553ea7813e3e342b19f001a; run.log SHA256 88f1aab7d82f6dd7e560dd989fe20a08efa1164068aaf406bbc4b882768385b1. Reproduce OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python check28.py. On GitHub parent27.py is a wrapper importing FORCE27's same parent. Local complete ZIP DRNAS_RAW_TERMINAL_TRIAD28_reprodukcija.zip SHA256 c6a2909380abe56f39f14f7cfc261221e38a8c370deeb16df07381df4ef7c05b, CRC passed; binary not uploaded to repo. Autonomous choices grids, cuts, window panel, seed for scalar test. First streaming exec unavailable, normal container run succeeded. Next: derive a bound for surviving projected triple-high force along one fixed trajectory, perhaps exploiting triad angles and signed cross-channel interference. R³ OPEN.
