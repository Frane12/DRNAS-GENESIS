# CORE SHELL-RECHARGE43 — scale-normalized energy reservoir and exponential recharge memory

Base observed ac85f8cce78a96a927ab1cb6bbe2a5b29b2587ce. Uses HIGH-RESERVOIR42, ABSORPTION40, EXPOSURE41 and conditional 6.51R/FLUX38. Smooth decaying incompressible unforced R3 prefix; rho,nu>0. No bibliographic novelty claim; not an independent closure premise.

For k>0, h_k=P_{|xi|>=k}u, l_k=u-h_k, E_k=rho||h_k||_2^2/2, Y_k=||grad h_k||_2^2. The nested TAIL reservoirs E_{2k}<=E_k, not necessarily the individual disjoint shell energies E_k-E_{2k}. From HIGH-RESERVOIR42:
  E_k'=I_k-rho nu Y_k, I_k=-rho<h_k,(l_k.grad)l_k>-rho<h_k,(h_k.grad)l_k.
  Y_k>=2k^2 E_k/rho.
  E_k(t)<=exp(-2nu k^2(t-s)) E_k(s)+int_s^t exp(-2nu k^2(t-r)) I_k(r) dr.
The last inequality retains the SIGNED recharge. Replacing I_k by its positive part is a weaker bound. The natural critical scale is R_k=k E_k/(rho nu^2), not E_k alone. In dimensionless time tau=nu k^2 t, R_k' <= J_k-2R_k, J_k=I_k/(rho nu^3 k). Thus sustaining R_k>=r_0 across an interval with equal endpoints requires int J_k d tau >=2r_0 Delta tau. For a fixed smooth s, R_k(s)->0 as k->infty. Also int_s^T R_k dt <= [int_s^T rho nu Y_k dt]/(2rho nu^3 k)=o(1/k). This is not a uniform-in-time bound. Critical E_k proportional to 1/k is decreasing, geometric absolute costs summable, R_k constant. No contradiction from finite energy alone.

## A uniform critical tail-energy gap suffices for viscous absorption
For a fixed high field h=P_{|xi|>=M}u at a smooth time define A^2=sup_{k>0} k||P_{|xi|>=k}h||_2^2. A has units of viscosity. For k<M the bound follows from the value k=M. Let h_{<L} be its low-pass, h_{>=L} the tail. Dyadic shells and Fourier Cauchy-Schwarz give ||h_{<L}||_infty <= C A L: each shell of upper radius 2q contributes <=C q^(3/2)||P_{>=q}h||_2<=C A q; sum a geometric series. ||h_{>=L}||_2^2<=A^2/L. Choose L proportional to lambda/A with low-pass <=lambda/2. Chebyshev gives |{|h|>lambda}|<=C A^3/lambda^3. A=0 is trivial.

Elementary multiplier consequence: for measurable B of finite measure, layer-cake with the preceding distribution bound gives int_B |h|^2<=C A^2 |B|^(1/3). For smooth scalar or vector g in homogeneous H1, split |g| into dyadic levels. Then int |h|^2 |g|^2 <= C A^2 sum_j 2^(2j)|{|g|>2^j}|^(1/3). Apply Sobolev to the truncation min((|g|-2^(j-1))_+,2^(j-1)); it is constant 2^(j-1) on |g|>=2^j and its weak gradient is supported in the corresponding disjoint level interval. Summation gives ||h g||_2<=C_* A ||grad g||_2, with a universal finite constant C_*. No assumption of Fourier multiplier Lp boundedness for sharp radial cutoffs.

The exact increment identity ABSORPTION40, integrated by parts, implies
  |Phi_K^hhh| <= rho/2 int G_K ||h delta_r h||_2 ||grad delta_r h||_2 dr <= (C_* A/nu) d_K^h.
In physical variables A^2<=2 rho^(-1) sup_{k>=M} k E_k, so C_* A/nu <= C_* sqrt(2 sup_{k>=M} R_k).
If for some fixed M,s, sup_{t in [s,T), k>=M} R_k(t) <= (1-eta)^2/(2 C_*^2) with eta>0, the existing strict relative gap of ABSORPTION40 follows at every K. With 6.51R/FLUX38 fixed-M slow removal and necessary positive critical dissipation liminf, continuation follows. This is a sufficient small-critical-tail criterion, not proof of the assumed bound or an unconditional theorem. It does not demand monotonic Q or monotonic individual shell energies. The explicit critical obstruction is to bound the signed exponential recharge memory uniformly over high k (or control the weaker integrated positive excess of EXPOSURE41). The finite energy bound alone cannot provide this.

## Numerical action
Existing CHECKPOINT36/37 full TG64 and corrected TG96 fields allow new disjoint shell-energy and unweighted signed cross-cut recharge diagnostics, distinct from previous Gaussian-weighted high-only INCREMENT39. Four states per grid, same family/path, not a time-resolved certificate. Original TG128 job 153241302944 still active when checked. No new evolution needed. Archive replay to evaluate exact instantaneous ledger, critical tail scaling and recharge ratio; periodic means cannot be directly compared with R3 constants. Global R3 OPEN.
