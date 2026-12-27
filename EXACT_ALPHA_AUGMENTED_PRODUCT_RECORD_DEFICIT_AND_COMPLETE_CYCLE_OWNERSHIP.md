# Actual augmented alpha record deficit: exact complete-cycle ownership and weaker cumulative target

**DOKAZANO:** exact all-history ledger relative to critical product record, including arbitrary off-record excursions, no artificial reset, complete pressure/gradient/covariance stock release and refill. A record-only signed deficit is a weaker sufficient target than bounding full accumulated I_b or any total positive variation. **OTVORENO:** deriving that deficit from full NS dynamics without an extra hypothesis. No new physical budget or global regularity claim.

## Original product and alpha identity

Use the same original unforced full R³ Navier–Stokes conventions U=||u||²,Z=||ω||²,Y=P−νA,c=Z/U,k=Y/Z, original finite energy \(U'=-2νZ\), s=log(U0/U), χ=k/(νc). Work on the nonzero smooth history; if reaches zero state, regular continuation trivial. On each compact prefix all quantities locally AC. **Fixed original threshold 1**, ξ=(χ−1)_+/χ on χ>1 and zero otherwise. Let critical physical product \(C_{\rm phys}=UZ\), not covariance C, pressure or storage variable. Then
\[
 (\log U)_s=-1,\quad(\log Z)_s=\chi,\quad
 (\log C_{\rm phys})_s=\chi-1 .
\]
Define running product record \(M_B(s)=\max_{0\le \sigma\le s} C_{\rm phys}(\sigma)\), \(L_B=\log(M_B/C_{\rm phys}(0))\ge0\). Running max of locally AC function locally AC, and a.e.
\(L_{B,s}=1_{\{C_{\rm phys}=M_B\}}(\chi-1)_+\).
Define **exact off-record positive recovery**, not claimed finite:
\[
 O(s)=\int_0^s 1_{\{C_{\rm phys}<M_B\}}(\chi-1)_+\,d\sigma.
\]
Then \(\int_0^s(\chi-1)_+d\sigma=L_B+O\). No finite count of record intervals, no mandatory record exit/return.

Original signed alpha source (prior proved)
\(I_{1,s}=\xi(\chi_s+\chi)\).
With \(G(\chi)=\chi-1-\log\chi\) on χ>1 and zero otherwise (nonnegative C¹), exact chain derivative \(G_s=\xi\chi_s\), hence
\[
 I_1=G(\chi(s))-G(\chi(0))+L_B(s)+O(s).
\]
Here I_1 starts at zero. No need absolute positive variation bound of χ or I_1. This is a fixed-threshold identity; a moving threshold has its additional previously proved motion term, not silently deleted here.

## Existing augmented pressure-X/covariance stock

Use true shifted nonnegative storage \(S=\xi F\), \(F=X+\kappa(z_++X²/2)+1/(2\kappa)\ge0\), κ=1/5, from 0f620eda49673c3d624e0578d93563c9b72cdbf7, with full actual pressure/gradient/covariance and F1 definitions therein. The exact signed augmented source cumulative
\(\mathcal A(s)=I_1(s)+S(s)-S(0)\)
is the integral of actual augmented ledger RHS minus left terms (full signed, no extra dissipation), with all previous pressure-X and C_p/F1 internal transfers canceled before estimate. Therefore
\[
 \boxed{\mathcal A(s)-L_B(s)=G(\chi(s))+S(s)-G(\chi(0))-S(0)+O(s).}
\]
This exactly expresses the true cumulative net of all renewals; observed negative finite-prefix augmented source can be paid by release of initial G,S. It does not imply uniform upper source.

Define weaker exact record-targeted source
\[
 \mathcal A_{\rm rec}=\mathcal A-O
 =L_B+G(\chi(s))+S(s)-G(\chi(0))-S(0).
\]
Subtracting O is deliberate mathematical targeting of record growth, **not claiming off-record recovery is physically paid or finite**. It is an exact known observable of same trajectory, not introducing an independent unknown budget. No pressure or gradient term separately discarded.

Hence sufficient to prove
\[
 \mathcal A_{\rm rec}(s)\le L_B(s)-\Phi(L_B(s))+C(u_0,\nu,T^*)
 \quad\text{for }\Phi(r)\to\infty .
\]
Any arbitrarily slow divergent margin suffices; only need along a putative unbounded record subsequence. Indeed G,S≥0 gives \(\mathcal A_{\rm rec}-L_B\ge -G(\chi(0))-S(0)\), contradiction as L_B→∞. This is weaker than finite \(\mathcal A\), or even \(\mathcal A-L_B\) divergent negative, because O≥0 may itself diverge. No claim margin actually obtained. It is the previous general record-deficit philosophy with exact *critical product* record and actual augmented source, not a second independent criterion proven. If record bounded, \(\|u\|_3\le C \|u\|_2^{1/2}\|\nabla u\|_2^{1/2}=C(UZ)^{1/4}\) on ℝ³ by Sobolev interpolation. Then uniform \(L^\infty_t L^3_x\) and standard Escauriaza–Seregin–Šverák endpoint continuation theorem exclude finite maximal smooth time under its original hypotheses. This use of endpoint theorem requires actual full unforced ℝ³ solution, not periodic numerical analog. No positive lower U required in record criterion itself.

## Exact off-record departure/return and complete-cycle ownership

For a smooth nonzero solution the positive product C_phys differentiable in s on compact history (s′>0). The open set C_phys<M_B is a countable union of disjoint components (a_i,b_i). Record M_B is constant inside each. At interior actual departure a_i where product equals record, derivative from the past cannot be negative (otherwise immediate previous value would exceed current record), while derivative into off-record cannot be positive; hence C_phys,s(a_i)=0, χ(a_i)=1. If departure begins at initial endpoint and product immediately decreases, χ(0)≤1. Thus on every departure,
\[
 G(\chi(a_i))=S(a_i)=0,
\]
because ξ=0, not because pressure or X physically reset. Underlying actual z,X,C_p,F1 continue unchanged. At return b_i<∞, product catches record from below, derivative ≥0, χ(b_i)≥1; G+S(b_i) may be positive (or zero at tangential contact). On complete excursions C_phys(b_i)=C_phys(a_i), so ∫_{J_i}(χ−1)ds=0 and positive product variation O_i equals negative product variation exactly.

Consequently over each complete off-record excursion,
\[
 \Delta\mathcal A=O_i+G(\chi(b_i))+S(b_i),\quad
 \Delta\mathcal A_{\rm rec}=G(\chi(b_i))+S(b_i)\ge0.
\]
This is genuine stock recharge/activation bookkeeping at return to a record, not positive physical energy creation from resetting a diagnostic. In a subsequent record interval up to an actual departure, G+S returns to zero (again ξ mask, physical fields unchanged), and
\[
 \Delta\mathcal A_{\rm rec}=\Delta L_B-(G+S)_{\rm entry}.
\]
Thus any apparently favorable stock release during record progress is exactly offset by previously supplied augmented stock at record entry. A complete actual departure-to-departure cycle has \(\Delta\mathcal A_{\rm rec}=\Delta L_B\) (full signed \(\Delta\mathcal A=\Delta L_B+\Delta O\)), even if many internal pressure/X or covariance renewal cycles occur within it. This rules out inferring a cumulative divergent record deficit solely from complete-cycle stock decline. It does not rule in/out singularity. An incomplete final off-record or record interval retains actual terminal G+S, no assumed return. For countably many excursions use local AC on each compact prefix: signed integrals absolutely summable there and exact all-history identity; no assumption that total number finite or isolated. Accumulation of contact levels causes no reset.

At first hitting times τ_n of true product record L_B=n (when they exist in same history), exact
\[
 \mathcal A_{\rm rec}(\tau_{n+1})-\mathcal A_{\rm rec}(\tau_n)
   =1+[G+S]_{\tau_n}^{\tau_{n+1}}.
\]
Per-level signed deficit 1−ΔA_rec telescopes. A hypothetical divergent record cannot sustain *divergent* positive accumulated deficit from this storage alone (nonnegative G+S). Actual proof must show full signed physical source on these strata admits nonsummable margin, not each level local sign, uniform residence time, or positive variation bound. Finite CORE repeated refill countertests across one fixed preparation are compatible with this exact ledger and do not establish divergent-history behavior.

## Actual source weights per product record

In previous augmented shifted full ledger define
\[
 \gamma_X=1+\kappa(1+\chi+(\log B)_s),\quad
 D_z=\xi[\kappa(2+3\chi)-1]z_+,\quad
 D_-=\xi(1+\kappa X)z_-,\quad D_X=\xi\gamma_X X².
\]
For fixed κ=1/5, D_z=(3/5)ξ(χ−1)z_+≥0 on active; D_-,D_X signed retained. Actual RHS
\[
 R_{\rm aug}=\xi[R_{T,\rm np}-(1+\chi+L_*)X+\kappa 1_{z>0}J_z+
 \kappa X(R_X-\hat p)]+\xi_s F .
\]
All actual F1, covariance C_p and signed pressure source terms already shown in previous archives; in particular ξX[J_p+(R_X−J_p)] combined, no false extra −πX². Exact record-target integral
\[
 \mathcal A_{\rm rec}
 =\int_0^s[R_{\rm aug}-D_z-D_--D_X
 -1_{\{C_{\rm phys}<M_B\}}(\chi-1)_+]\,d\sigma.
\]
This displays precise remaining signed integral, not separate absolute costs. On true growing product records, dL_B=(χ−1)ds, ξ=(χ−1)/χ. Hence actual same-history record-scale responses:
\[
 \int_{\rm record}D_z ds=\frac35\int_0^{L_B}\xi z_+\,dL,\quad
 \int_{\rm record}D_X ds=\int_0^{L_B}\gamma_X X²/\chi\,dL,\quad
 \int_{\rm record}D_- ds=\int_0^{L_B}(1+\kappa X) z_-/\chi\,dL .
\]
Interpret as Stieltjes integrals on actual increasing record (a.e. inverse level, or original time measure; no contribution plateaus). These are actual costs/returns per new record scale, directly relevant to desired nonsummable margin; no proof their sum dominates true R_aug and off-record renewals. Adverse γ_X or negative X retained with sign. No extra storage or new claimed budget.

Only elementary limited off-record sector available from existing energy/enstrophy bound: \(Y\le C_Eν^{-3} Z³\Rightarrow\chi\le C_E UZ/ν^4\). On actual selected region UZ≤R0 and U≥u_*>0, \(\int_{\mathrm{region}}(\chi-1)_+ ds\le C_E R0ν^{-4}\log(U0/u_*)\), using monotone U and fixed selected upper clock. This does not assume all future U bounded below, nor pay general off-record sector with U→0 or unbounded product. Near-threshold integrable envelope already exists; no new general closure. The exact O subtraction avoids needing a separate global off-record positive variation estimate.

**First open condition:** uniform actual signed upper margin of the displayed record-targeted integral, through all original renewals, with no B floor, no future bounded X/χ/pressure, no assumed cancellation of jerk/activation. Existing finite compact-prefix history and actual stock endpoint positivity do not prove this. No new J_E/A, ¾D3; global regularity remains open.
