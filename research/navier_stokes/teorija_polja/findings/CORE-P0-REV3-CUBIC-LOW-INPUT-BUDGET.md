# P0 REV3 — cumulative low-input budget, remaining high-high/high-output source
16 Dec 2026. Additive continuation of actual main 77edb77452426f80ccd4a655715320dc7db27d90 and 034a8f6464b982157bded50d405ddabdbd7bdcca. This is a new derivation relative to those two notes, not a claim of bibliographic novelty. No new DNS or proof of global regularity.

## Exact decomposition and low-input estimate on R3
Smooth decaying unforced solenoidal R3 prefix, sufficient derivatives and integrability, nu>0. Retain the cubic P0 notation E=||u||2²/2, Y=||grad u||2², Z=||Delta u||2², S=sym grad u, r=sqrt(|S|²+k_n²), F=r-k_n, G=F S/r, T=int F², A=int |grad F|², B=Z/2, chi=A/B, D_n=(n+1)²Y_n², q=T²/D_n, D_vis=V+A(1-chi²)>=0. As in 77edb774, thresholds freeze on each first-hit interval I_n, Y<=2Y_n (no lower bound over full I_n), q<=1/(n+1)², E'=-nu Y.

At fixed input cutoff Lambda>0 let a=P_{|xi|<Lambda}u, b=u-a, both divergence-free. Write N=N_mix+N_hh, where N_mix=-P_Leray[(a.grad)u+(b.grad)a] and N_hh=-P_Leray[(b.grad)b]. This partitions all interactions without double counting. For any vector tangent H let U(H)=2 int G:sym grad H. For smooth solenoidal v,w write -P_Leray(v.grad w)=-v.grad w-grad p_vw, with Delta p_vw=-sum_ij partial_i v_j partial_j w_i. Plancherel gives ||Hess p_vw||2=||Delta p_vw||2 <= || |grad v| |grad w| ||2 (Frobenius norms); no pressure-sign assumption.

For v=a,w=u the transport contribution to U cancels exactly: 2 G:(a.grad S)=a.grad(F²), whose integral is zero. The remaining product derivative and Hessian terms each have L2 norm at most ||grad a||inf sqrt(Y), giving
  |U(-P_Leray(a.grad u))| <= 4 ||G||2 ||grad a||inf sqrt(Y).
For v=b,w=a the differentiated transport term has norm at most ||b||2 ||grad² a||inf; the derivative product and pressure terms are each bounded by ||grad a||inf sqrt(Y), since ||grad b||2<=sqrt(Y). Thus
  |U(N_mix)| <= 2 ||G||2 [4 ||grad a||inf sqrt(Y)+||b||2 ||grad² a||inf].
Here ||G||2<=||S||2=sqrt(Y/2), and ||b||2<=sqrt(Y)/Lambda. With unitary Fourier transform, Cauchy-Schwarz on the frequency ball gives ||grad^j a||inf<=sqrt(E) Lambda^(j+3/2)/(pi sqrt(2j+3)) for j=1,2, using the full derivative tensor Frobenius norm. Consequently
  |U(N_mix)| <= C sqrt(E) Y Lambda^(5/2),
  C=(sqrt(2)/pi)(4/sqrt(5)+1/sqrt(7)).
Take Lambda_n=Lambda0 (n+1)^(4/5), frozen on I_n. Then, on the full I_n, |q U(N_mix)|<= C Lambda0^(5/2) sqrt(E) Y. Integrate with E'=-nu Y on disjoint completed records:
  sum int_In |q U(N_mix)| dt <= (2 C Lambda0^(5/2)/(3nu)) (E0^(3/2)-E(t_N)^(3/2)).
No monotonicity of Y, Z, T, volume, or sign of pressure. No sharp Fourier cutoff Lp multiplier estimate used. Lambda_n is an input cutoff distinct from the output cutoff M_n in 77edb774; it grows only polynomially in record number, and is not a bound for all subcritical input scales.

## Exact further reduction of the open source
Split N_hh by output cutoff M_n=M0 (Y_n/Y0)^(1/5)(n+1)^(3/5), as in 77edb774. Since ||b tensor b||1=||b||2²<=2E, the same low-output Fourier estimate applies to N_hh alone:
  sum int_In |q U(P_<M_n N_hh)| dt <= 3 c0 M0^5 E0²/(10 pi² beta nu Y0).
The signed source is exactly L=q U(N_mix)+q U(P_<M_n N_hh)+L_hhh, where
  L_hhh=q [ -2 <P_>=M_n P_Leray div G, P_>=M_n N_hh> -2nu D_vis ].
The previous cubic record ledger implies that at hypothetical finite first H1 breakdown the partial sums of int L_hhh must diverge to +infinity; the other two pieces have uniform absolute cumulative bounds. A uniform upper bound for these signed high-high/high-output sums on any unbounded sequence of completed-record counts suffices for continuation. It is not proved here. The full viscosity credit is kept only in the remainder; it is not spent twice. This is a reduction of the remaining interactions, not a claim of scale locality, energy-flux positivity, or a pointwise cap on nonlinear work. Pressure is kept in every projected interaction. No derivative of the frozen filters and no extra reset term; original W reset accounting unchanged.

Units with physical R3 integrals: [E]=L^5/t², [Y]=L³/t², [Lambda]=[M]=L^-1, [sqrt(E) Y Lambda^(5/2)]=L³/t³, [q]=1, [integrated L]=L³/t². Consistent with prior cubic ledger.

## Operational ledger
Start and prewrite main 77edb774, no push-triggered runs for that commit. Fresh targeted run/job/artifact lists: 49648202110/49648784770/49649696068/49654108754/49660793690 14/10/17/12/1 successes, RECORD-BLOCK49 49777187164 and RECORD-WINDOW 49777255129 4/4 each, NEMESIS 49815176375 1/1. IDs unchanged against preceding ledger, no new relevant result in scoped lists. No log/ZIP replay, no new DNS, no new dispatch, no grid/dt or native interval certificate. Previous measured dual projection error still required on actual Galerkin paths. No full Actions discovery claimed. Next: isolate L_hhh on existing accepted-step record histories with the two absolute budgets and signed diffusion, before proposing any new evolution; target the high-high/high-output nonlinear pairing or a counterexample to its proposed cap. Global R3 OPEN.
