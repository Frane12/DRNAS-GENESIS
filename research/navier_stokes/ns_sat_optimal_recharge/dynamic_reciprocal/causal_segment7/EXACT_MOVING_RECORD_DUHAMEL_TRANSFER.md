# Exact moving-record Duhamel transfer (R³)

Status: **proved necessary identities and transfer lower bound; divergent signed record-deficit remains OPEN**. No reallocation of J_E/A, Q or 3/4 D3.

Let u be a real smooth finite-energy unforced NS solution on an existing interval; L_op=-Delta, F=û, N=-P(u·∇u), lambda=|k|², U=||u||², Z=<Lu,u>, A=||Lu||², M(t)=sup_{s<=t} Z(s), L=log(M/M0), mu_M=L' a.e., c=Z/U, K_rec=UA/M². Exclude trivial zero solution; for positive-U prefixes all divisions below valid. U'=-2nu Z, M nondecreasing and locally AC on smooth prefixes. On active records mu_M>0, Z=M a.e. K_rec is NOT assumed bounded for all solutions. The following implication is a necessary cost under hypothetical bounded K_rec on growing records, a condition already implied by bounded-deficit saturation via the exact record identity.

## 1. Complete signed Duhamel law

F(b,k)=exp(-nu lambda(b-a))F(a,k)+int_a^b exp(-nu lambda(b-s))Nhat(s,k)ds.
Nhat=-i(2pi)^(-3/2)Pi_k int (F(p)·(k-p))F(k-p)dp. All phases/polarizations retained; no independent scalar source. For any admissible scalar time-dependent spectral weight w(t,k) with bounded w and integrable weighted derivative on the smooth prefix, differentiate exp(-2nu lambda(b-s))w(s,k)|F(s,k)|² to get
int w_b|F_b|² - int exp(-2nu lambda(b-a)) w_a|F_a|²
 = int_a^b int exp(-2nu lambda(b-s))[ w_s |F|² + 2 w Re(conj(F)·Nhat)]dk ds.
No discarded initial field, cross term or moving boundary. Divide by U_b for endpoint normalized energy: RHS expressed in rho_s=|F_s|²/U_s has the same positive factor U_s/U_b. Do not equate this weighted identity with unweighted physical energy action. For finite complete partitions sum all w_i and their time derivatives first: sum_i w_i=1, sum_i w_i'=0. Internal transfers with identical density cancel exactly, independent of order or count; if densities differ, the actual jump remains. Smooth masks suffice here. Sharp moving cutoffs require actual traces or BV regularization, not formal deletion.

For instantaneous normalized band F_w=int w rho, T_w=<N,w(L)u>/U, rho=|F|²/U, exact
F_w'=int w_t rho +2 T_w-2nu int w(lambda-c)rho.
The final term includes real viscous filtering and normalizing energy-loss contribution, neither is a new dissipative debit. At fixed monotone w(lambda), D_w=int w(lambda-c)rho=1/2 int int (w(lambda)-w(eta))(lambda-eta)rho_lambda rho_eta >=0. Absolute values are not applied to the signed T_w. 

## 2. A continuous common moving-record transfer instead of individual shell prices

Use R(t)=M(t)/U(t), x=lambda/R, w=x/(1+x), h=x/(1+x)^2, H=int h rho. This multiplier is smooth for U>0, 0<=w<=1 and h<=1/4. R'/R=mu_M+2nu c. Thus the exact common law (on every existing smooth prefix) is
F_w'=2T_w-2nu D_w-(mu_M+2nu c)H,
and for any endpoint t:
2 int_0^t T_w ds = F_w(t)-F_w(0)+2nu int_0^t D_w ds+int_0^t (mu_M+2nu c)H ds.
Every moving-mask term kept, all controls on same history; no reset at records, no assumption of isolated/finite episodes. Since R nondecreasing and D_w>=0, the moved cutoff never creates positive high-band normalized energy by itself.

On active records int x rho=Z/M=1, int x²rho=K_rec. Suppose K_rec<=K* at these record times, K*>=1. The measure x*rho is a probability there. By Jensen for convex y→(1+y)^(-2),
H=int (1+x)^(-2) x rho >= (1+int x²rho)^(-2) >= (1+K*)^(-2).
Off records H>=0; no record condition imposed there. Therefore
 **int_0^t T_w ds >= L(t)/(2(1+K*)²) - 1/2.**
This is a signed continuous lower bound (not the positive variation) for actual full nonlinear spectral transfer through one adaptive smooth multiplier, requiring no positive limiting U, no resetting and no assertion that each individual episode pays positive net excess. It sharpens separate fixed-cutoff crossing arguments by using the exact continuously moving transfer and handles incomplete cycles automatically.

The identity also characterizes the exact price from normalization and moving boundary; cannot count D_w or 2nu cH as new physical viscosity available in original J_E/A. Because <N,u>=0, T_w=-<N,(1+L_op/R)^(-1)u>/U; its flux uses full Leray nonlinearity. It is not the critical weighted production g=GA/A, and no implication of a finite upper bound or a divergent deficit has been proved. A finite kinetic clock int Z, or finite M^-2||N||² clock, is compatible with divergent int T_w; Cauchy yields |T_w|<=||N||/sqrt U sqrt(Var_rho w) and requires time-weight int M²/U, not known bounded. The already constructed scalar saturation examples cannot be upgraded to NS solely by this inequality.

## 3. Necessary heat-window action at a record (independently checked)

At a record b with K_rec(b)<=K*, choose fixed lambda cutoff R_b=theta c_b, 0<theta<1. Z_H>=Z_b-R_b U_b=(1-theta)Z_b, and Cauchy gives ||P_Hu_b||² >= (1-theta)² U_b/K*. Choose h_b=(nu R_b)^(-1)log(2sqrt(K*U0/U_b)/(1-theta)), a=b-h_b if nonnegative. The old heat contribution has norm at most half the lower target. Full Duhamel forces
 int_a^b exp(-nu R_b(b-s))||P_H N(s)|| ds >= (1-theta)sqrt(U_b)/(2sqrt(K*)),
 int_a^b ||P_H N||² ds >= nu theta(1-theta)² Z_b/(2K*),
 int_a^b ||P_H N||²/M² ds >= nu theta(1-theta)²/(2K* Z_b).
Valid even U_b→0; h_b→0 on divergent records since U_b log(U0/U_b) bounded. Same scalar amplitude Duhamel works with real radial projection b_k=Re(e* Nhat) a.e. on |F|>0, derivative of amplitude zero a.e. on zero set; no division at zero. This quantifies actual regeneration in vanishing windows, yet summable geometric lower bound does not force deficit divergence. Overlapping windows must not be added as independent action.

**OPEN:** bound or connect the actual signed T_w and critical residual to original closed energy/viscous accounts strongly enough to derive a divergent margin L-I_rem. The above proves a necessary cumulative real nonlinear transfer and an exact Duhamel compatibility constraint, not global regularity.