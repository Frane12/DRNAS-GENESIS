# NS PHASE-LOCK03-INNER — analytic pressure split and weighted absorption

Research-only independent companion to PHASE-LOCK02 (commit 42cff483ca10f28b67bd223f52f081d65c2f28e6, run 47650938235) and existing adversarial PHASE-LOCK03 PR #223. No change to existing branches, active registry or proof memory. No novelty or universal regularity claim. Fixed candidate point x0=0, hypothetical finite time T, unforced incompressible NS on R3 with viscosity normalized to 1, smooth finite-energy prefix and standard normalized pressure p=R_i R_j(u_i u_j). Use suitable weak continuation and the usual gradient epsilon-regularity theorem for the terminal-point implication. All continuum arguments require independent review.

## 1. Exact uncut balance and outer error
Let tau=T-t, s=-log(tau), y=x/sqrt(tau), U=sqrt(tau)u, P=tau p. Set W=W1+W2, W1=erf(r/2)/r, W2=(2+r^2)^(-1).
With the PHASE-LOCK02 uncut identity (justify cutoff removal for smooth finite-energy prefix), H_s+J+D=F, where H=1/2 int W|U|^2, J=int W|grad U|^2, D=1/2 int W2[1/4+(r^2-6)^2/(4(r^2+2)^2)]|U|^2 and F=int W'(r)(P+|U|^2/2)U_r. Thus D>=1/8 int W2|U|^2.

Choose rho=a*tau^alpha, a>0, 0<alpha<1/8, and R=rho/sqrt(tau). In physical space split the pressure p=p_N+p_F by the tensor u_i u_j restricted to B_(2rho) and its complement before applying R_i R_j. Define F_N by integrating the near pressure plus kinetic term on B_R in y variables. Write F=F_N+e, where e is the outer full flux plus the inner far-pressure flux. The pressure gauge of p_F may be subtracted at x0 in its inner integral: div u=0 makes the radial flux through every centered sphere zero. No derivative of the moving radius is involved because this is a pointwise split of F, not a differentiation of localized H.

M=sup||u||_2, A_delta=int_(T-delta)^T ||grad u||_2^2 dt ->0. For the physical representation F=int W'(|x|/sqrt(tau))(p+|u|^2/2)u_r dx, and ds=dt/tau. W' is bounded by C/r^2. Standard unweighted pressure L^(3/2) and interpolation give
  int_(s_delta)^infty |F_outer| ds <= C a^(-2) M^(3/2) A_delta^(3/4) [delta^(1-8alpha)/(1-8alpha)]^(1/4).
Inside B_rho, |p_F(x)-p_F(0)| <= C |x| rho^(-4) M^2, by the derivative bound on the pressure kernel away from its support. Cauchy-Schwarz yields int_Brho |u|/|x| <= C rho^(1/2) M. Hence
  int_(s_delta)^infty |F_far,inner| ds <= C a^(-7/2) M^3 delta^(1-7alpha/2)/(1-7alpha/2).
Both errors tend to zero. This uses actual momentum pressure, not an arbitrary external energy source.

## 2. Radius-independent near absorption
Let L(s)=||U||_L3(B_(2R))=||u||_L3(B_(2rho)) (scale-critical). Put V=sqrt(W2)U.
We have |W'|<=4 W2: for r<=1 differentiate W1=(1/sqrt(pi)) int_0^1 exp(-r^2 z^2/4) dz; for r>=1 use |W1'|<=1/r^2<=3 W2; also |W2'|/W2<=1/sqrt(2).
Exact identity |grad sqrt(W2)|^2/W2=r^2/(2+r^2)^2<=1/8. Consequently ||V||_2^2<=8D and ||grad V||_2^2<=2J+2D. Unweighted Sobolev interpolation gives ||V||_3^2<=C sqrt(D(J+D)).

The weight w=W2^(3/4) is in A_(3/2): it is comparable to (1+r)^(-3/2). For balls far from the origin relative to their radius the weight is comparable to a constant; for large balls near the origin the averages of w and w^(-2) are bounded by C R^(-3/2) and C R^3 respectively; small balls near the origin have bounded comparable weights. Thus the usual weighted Calderon-Zygmund bound for Riesz transforms applies, with constant independent of R. It yields
  ||sqrt(W2) P_N||_(3/2)
  <= C ||sqrt(W2) 1_B(2R) U tensor U||_(3/2)
  <= C L ||V||_3.
Here P_N=tau p_N by scaling of Riesz transforms. Weighted Holder for the pressure term and Holder for convection now show
  |F_N| <= C L ||V||_3^2 <= C L sqrt(D(J+D)).
C is a fixed finite analytic constant, not an evaluated numerical universal threshold. Reference for the weighted CZ theorem: Coifman-Fefferman; see Theorem 1.10, https://link.springer.com/article/10.1007/s00208-025-03210-w (also gives standard power-weight facts).

## 3. Bad-window criterion and exact obstruction
Use sqrt(D(J+D))<=sqrt(DJ)+D and Young:
  |F_N| <= J/2 + (CL+(CL)^2/2)D.
With x=CL, g(x)=(x+x^2/2-1)_+, get
  H_s + J/2 <= g(x) D + |e|.
In particular x<=sqrt(3)-1 is an absorption threshold. More generally, if int_(s0)^infty g(CL)D ds < infinity, then the balance yields bounded H and finite int J ds. This condition permits arbitrarily large L on windows whose weighted excess is integrable. It is not inferred from finite averages or finite samples.
Indeed J ds = W(|x|/sqrt(tau))/sqrt(tau) |grad u|^2 dx dt, and W(y)>=c/(1+y); on B_r x (T-r^2,T), W/sqrt(tau)>=c/(2r). Thus r^(-1) int_(T-r^2)^T int_Br |grad u|^2 <= C int_(s_r)^infty J ds ->0. With suitable continuation this excludes a singularity at the fixed point by standard gradient epsilon-regularity. Conversely any such singular point requires divergent weighted excess int g(CL)D. No uniform-in-center or global conclusion is claimed.

NEMESIS energy-only countercontrol: take any nonzero smooth compact solenoidal w, let E_w=||w||_2^2/2, G_w=||grad w||_2^2 and k^2=2G_w/E_w. Assigned v(t,x)=a(t)^(-1) w(x/a(t)), a(t)=k sqrt(T-t), has E_v=a E_w, ||grad v||_2^2=G_w/a, and E'_v=-||grad v||_2^2 exactly. Its support eventually lies inside B_(2rho); ||v||_L3(B_(2rho))=||w||_3 is constant, and U(y,s)=k^(-1)w(y/k) gives constant D>0. Multiplying w by a large constant makes CL exceed the threshold (k unchanged), so the bad-window integral diverges. This is an assigned kinematic family, NOT an actual NS solution; it rules out inferring the criterion from global energy and geometry alone, not regularity or the dynamic collapse thesis.

## 4. Audit and next gate
Audit checks exact rational damping/gradient identities and 9537 rational Young/threshold cases; the analytic argument, not the finite grid, supplies the inequalities. No PDE trajectory, native CORE, or independent continuum review is performed. Next: derive int g(CL)D finite for actual NS solutions using signed pressure transfer and depletion, or construct admissible adversarial local solutions to challenge any proposed bound. Evaluate L and D with actual R3 reconstruction; finite-periodic measurements alone cannot certify this infinite tail. GLOBAL_REGULARITY=UNKNOWN.
