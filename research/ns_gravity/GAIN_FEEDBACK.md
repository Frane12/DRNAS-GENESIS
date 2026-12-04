# NS-GRAV-18 — signed cross-scale feedback gain

Scope: smooth mean-zero unforced incompressible 3D Navier–Stokes on the 2pi-periodic torus, constant nu>0. Spatial inner products and L2 norms volume-normalized. No altered constitutive law, clipping, or prescribed cyclic dynamics. No scientific novelty claim.

## Exact decomposition

For a fixed spherical Fourier cutoff K, l=P_{<=K}u, h=P_{>K}u, U=||h||_2, E_h=U²/2, S_l=sym grad l. Orthogonal projection and integration by parts give

E_h'=F+G-D,
F=-<h,(l.grad)l>, G=-<h,S_l h>, D=nu||grad h||².

The terms <h,(l.grad)h> and <h,(h.grad)h> vanish by incompressibility and periodicity, as does <h,grad p>. High-high interactions may redistribute energy inside the tail, and affect the future low field, but do not directly create its total energy. Pressure constrains the velocity through the Leray projection and is not an independent energetic input. At U>0 set f=F/U, gamma=G/U², mu=D/U². Then U'=f+(gamma-mu)U. Define signed relative gain g=gamma/mu, not a transfer function in the linear-control sense; mu>=nu K². The additive source can make the high tail grow even when g<1. At U=0 the upper right derivative of U is at most the projected low-low source norm.

## Conditional dyadic small-gain criterion

Define l0=P_{<=K/2}u and l1=l-l0. Since Fourier support of l0 tensor l0 is within |k|<=K,

|f| <= ||P_{>K}P div(l tensor l)||_2 <= 2K (||l||_infty+||l0||_infty)||l1||_2 <= 2K B_K U_{K/2}.

Here P is the Leray projector and B_K=||l||_infty+||l0||_infty; the product maximum frequency is 2K. This follows by writing l tensor l-l0 tensor l0=l tensor l1+l1 tensor l0. On finite [0,T), suppose there exist delta>0 and 0<=r<1/2, and a dyadic K0, such that for every dyadic K>=K0 and all times, gamma<= (1-delta)mu when U>0 and 2 sup_t B_K/(delta nu K)<=r. Scalar comparison (including U=0 by upper right derivative) gives

sup_t U_K(t) <= U_K(0)+r sup_t U_{K/2}(t).

For a_j=2^j sup_t U_{2^j}, b_j=2^j U_{2^j}(0), this yields a_j<=b_j+2r a_{j-1}. Smooth initial data have b in l2, and the low finite-scale base is controlled by energy. Geometric convolution in l2 implies sum_j a_j²<infinity. Dyadic shell comparison then bounds ||grad u||_2 uniformly; standard H1 continuation extends the smooth solution past T. Neither condition has been established unconditionally. This is a sufficient conditional theorem, not a solved Clay problem. It uses strong bounds on the low field and gain; it may overlap existing spectral regularity criteria. No claim of novelty until literature review. Uniformity in Galerkin truncation would suffice to obtain uniform H1 bounds, but numerical cutoffs do not prove this.

## Exact adversarial witness

At K=1, l=(sin y,0,0), h=(-cos(2x+y+z),cos(2x+z)+2cos(2x+y+z),0). Periodic solenoidal, depends on all three coordinates (not claimed a general fully 3D initial family). Low-low source is exactly zero. At nu=1/100, E=7/4, E_h=3/2, F=0, G=1/4, D=7/40, gamma=1/12, mu=7/120, g=10/7, E_h'=3/40. For -u, E,F,D unchanged, G flips sign, E_h'=-17/40. Exact Gaussian-rational Fourier audit verifies identities and both witnesses. No assertion of singularity or full regularity for these data. Pressure has zero direct spectral energy work in both cases.

## Actual local runs

Six local dealiased Fourier-Galerkin RK4 runs: TG N24 dt=.04, N32 dt=.04, N48 dt=.025 to t=6; six tubes N32 dt=.04 to t=4; witness and minuswitness N24 dt=.025 to t=1. Positive viscosity .01 throughout. 504 sampled cutoff balances (K=1,2,4,8); largest residual for port identity, skew advection and pressure work <=4.45e-16. These are numerical consistency checks, not rigorous error bounds. Ratios only evaluated for high energy >1e-12. At K=2,4,8, max g for TG48=.5030953,.3587813,.0972863, for tubes32=.5118810,.1371181,.0106791. At K=4 TG48 high-energy rate is positive at 28/30 eligible sampled times, all g<1. At t=4, F=.0054441,G=.0013001,D=.0041632. Witness g=10/7 at t=0, reversed g=-10/7. Different initial energies (TG and tubes E=.125, witness E=1.75); no cross-family controlled comparison claimed. All six actual runs executed in local Python, not full installed DRNAS. Finite spectral resolution and time only; pointwise maxima and high-cutoff ratios are not converged. No empirical validation.

## Reproduce

python3 research/ns_gravity/audit_gain.py
python3 research/ns_gravity/gain_model.py 32 TG .04 6
python3 drnas.py --file research/ns_gravity/gain_portfolio.json --seconds 180

The CORE portfolio submits symbolic algebra, a rational sign witness, and exact Fourier inputs; it does not certify the conditional PDE theorem. NHC applies only to actual registered claims. The hypothesis of natural global regularity remains open in this investigation.
