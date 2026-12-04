# NS-GRAV-19 — time-integrated closed-loop gain

Smooth unforced mean-zero incompressible Navier–Stokes, 2pi-periodic torus, constant nu>0. Volume-normalized norms. No new constitutive law, imposed amplitude bound or artificial feedback. Continuation of NS-GRAV-18 in the existing CORE research branch.

## Exact pressure feedback
Let l=P_{<=K}u, h=P_{>K}u, U=||h||_2, E_h=U²/2. Define G=-<h,(h.grad)l>, gamma=G/U², F=-<h,(l.grad)l>, f=F/U, mu=nu||grad h||²/U². At U>0, U'=f+(gamma-mu)U. Split p into p_l,p_h using the same orthogonal spectral projectors. Differentiation of the trilinear form gives the pressure part
G'_p=<grad p_h,(h.grad)l>+<h,(grad p_h.grad)l>+<h,(h.grad)grad p_l>.
Equivalently G'_p=2<grad p_h,S_l h>+<h,Hess(p_l)h>. Since <h,grad p_h>=0, the pressure part of gamma' is G'_p/U². This is an exact split of the instantaneous derivative, not a physical separation into independently evolving systems. Pressure contributes no direct high-tail energy work but alters subsequent inter-scale feedback.

Untruncated exact Gaussian-rational Fourier audit at K=1, nu=1/100:
- Three-mode witness of NS-GRAV-18: E=7/4, U²=3, G=1/4, convection G'=-7/8, pressure G'=29/45, viscosity G'=-3/100, total G'=-469/1800. Pressure gamma'=29/135.
- Four-mode field of NS-GRAV-15: E=15/2, U²=13, G=-2, convection G'=3/2, pressure G'=-4/3, viscosity G'=3/25, total G'=43/150. Pressure gamma'=-4/39.
Both sign reversals -u preserve their own pressure contribution and reverse cubic G and its viscous derivative. Four exact checks passed. The two different fields do not have the same spectrum/energy. Pressure has no universal stabilizing sign, even if it may help in individual trajectories.

## Integrated small-gain theorem (conditional)
For K dyadic, choose a locally time-integrable a_K<=mu-gamma wherever U_K>0. One can use the finite-mode bound a_K=nu K²-||S_l||_infty if exact coefficients are not locally integrable at zeros. Set b_K=||P_{>K}P div(l tensor l)||_2/U_{K/2} if U_{K/2}>0, and zero otherwise (Fourier support implies the source vanishes). P is Leray projection. By Cauchy–Schwarz, and the upper right derivative at U_K=0, U_K'<=-a_K U_K+b_K U_{K/2} a.e. For locally integrable coefficients, define
M_K(t,s)=exp(-integral_s^t a_K), C_K(T)=sup_(0<=t<T) M_K(t,0),
r_K(T)=sup_(0<=t<T) integral_0^t M_K(t,s)b_K(s)ds.
Variation of constants gives sup_t U_K<=C_K U_K(0)+r_K sup_t U_{K/2}. This allows temporary positive net feedback. Suppose for each finite T, uniform C_K<=C<infinity and uniform r_K<=r<1/2 for all sufficiently large dyadic K. Define A_j=2^j sup_t U_(2^j), B_j=2^j U_(2^j)(0). Then A_j<=C B_j+2r A_(j-1). The finite base is bounded by energy; B belongs to l2 for H1 initial data by dyadic summation. Discrete geometric convolution gives A in l2 and uniform H1 control (sum of dyadic shell energies weighted by squared wave number). Standard H1 continuation extends smooth solutions beyond T. This is a sufficient conditional theorem, not a derivation of the required uniform bounds. Exact coefficients depend on the solution. Neither finite-grid observations nor stability of any finite-dimensional control prove those bounds for the PDE.

## Actual reanalysis of NS-GRAV-18
Six existing trajectories, not new DNS. 18 port time series, 362 eligible snapshots counted across series, not independent observations. K=2,4,8, each uses first contiguous block of E_high and previous-tail energy >1e-12, including its initial sample. Linear interpolation of sampled a=mu-gamma, b=source_norm/U_(K/2), signed feed; exact scalar constant-midpoint substep updates with 16 and 64 subdivisions. Maximum change of reported gain metrics <4.33e-6; max amplitude reconstruction discrepancy .003098. This tests interpolation/quadrature only, not actual between-snapshot dynamics or continuum error. The criterion on the whole [0,T) is NOT certified by these shorter windows.

case | N | r_K2 | r_K4 | r_K8
TG |24|.665877|.987630|.308784
TG |32|.664609|.936049|.429492
TG |48|.664758|.945884|.389887
tubes |32|.624941|.493659|.236173
witness |24|0|.112810|.245605
minuswitness |24|0|.198030|.266465

Witness K2 window [0,1] has max sampled/interpolated transient propagator ~1.003052 and final propagator .920386. This shows why a strict pointwise negative net gain is unnecessarily restrictive on finite windows. TG K8 results vary with resolution; no uniform cutoff estimate. Data sampled at .2 intervals; phase and pressure effects are not proven to be the cause of subsequent net attenuation.

## Exact linear control
A=[[-1,4],[0,-1]], x(0)=(1,1): derivative of squared Euclidean norm is +4 initially, yet P=[[1/2,1],[1,9/2]] is positive definite and A^T P+P A=-I. Hence exponential stability and transient growth coexist. This is a control theory regression, not a fluid model.

## Reproduce
python research/ns_gravity/pressure_gain.py
python research/ns_gravity/gain_model.py 24 witness .025 1
python research/ns_gravity/cumulative_gain.py research/ns_gravity/witness_24.json
python drnas.py --file research/ns_gravity/cumulative_gain_portfolio.json --seconds 180

Local exact and numerical references ran outside full CORE; NHC claims only for registered scoped inputs, not this PDE theorem. Prior NS-GRAV-18 CI completed successfully; new run pending verification. No novelty claim. Next: derive uniform bounds on the actual time-dependent gain using geometry/pressure/phase, challenge with shrinking scales, and obtain verified continuous-time bounds rather than relying on sampled diagnostics.
