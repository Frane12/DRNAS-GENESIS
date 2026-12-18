# CAPTURE04 — exact high-frequency recovery counterexample and corrected diagnostic
2026-12-18. RESEARCH_ONLY; analytic periodic counterexample, not a singularity.
CAPTURE04 run 50271238958 completed 12/12. TG48 nu=.01: Hmax=.1477616036910551, Gmax on H>0=.18238906480743727; random91 N48 nu=.005: Hmax=.06059620381040669, Gmax=.0518290136982699. Observed saturation within the TG family is not an all-data bound.

Use normalized spatial mean on T^3, nu=1/50, N>=2 integer. Initial u=(sin y,0,sin x-cos x sin y+N^(-5/2) sin Ny). This is an exact invariant 2D3C subclass of the full 3D incompressible NS equations: u=(a(t)sin y,0,w(x,y,t)), a=exp(-nu t), w_t+a sin y w_x=nu Delta w, pressure spatially constant. Globally smooth by linear parabolic scalar evolution; the extra x-independent mode evolves independently as exp(-nu N^2 t). The base scalar has x Fourier modes ±1 and remains in those modes. Hence enstrophy and dissipation split orthogonally at all times and P=-a <w_x w_y cos y> is independent of the extra mode.

At t=0 base E=5/8, Z=3/4, P=1/4, D=2nu, Pdot=5/16-nu, Ddot=3nu/2-6nu² (direct integration of scalar equation). Extra E=1/(4N^5), Z=1/(4N^3), D=nu/(2N), Ddot=-nu² N. Thus
H_N=(1/4-2nu-nu/(2N))/(2(3/4+1/(4N^3))²)>0,
G_N=(5/16-5nu/2+6nu²+nu² N)/(2(3/4+1/(4N^3))³) -> +infinity.
E,Z,P,D bounded, even converge; H_N tends to 14/75. No universal uniform bound for pointwise G on H>0 controlled solely by upper bounds for E,Z,D and fixed viscosity. This does not disprove an estimate depending on stronger initial norms or a trajectory-wise time-integrated estimate, nor settle R3.

Exact rational formula evaluated (Python Fraction); N=16,256,4096,65536,1048576 gives G=.3214622524,.4353184926,2.2557629629,31.3828740741,497.4166518519. No DNS at these wavenumbers claimed. The contribution of the extra mode to G is g_N(t)=nu² N exp(-2nu N²t)/(2 Z_N(t)^3). On [0,T], Z_N>=z_* = exp(-2nu T)/4 from the shear component, so integral g_N d tau <=nu/(4 z_*² N) ->0. A large instantaneous G can have negligible integrated positive dose.

Corrected capture: separate W=D/(2Z²)>=0, J=P/(2Z²)=H+W. In energy clock d tau=Z dt,
J_tau=Pdot/(2Z³)-4HJ, W_tau=Ddot/(2Z³)-4HW, H_tau=G-4H². The positive direct viscous recovery +nu²||Delta omega||²/Z³ in G originates in -W_tau; it is absent from the source for J. On H>0, J>0 and -4HJ<=0. This is an exact diagnostic separation, not an a priori bound. Next test J, W, their signed cumulative work and positive H record growth; bound accumulated source or record excess rather than infer universal pointwise G saturation. Existing Galerkin pressure decomposition residual remains unresolved.
