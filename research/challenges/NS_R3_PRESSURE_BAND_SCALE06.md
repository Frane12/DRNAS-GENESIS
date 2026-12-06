# PRESSURE-BAND-SCALE06 — critical-radius persistence versus subcritical depletion

Inactive analytic pre-admission adapter for #153; stacked on #286 exact 3dcaaf8f864efc37edc20e889dcd2d2b67d40f42 (dedicated 47599308014 and common 47599307998 success). Inherits actual local-solution construction #285 f51f3d2bdf7b766c5677d82e72427f18653af946, both runs successful. Neither parent has an independent continuum review; statements using them are conditional on that review. Classical unforced incompressible NS on R3, nu>0, smooth compact solenoidal data. No new native experiment, PDE simulation, active registry, schedule, main or proof-memory edit. No novelty or universal regularity claim.

## 1. Complete radial kernel bounds (analytic derivation)

Use #286 potential split N_R=chi(r/R)/(4pi r), N_F=N-N_R, where chi=1 inside R, 0 outside 2R, and h=1-chi=35q^4-84q^5+70q^6-20q^7 for q=r/R-1 in [0,1]. h'=140q^3(1-q)^3, h''=420q^2(1-q)^2(1-2q), h'''=840q(1-q)[(1-2q)^2-q(1-q)] (derivatives in q). Consequently 0<=h<=1 and derivative bounds M1=35/16,M2=105/4,M3=210 hold analytically on the whole interval. The first three derivatives match zero at endpoints. For a radial f, write alpha=f'''-3f''/r+3f'/r², beta=f''/r-f'/r². D³f[A,B]=alpha(e.A)(e.B)e+beta[(e.A)B+(e.B)A+(A.B)e], where e=x/r. Its bilinear operator norm is at most |alpha|+3|beta|. For f=N_F the exact radial expressions on the annulus are
    4pi r⁴ alpha = (r/R)^3 h'''-6(r/R)^2 h''+15(r/R)h'-15h,
    4pi r⁴ beta = (r/R)^2 h''-3(r/R)h'+3h.
For f=N_R replace h by 1-h. Outside the transition the expressions reduce to the Newton kernel or zero; no cutoff derivatives omitted. Integrating the far kernel norm over all R3 gives at most C_F/R, C_F=(3/2)M3+9M2+24M1+24=2511/4: integrate r M3/R³, 9 M2/R², 24 M1/(Rr) on [R,2R], using log 2<=1, and 24/r² on [R,infinity). Hence for any bounded smooth velocity
    ||grad p_F||inf <= C_F ||u||inf² / R.
The near kernel is bounded by C_N/(4pi r⁴) on 0<r<=2R, C_N=8M3+36M2+48M1+24=2754. These are deliberately conservative explicit constants, not optimal. The distributional singularity at zero is handled by #286's exact solenoidal increment formula, not by treating D³N_R as an ordinary L1 kernel.

## 2. Two distinct radius regimes on actual local pulses

Use the exact notation and family of #285: in rescaled variables U_s on [0,tau], common BUC² bound, U_s->V uniformly with its first two derivatives, all sets {|U_s|>L} contained in one fixed ball for large s, physical u_s(x,t)=s U_s(sx,s²t), I_s=[0,tau/s²], L_s=sL, E(u_s(0))=E_* exactly, int_I_s G=O(1/s), full net signed band work tends to K>0. Let M,B1,B2 be common sup bounds of U_s, its first and second spatial derivative operator norms, and H= sup_{s,t} ||j_L(U_s)||1 finite by the bounded support and speed. No uniformity of rescaled total energy is assumed; it grows like s.

At any rescaled radius rho>0 the complete far contribution satisfies
    |int_0^tau W_L[p_F] dt| <= tau H C_F M²/rho.
By the exact #286 parity identity, |O|<=2 B1 r and |Q|<=B2 r². Integrating C_N/(4pi r⁴) with the 1/2 parity prefactor gives
    ||grad p_N||inf <= 2 C_N B1 B2 rho²,
    |int_0^tau W_L[p_N] dt| <= 2 tau H C_N B1 B2 rho².
The same second bound holds for the absolute bilinear integrand with its kernel (not a signed cancellation estimate). All constants independent of s. These inequalities exploit the uniform rescaled bounded solution, not just ordinary energy.

Physical radius R_s=rho_s/s corresponds to rescaled rho_s. The pressure-band time integrals are exactly invariant under the NS rescaling (j scales s², pressure gradient s³, dxdt s^-5). For the parity double integral the factors j,O,Q,K,dx,dz,dt scale s²,s,s,s^4,s^-3,s^-3,s^-2, also invariant. Thus:
(A) Pick fixed rho>0 large enough that tau H C_F M²/rho <= K/4. Since the full net tends to K and subtracting the far work changes it by at most K/4, for sufficiently large s,
    int_I_s (W_Ls[p_N at R_s=rho/s] - nu Dband_Ls) dt >= K/2.
In particular, the signed near pressure work alone is >=K/2, even though energy loss tends to zero and the neighborhood radius tends to zero. The radius is of the order of the critical length nu/L_s (ratio rho L/nu fixed), not the larger energy-based radius of #286. The nonnegative absolute increment majorant cannot vanish on this family. This refutes uniform depletion over all fixed-energy data even at some fixed multiple of the critical radius. It does NOT prove persistence at every prescribed multiple or at the specific radius nu/L_s.
(B) If s R_s=rho_s->0, the near pressure work (and absolute kernel-integrand majorant) tends to zero at rate O(rho_s²); the full pressure still contains the far term and no net depletion follows. These are two regimes on different initial data, not a threshold for a single hypothetical singular trajectory. No lower bound on K or numerical rho is claimed.

The actual physical PDE is unchanged, with all pressure terms present. No residual reset or ignored harmonics. The result is a consequence of #285/#286 with independent analytic review still pending. It cannot refute a first-hitting-time or data-dependent bound on one fixed trajectory: the bands in #285 are populated initially. In a hypothetical singular trajectory the uniform rescaled BUC² bounds used here are themselves a serious constraint and cannot be assumed. The still-open obligation is to control the signed band work at the first crossings of ONE solution, including full rescaled pressure and time history. The external Alpoge–Buckmaster repo ad53419de079eb8f95f60313473374624a348546 lean/NOTICE rechecked 2026-12-06: no provided certificate; CLAIMED/PENDING, no claim of reproduced profiles or cylinders.

## 3. Admission and reproducibility

Typed inactive obligation R3-PRESSURE-BAND-SCALE06-CRITICAL-RADIUS-PULSE, domain R3_UNFORCED_NU_POSITIVE, dependencies exact #285/#286 heads above, scope local-solution obstruction only. Arithmetic replay locally executed: 1025 rational transition fixtures, 56 scaling fixtures, three negative controls (omitted cutoff derivatives, falsely shrinking rescaled radius, omitted level scaling). Separate SymPy differentiation of alpha,beta and cutoff third derivative passed. Local script SHA256 293f6f4c2a1c0807e23b11c3d35121daa21e280cedb40a214c520af6e554386f. CI pre-admission only; finite arithmetic does not establish a continuum theorem. Native_CORE NOT_RUN; analytic_review PENDING; universal_regularity UNKNOWN. Reviewed integration of prerequisites, actual native CORE admission without fallback and independent NHC source/model/certificate replay required before active registration.
