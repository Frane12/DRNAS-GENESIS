# CORE — local stall and restart from the bare Navier–Stokes equations
16 Dec 2026. Additive continuation of material replay ee087872 and lifetime occupation note 8d3056dc, actual inspected prewrite main 48562b53908a5b81814596feccc85a10ee39c95e. This is a local signed derivative and exact adverse control, not a new energy criterion or proof of regularity. Existing VORTEX-DECAY02 acceleration identity retained; new application is the actual loss/stretch ratio at a stall, with opposite exact crossing signs.

## 1. Exact signed ratio and acceleration
Smooth unforced incompressible NS, D_t=partial_t+u.grad, A=grad u with A_ij=partial_j u_i, S=sym A, H=Hess p, omega=curl u, w=|omega|>0, xi=omega/w. Put alpha=xi.S xi, d=-nu xi.Delta omega/w, gamma=alpha-d. D_t w=w gamma. On alpha>0 put r=d/alpha. No assumption d>=0 off a spatial maximum.
    D_t r=((1-r) D_t alpha-D_t gamma)/alpha.
Write eta=D_t xi=(I-xi tensor xi)(A xi+nu Delta omega/w). Since skew A annihilates xi, D_t A=-A²-H+nu Delta A gives
    D_t alpha=2 eta.S xi-|S xi|²-xi.H xi+nu xi.Delta S xi.
Direct differentiation gives
    D_t d=-nu[eta.Delta omega+xi.D_t Delta omega]/w-d gamma,
    D_t Delta omega=Delta(A omega+nu Delta omega)-(Delta u.grad)omega
                      -2 sum_ij (partial_i u_j) partial_ij omega.
All pressure effects retained through H and full u. Equivalently use the existing second material derivative cancellation:
    D_t² omega=-H omega+nu V,
    V=(Delta A)omega+A Delta omega+Delta(A omega)+nu Delta² omega
             -(Delta u.grad)omega-2 sum_ij (partial_i u_j) partial_ij omega.
Then
    Q_acc=D_t² w/w=|eta|²-xi.H xi+nu xi.V/w,
    D_t gamma=Q_acc-gamma².
At r=1, gamma=0, so exactly D_t r=-Q_acc/alpha. A strict positive derivative of r is a growth-to-decay crossing; a strict negative one is a decay-to-growth crossing. If zero, higher derivatives/history matter. Neither alpha,d nor their ratio are assumed monotone. With intrinsic time ds=w dt, g=gamma/w, one also has dg/ds=Q_acc/w²-2g². This clock separates the dimensionless pressure, turning, viscosity and nonlinear rate, but does not bound them. Units alpha,d,gamma t^-1; Q_acc t^-2; r,g,s dimensionless.

## 2. Executed exact controls with both crossing signs
On 2pi T3 use real odd solenoidal trigonometric-polynomial initial data u=sum_j v_j sin(k_j.x) with k_j.v_j=0. Oddness is preserved by smooth uniqueness under central inversion, so origin is a stationary material particle. All nonlinear derivatives computed by finite exact Fourier convolution with Leray projection, using uhat(k)=i b_k, b_k=-v_j/2 at +k_j and b_-k=-b_k. For B_k(b,c)=sum_(p+q=k)(b_p.q) P_k c_q,
    b'=B(b,b)-nu |k|² b,
    b''=B(b',b)+B(b,b')-nu |k|² b'.
No Galerkin cutoff. Evaluate omega, omega', omega'' at x=0 by -sum k cross b and its derivatives. Choose positive nu=-omega.omega'_nonlinear/(omega.omega'_unit_viscosity) so that omega.omega'=0; then alpha=d>0. At this stall Q_acc=(|omega'|²+omega.omega'')/|omega|².

Control A (growth-to-decay): (k,v) rows
    (0,0,1):(1,0,0); (1,0,0):(0,1,0); (-1,1,0):(0,0,1).
nu=4/9, omega=(1,2,1), omega'=(1/9,-1/3,5/9), omega''=(-98,-262,-254)/81.
alpha=d=2/3, Q_acc=-841/486, r'=841/324>0.
Control B (decay-to-growth): rows
    (1,1,1):(1,-2,1); (0,-2,0):(-2,0,-4);
    (2,1,-1):(-1,0,-2); (2,-1,-2):(4,4,2).
nu=5/31, omega=(15,-7,6), omega'=(1724,2622,-1251)/31.
alpha=d=75/62, omega.omega'=0 exactly,
Q_acc=214527235967/10369502325>0, r'=-429054471934/25087505625<0.
The support counts (u,u',u'') are respectively (6,18,42) and (8,28,100). Local SymPy rational convolution actually executed and obtained these exact fractions. Control B first found by a seeded numeric search then verified with rational arithmetic; not a statistical claim. At the stationary particle the actual smooth NS solution initially has a strict local minimum of w and increases immediately afterwards; A has a strict local maximum. Only local time derivatives, no time evolution or interval certificate. The examples can share any prescribed nu0>0 by multiplying each initial velocity by c=nu0/nu_case and replacing time by c t; alpha scales by c, Q_acc by c², r' by c. Neither particle is asserted to be a global spatial maximum (nor an R3 finite-energy example). The result rules out a universal local restoring crossing sign for all vortices, not a sign restricted to late true spatial-maximum records, and not global regularity.

## 3. What to do next
Use the actual same-particle archives DECAY02 and RECHARGE08, measure gamma, Q_acc and the separate pressure-Hessian, turning and full viscous terms. Compare signed integrals rather than a universal sign at the first balance. Need a uniform bound along a single actual trajectory or the stopped-diffusion occupation criterion including handoffs. No new DNS, no new artifact/run metadata check beyond actual main and recent commits this derivation cycle; no claim of N/dt convergence. Global R3 OPEN.
