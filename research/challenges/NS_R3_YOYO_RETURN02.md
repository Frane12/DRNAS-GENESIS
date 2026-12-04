# NS R3 YOYO-RETURN02 — directional depletion and weighted energy clock

Stacked inactive draft on #214, pinned dffbfad24b0a83b6ff53f7bac937c3293c5052c4, related #212 and #213. Unforced incompressible NS on R3, fixed nu>0, smooth divergence-free H^s data (s>=7 suffices for the arguments below). All inequalities are on the smooth existence interval. Standard vorticity geometry and sharp Sobolev inequality are used; no claim of novelty or optimality of the constants in the wider literature.

## 1. Exact directional energy decomposition

Let omega=curl u, m=|omega|, xi=omega/m on {m>0}, S=sym grad u. On {m>0},
    (partial_t+u.grad-nu Delta)m=m(sigma-nu |grad xi|^2), sigma=xi^T S xi.
This follows from xi.grad xi=0 in the componentwise sense xi dot partial_i xi=0 and xi dot Delta xi=-|grad xi|^2. Define V=[sigma-nu |grad xi|^2]_+ on {m>0} and V=0 elsewhere. Write Y=||omega||2^2, U=||u||2^2. At zeros the integrated decomposition remains valid a.e. by the Sobolev chain rule and vanishing weak gradients a.e. on level sets. Hence
    Y'/2+nu||grad m||2^2 = int_(m>0) m^2(sigma-nu |grad xi|^2)
      <= int V m^2,
    U'=-2nu Y.
No pressure term is omitted: it cancels in the curl equation and affects the actual velocity and S.

## 2. Critical tail criterion and explicit coefficient

Use the sharp R3 Sobolev inequality ||f||6^2<=C_S||grad f||2^2 with C_S=(1/3)(4/pi^2)^(2/3). Reference: G. Talenti, Best Constant in Sobolev Inequality, Ann. Mat. Pura Appl. 110 (1976), 353–372; https://math.jhu.edu/~js/Math646/talenti.sobolev.pdf. See also directional geometric regularity background https://doi.org/10.1038/s41598-021-87774-y (not a proof of this particular cutoff calculation).

For any nonnegative measurable time cutoff h such that ||(V-h)_+||_(3/2)<=nu/C_S, Holder and Sobolev give Y'<=2hY. Finiteness of int_0^T h on a finite maximal smooth interval implies bounded Y and standard H1 continuation, contradicting maximality. This is a sufficient criterion, not automatic. It does not require pointwise negative stretching.

For h>0 and v>=0, the elementary inequality
    (v-h)_+^(3/2) <= (3 sqrt(3)/16) h^(-1/2) v^2
is sharp at v=4h. Squaring for v>=h gives polynomial certificate
    27 t^4-256(t-1)^3=(t-4)^2(27t^2-40t+16)>=0, t=v/h.
Consequently if R=||V||2^2, h=R^2/(16 pi^4 nu^3) suffices (R=0 handled by h=0), since C_S^3=16/(27 pi^4). In particular
    Y' <= R^2 Y/(8 pi^4 nu^3).
For any unit xi, trace-free symmetric S satisfies (xi^T S xi)^2 <= (2/3)|S|_F^2; rotate xi to the third axis and use the exact square decomposition in the companion replay. Incompressibility and integration by parts on R3 give ||S||2^2=Y/2. Thus R<=Y/3. Put rho=3R/Y if Y>0 and rho=0 otherwise. Then 0<=rho<=1 and
    Y' <= rho^2 Y^3/(72 pi^4 nu^3).
For nonzero data, on intervals with Y>0,
    1/Y(t) >= 1/Y(0) - (1/(144 pi^4 nu^4)) int_0^t rho^2 (-U') ds.
If Y reaches zero the finite-energy solution is zero thereafter by uniqueness. A sufficient continuation criterion is that the weighted cumulative energy loss on the entire finite maximal prefix be strictly less than 144 pi^4 nu^4/Y(0), with a uniform positive margin. In particular U(0)Y(0)<144 pi^4 nu^4 gives all-time bounded enstrophy and global smooth existence. Numerically the constant is about 14026.909, versus 768 in #213 with the same U,Y normalization. This is an improvement over that particular DRNAS bound, NOT a claim of best known results or proof of arbitrary-data regularity. A rational outward variant C_S<=1/5 (pi>3) yields Y'<=3Y^3/(16000nu^3) and U0Y0<(32000/3)nu^4. The sharper route is to use the actual cutoff h or actual rho instead of the worst-case rho=1.

## 3. Exact spatial obstruction: positive directional excess on an entire core

Use the reversed c=2 Gaussian reference field w of #212:
    w=exp(-|X|^2/2) P(X),
    P=-(x(1-z^2)-2y, y(1-z^2)+2x, z(x^2+y^2-2)).
Set J=grad P-P X^T, S_p=sym J, W=curl w divided by the Gaussian, Q=W.W, N=W^T S_p W, H=sum_i(Q|partial_i W|^2-(W.partial_i W)^2).
Then
    sigma=exp(-|X|^2/2) N/Q,
    |grad xi|^2=H/Q^2
on Q>0. Q(0)=16,N(0)=32,H(0)=0. The polynomial coefficient sum bound on cube |x_i|<=1/8 gives Q>0,
    sigma >= 401874964575/227188056064 >= 7/4,
    |grad xi|^2 <= 3868926334446112/16840478960098641 <= 1/4.
In the first inequality exp(-|X|^2/2)>=1-3(1/8)^2/2 is used. Therefore V>=3/2 throughout this reference cube when the reference viscosity mu<=1. These are exact initial-field bounds, not point samples or a computed time evolution. In particular direction damping does not universally dominate stretching pointwise.

For fixed physical nu>0 take u_b(0,x)=b^(3/2) w(bx), b>=1. The energy U stays fixed at t=0 while Y_b=b^2 Y_ref. The rescaled evolution uses mu=nu b^(-1/2) and tau=b^(5/2)t as in #212. On the physical cube of volume 1/(64 b^3) we have V_b>= (3/2)b^(5/2) initially for sufficiently large b. If h<= (3/4)b^(5/2), then ||(V_b-h)_+||_(3/2)>=(3/64)b^(1/2). Hence the critical-tail cutoff cannot be bounded at t=0 by an energy-only constant or a fixed multiple of Y, uniformly over this family. This does not invalidate the sufficient condition or a full-datum/time-dependent estimate.

The uniform local H^s Euler/NS existence and continuity argument in #212 also gives a common reference time tau0>0 for mu in [0,min(1,nu)] on which Q-equivalent vorticity magnitude stays bounded away from zero on the fixed cube and V_ref>=1 there, by continuity in C^2 and the initial margin. This uses full projected NS dynamics (or Euler when mu=0), no truncated pressure. H^s bounds imply uniform time continuity in H^(s-2), which embeds in C^2 for s>=7. For b sufficiently large the physical cutoff then must exceed b^(5/2)/2 throughout the interval [0,tau0 b^(-5/2)] whenever its critical norm is <=nu/C_S, because otherwise the norm is >=b^(1/2)/32. It follows that its time integral is >=tau0/2 while int Y_b dt <= M^2 tau0 b^(-1/2) ->0. No uniform vanishing modulus in accumulated enstrophy alone can bound this sufficient cutoff's integral for all such different initial data at fixed U0 and nu. The short-time constant is an analytic existence constant, not a numerically certified margin. This is not a sequence of cycles in one solution or a singularity counterexample.

## 4. Replay and next obligation

Actual local Python/SymPy replay executed: 36 rational tail fixtures, 8 exact concentration fixtures, polynomial and coefficient identities, and rational cube enclosure; all passed. Source SHA256 699e3b1fb85f03b8c6c8ab8530ec2268f1b976a186673b7ee51b9110ba6be28f. Source replay is arithmetic evidence only, not a proof checker or independent verification of the full PDE argument. trajectory=NOT_COMPUTED; native_new_decision=NOT_RUN; analytic_review=PENDING; universal_regularity=UNKNOWN.

Next: bound the actual cumulative directional excess for the SAME large-data solution, preferably the critical tail cutoff or the weighted energy loss, using nonlocal velocity/strain geometry and correlations across certified time slabs. No inference of arbitrary-data regularity from the small-data condition or the fixed-energy family. No scheduler, registry, main or certificate changes; require compatible reviewed integration and existing native CORE gate before activation.
