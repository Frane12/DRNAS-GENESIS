# NS R3 Z-COLLAPSE04 — escape-window axial sparseness obstruction

Research-only analytic adapter following #272–274. Domain classical incompressible unforced NS on R3, nu>0, smooth finite-energy prefix. For the continuation/escape argument use the vorticity analyticity restart theorem on every restart slice; in particular this is available for smooth solutions with bounded and integrable vorticity at restart (e.g. sufficiently decaying initial vorticity preserved on compact smooth prefixes). Do not silently extend an L1-dependent statement to arbitrary finite-energy data. No claim of novelty or global regularity, no physical minimum length, fixed vortex axis, or assumptions of eventual self-similarity.

## 1. Imported theorem, conservative constants

Grujic, Nonlinearity 26 (2013), 289–296, DOI 10.1088/0951-7715/26/1/289, arXiv:1111.0217v5, Theorems 2.1, 3.2 and 4.2, proof of 4.1 (harmonic measure). A modern statement of the analyticity premise with omega in L-infinity intersect L1 is Theorem 2.1, Grujic–Xu, J. Math. Fluid Mech. (2024), DOI 10.1007/s00021-024-00888-x. Set f=0, restore viscosity by v=u/nu, tau=nu*t. Choose a universal d>=2 large enough that on restart t with L=||omega(t)||_infinity>0, the unique continuation has analytic complex vorticity norm <=d L and tube radius >=sqrt(nu*(s-t))/d for 0<s-t<=1/(d^2 L). No numerical value for d is claimed. Use the actual Euclidean vector complex norm (if needed absorb a fixed norm-equivalence factor into d). This imported analytic estimate and uniqueness/continuation are assumptions for the adapter, not proved by its arithmetic tests.

Suppose T is a finite maximal smooth time and these restarts are admissible. Then t+1/(d^2 L)<T on the prefix: otherwise the local theorem and restart from a bounded endpoint extend past T. In particular M(t)=||omega(t)||_infinity tends to infinity and is continuous. For each sufficiently large level L, let t_L be its last hitting time, so M(t_L)=L and M(s)>L for every s>t_L up to T. Set
 I_L=[t_L+1/(4 d^2 L), t_L+1/(d^2 L)],
 R_L=sqrt(nu/L)/(4 d^2), B_L(s)={x: |omega(x,s)|>L/d^2}.
The tube radius on I_L is >=2 R_L. All statements concern the SAME actual solution, not an arbitrary time-parametrized field.

## 2. Continuum obstruction at every hot point on the escape window

At any s in I_L and any x with |omega(x,s)|>=L, fix any real unit direction e. Suppose the length of B_L(s) on x+[-R_L,R_L]e is <=R_L. For the analytic scalar f(z)=a·omega(x+ze,s), with a=omega(x,s)/|omega(x,s)| fixed, one has |f|<=d L on the disk of radius R_L, and |f|<=L/d^2 on a closed real subset K of length >=R_L. If zero is in K this immediately contradicts |omega(x,s)|>=L. Otherwise Solynin's harmonic measure lower bound gives theta >=(2/pi) asin(3/5)>1/3, since 3/5>sin(pi/6)=1/2. The two-constants principle implies
 |omega(x,s)|=|f(0)| <= (L/d^2)^theta (d L)^(1-theta)=L*d^(1-3 theta)<L.
Contradiction. Thus every such x, EVERY unit direction e and (by the same proof) every radius 0<r<=R_L has occupied length >r on its centered segment. This includes every global maximizer (attained for decaying smooth slices), but the statement does not require attaining a maximum; choose any point with |omega|>=L, which exists as M(s)>L. No assumption of symmetry, one isolated core, or motion of centers. The axial direction can depend on x,s. All high-activity components on a line count, not just the connected vortex core.

Define h_e(x,s;L) as HALF the total occupied length on the segment with r=R_L (not a curvature width or connected-component length). Then h_e>R_L/2, so L*h_e^2/nu>1/(64 d^4). Since M(s)>L, the same lower bound holds using M(s) in the numerator. The contradictory class is singular trajectories exhibiting a hot point with a sparse axial trace at the prescribed escape time; in particular if all such points become subdiffusively thin in this sense on the terminal interval, singularity is excluded. This is a geometric specialization/contrapositive of known sparseness theory, not a new unconditional proof. A single isolated thin core with other hot components on the same line need not satisfy this premise. A momentary thin core outside the escape window is not excluded.

## 3. Exact volume and energetic cost at escape levels

For any such hot x and each unoriented diameter of the ball radius R=R_L, the total occupied length exceeds R. Among measurable subsets of [-R,R] with length at least R, the integral of z^2 is minimized on [-R/2,R/2], giving R^3/12 (bathtub/rearrangement argument: move mass from outside this interval to inside, where z^2 is smaller). Integrating over the unoriented directions (hemisphere area 2*pi), spherical coordinates give
 |B_L(s) intersect B(x,R_L)| >= pi R_L^3/6.
Consequently
 ||omega(s)||_2^2 >= (L/d^2)^2*pi R_L^3/6 = pi*nu^(3/2)*sqrt(L)/(384 d^10).
Integrate over the escape window of length 3/(4 d^2 L):
 int_(I_L) ||omega(s)||_2^2 ds >= pi*nu^(3/2)/(512 d^12 sqrt(L)).
If there are N(s) disjoint balls of radius R_L centered at hot points, the first lower bound multiplies by N(s); hence a corresponding time integral bound on N is necessary. No assumption that such multiplicity necessarily occurs.

Choose levels L_n=q^n L0 with q>d (e.g. q=4 d^2), so last-hit windows are disjoint: the local analytic norm <=d L_n on the full restart interval precludes reaching L_(n+1) there. The lower cost per window is proportional to q^(-n/2), a convergent geometric series. The ordinary energy budget int_0^T ||omega||_2^2 <= E0/nu therefore DOES NOT by itself contradict a single critical core per window. Multiplying by nu gives kinetic-energy dissipation cost. Do not infer divergence from an infinite number of windows without a nonsummable bound.

## 4. Reproducibility / open proof obligation

Exact BigInt replay checks finite cell masks against radial rearrangement, harmonic-measure algebraic threshold, and the normalization constants. It is not a PDE solver, a native CORE SAT proof, or an independent analytic audit. Analytic review PENDING; universal regularity UNKNOWN. No main/registry/proof-memory/scheduler changes. Next open target: derive a PDE-imposed upper bound below critical thickness, or a nonsummable critical-window recharge cost, from actual momentum/vorticity with all high components and nonlocal interactions, rather than geometry alone. Link to #269 near-high pressure band and #274 nonabsorbed alignment only after auditing their premises; no automatic equivalence between velocity and vorticity superlevel sets.
