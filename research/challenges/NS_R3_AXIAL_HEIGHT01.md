# NS R3 AXIAL-HEIGHT01 — projected critical dissipation and terminal concentration obstruction

Research-only independent audit motivated by the proposed functional loss of vortex height along z. Relates to VORTEX-LOCK25 #260 and VORTEX-LOCK26 #261; does not depend on merging them. No claim of novelty or global regularity. Whole-space 3D unforced incompressible Navier–Stokes, fixed viscosity nu>0, smooth finite-energy prefix up to hypothetical finite maximal smooth time T. When invoking Caffarelli–Kohn–Nirenberg (CKN), assume a suitable weak continuation with the standard local energy inequality and pressure integrability at the point in question.

## 1. Quantitative axial-height bound, without symmetry

Write E(t)=||u(t)||_2^2/2. For sufficiently small delta>0 define the finite nonnegative projected measure on R

 mu_delta(A)=nu integral_(T-delta^2/nu)^T integral_{x_3 in A} |grad u|^2 dx dt.

By the energy equality on the smooth prefix and monotone convergence, mu_delta(R)=E(T-delta^2/nu)-E(T-)=DeltaE(delta) ->0. For a spatial center X=(x_1,x_2,z), define

 D_r(X)=(1/(nu r)) integral_(T-r^2/nu)^T integral_{B_r(X)} |grad u|^2 dx dt.

This is the viscosity-normalized CKN dissipation (use v=u/nu and physical time multiplied by nu). For each 0<r<=delta,

 D_r^*(z)=sup_(x_1,x_2) D_r(x_1,x_2,z)
 <=mu_delta((z-r,z+r))/(nu^2 r).

Indeed a ball lies in the axial slab. The same bound holds for every fixed straight axis after rotation, for any measurable graph of transverse centers, and even for the supremum over transverse centers. At r=delta, Tonelli gives

 integral_R D_r^*(z) dz <=2 DeltaE(r)/nu^2,
 |{z:D_r^*(z)>=eps}| <=2 DeltaE(r)/(eps nu^2).

Thus the total length (Lebesgue measure, not diameter or span) of critically dissipating heights at a fixed scale vanishes. No cylinder shape, direction coherence, circulation lower bound, or vortex decomposition is imposed.

## 2. Multiscale axial estimate

Let B_delta={z: some 0<r<=delta and some transverse center X with X_3=z satisfy D_r(X)>=eps}. This set lies in the centered maximal-function superlevel set of mu_delta/(nu^2), threshold eps/2. Alternatively assign an interval I=(z-r,z+r) for every qualifying z. Use the standard 5r disjoint covering lemma, first on bounded subsets and then exhaust R. Each selected interval has mu_delta(I)>=eps nu^2 r, while the disjoint intervals consume at most the total mass. Their fivefold enlargements cover the centers, so

 |B_delta|^* <= 10 DeltaE(delta)/(eps nu^2) ->0.

Here outer measure avoids any measurability issue. Constants are deliberately nonoptimal. This controls the union over arbitrarily different small scales, not just a single common r. By CKN gradient epsilon-regularity, a singular point at the fixed time T must have limsup_(r->0) D_r>=eps_CKN. Choose eps=eps_CKN/2. Every projected height of such a point belongs to every B_delta; hence the projection has Lebesgue measure zero. In particular no positive-measure continuum of singular heights at T. The known CKN theorem already implies this projection result from its vanishing one-dimensional parabolic Hausdorff measure; the above is a direct quantitative projected dissipation estimate, not a stronger full partial-regularity theorem. Reference: Caffarelli, Kohn and Nirenberg, Partial regularity of suitable weak solutions of the Navier–Stokes equations, Comm. Pure Appl. Math. 35 (1982), 771–831.

## 3. Exact obstruction: global dE and shrinking height do not alone force subcritical dissipation

Choose any nonzero smooth compactly supported solenoidal w in B_1, and write e_w=||w||_2^2/2, g_w=||grad w||_2^2. For example take w=(-y,x,0) f(x^2+y^2+z^2) with a smooth compact radial cutoff. Let k^2=2g_w/e_w and a(t)=k sqrt(nu(T-t)). Define an ASSIGNED kinematic family

 v(t,x)=nu/a(t) w((x-X0)/a(t)).

Each t<T is smooth, compactly supported and divergence-free. It obeys exactly

 E_v=nu^2 a e_w, ||grad v||_2^2=nu^2 g_w/a,
 a'=-k^2 nu/(2a), E_v'=-nu||grad v||_2^2.

Hence even the global unforced NS energy equality can be matched by an assigned collapsing family. Its active height is at most 2a ->0 and all neighborhoods of points different from X0 are eventually zero, but sup|v| diverges and a nonzero vorticity profile has sup|curl v| proportional to a^-2. On the final time interval of length min(r^2/nu,r^2/(k^2 nu)) the entire support lies in B_r(X0). Its dissipated energy on that interval equals nu^2 e_w min(k,1) r. Thus D_r(X0)>=e_w min(k,1)>0 for every sufficiently small r. Multiplying w by a constant can increase this lower bound without changing k. Meanwhile DeltaE(r)=nu^2 e_w k r tends to zero, consistent with the projected estimate.

This is not a solution of the NS momentum equation, and no local energy inequality, pressure relation, or dynamical realization is asserted. It is not a counterexample to global regularity or to a specifically proved dynamical relation between two distinct radii. It demonstrates rigorously that global energy equality, incompressibility and vanishing active height together are insufficient to derive D_r(X0)->0. A measure-zero height set need not be empty. Further, a/R->0 alone does not imply a positive time gap between the vanishing times. No physical minimum radius or persistence of a classical vortex object is assumed in the mathematical problem.

## 4. Next attack

A universal proof must exploit momentum/vorticity dynamics beyond the energy and axial projection: either show a nonvanishing critical concentration at X0 forces a positive-measure set of equally critical heights (contradicts section 2), or show that actual solutions lose the critical strength itself, as in the conditional high-vorticity tail and positive-stretching criteria of LOCK25/26. The first would be an exceptionally strong axial propagation property; it has not been established here. An isolated shrinking active region and its potentially increasing local gradient are the precise remaining obstruction. Do not equate loss of geometric height, loss of a visible coherent eddy or a finite fixture PASS with global regularity.

## 5. Executed independent arithmetic checks

The JS audit function was executed before commit: 1024 exact integer axial marginal/Markov fixtures, 1024 exact integer finite interval covering fixtures, and 11 exact BigInt rational polynomial swirl profile fixtures (m=4,...,14). All passed. Polynomial test profiles w=(-y,x,0)(1-|x|^2)_+^m have finite differentiability at the boundary; the analytic argument uses C-infinity compact profiles. The profile integrals verify e_w/pi and g_w/pi via independent gradient and Laplacian moments and the energy clock k^2=2g_w/e_w. The finite interval fixture uses an illustrative rational threshold 1/3, NOT a numerical CKN constant. Finite tests are not a PDE solver, formal theorem proof, native CORE execution or exhaustive continuum certification. Reproduce: node research/challenges/ns_r3_axial_height01.js. Native CORE NOT_RUN. Global regularity UNKNOWN. Independent continuum review pending. Existing main, active registry, scheduled orchestration, certificates and proof memory untouched.
