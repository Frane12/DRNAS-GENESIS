# Material G: finite absolute receiving sector, signed complement
28 Dec 2026. **PROVED**, independently audited by CORE. Uses only the ordinary kinetic energy clock; no new use of D0 or 3/4 D3. The full cumulative upper J remains OPEN. Retain the exact shared tensor of MATERIAL_G_LOG_ENTROPY_GEOMETRIC_DEFECT_AND_CONTINUATION.md.

Let A=grad u, G=(u.grad)u, H=P G, T_G=grad p tensor u+u tensor H+2nu A A^T, psi=D Phi(G) with the fixed b. U=||u||2²,Z=||grad u||2², Z0>0. Choose fixed dimensional positive reference constants H0,Lambda0. The actual spatial receiving sector at time t is
  E(t)={ |u| ≤ H0(1+Z/Z0)^(3/8), |grad psi| ≤ Lambda0 }.
No moving-mask time derivative is invoked: this only partitions the actual integrand at each t. Put Hc=H0(1+Z/Z0)^(3/8). For the physical pressure and solenoidal transport simultaneously, Calderón-Zygmund and Hölder give
  ||grad p||_(6/5)+||H||_(6/5) ≤ C ||G||_(6/5)
      ≤ C ||u||3 sqrt Z ≤ C U^(1/4) Z^(3/4).
The actual velocity restricted to the speed gate obeys
  ||u 1_{s≤Hc}||6 ≤ Hc^(2/3) U^(1/6),
since int_(s≤Hc) s^6≤Hc^4 U. Consequently
  int_E |T_G:grad psi|
   ≤ C Lambda0 [Hc^(2/3) U^(5/12) Z^(3/4) + nu Z]
   ≤ C_data(1+Z).
This keeps the full tensor in the original equation and estimates it only on an already paid sector; mixed tensor term uses ||A A^T||1≤C Z. Integration over any finite smooth prefix gives a data-dependent finite absolute price, including all deep troughs. No assumed maximum speed, g floor, monotonicity or future regularity. At Z=0 the finite-energy zero field is trivial.

More generally receiving thresholds Hc(t),Lambda(t) obeying Lambda Hc^(2/3)≤C_data(1+Z)^1/4 and Lambda bounded satisfy the same bound. Pressure/transport and mixed viscosity can also be given disjoint term ownership with different gates (in the first case only the product condition is needed, in the second only bounded test derivative). Do not duplicate these gates as additive savings on overlapping pieces.
The **exact signed remainder** after the common gate is
  J(t)=O_data(1)+int_0^t int_(E(s)^c) T_G:grad psi dx ds−int_0^t D_ang ds,
where the O_data(1) is the original signed paid contribution, not extra dissipation. E^c contains high actual receiving speed or high logarithmic-test gradient. The negative angular dissipation remains intact, including on the paid sector; do not throw away the negative square in the exact angular completion. No evidence that this complement is automatically integrable or even has a fixed sign. Pressure, deformation, and the mixed term can all concentrate there; a further *joint signed* upper of this complement or a sufficient divergent deficit is still required. This is separate from the previous weighted pressure-memory route, not a way to spend D3 twice.
