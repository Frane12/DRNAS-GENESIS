# Plan B: arbitrary causal shrinking scales and the critical signed pressure account

25 December 2026. **Exact changes of variables, signed identities, one closed pressure sector, published regularity obstruction. Not a proof of global regularity.** Let u be one smooth finite-energy unforced incompressible R³ Navier–Stokes trajectory with ν>0 on its maximal smooth lifetime. Assume sufficient initial regularity and decay for integrations on compact time strips. Set E=||u||²/2, Z=||curl u||², H=P−D=Z′/2, D=ν||Δu||².

## 1. Do not prescribe a shape: exact arbitrary changing scale and center

Choose any positive C¹ length scale ℓ(t) and C¹ center x_c(t), even if nonmonotone. Define ds/dt=ℓ⁻², y=(x−x_c)/ℓ, u(t,x)=ℓ⁻¹ v(s,y), p=ℓ⁻²π(s,y), and denote a(s)=−ℓ dℓ/dt, b(s)=ℓ dx_c/dt. Then the chain rule, without approximating any nonlinear term, yields

v_s+a(v+y·∇v)−b·∇v+(v·∇)v+∇π=νΔv,   div v=0,
−Δπ=∂_i v_j ∂_j v_i,
ℓ_s=−aℓ.

These drift terms are coordinate terms, not physical forces. The true field v is unknown and evolves without resetting. The exact accounts are

E_u=ℓ E_v, Z_u=ℓ⁻¹ Z_v, P_u=ℓ⁻³ P_v, D_u=ℓ⁻³ D_v,
E_v′=a E_v−ν Z_v,
Z_v′=2(P_v−D_v)−a Z_v,
(E_v Z_v)′=2E_v(P_v−D_v)−ν Z_v².

Primes here denote s derivatives. The arbitrary scale drift cancels exactly in the product. All physical energy loss is ∫ν Z_u dt=∫ν ℓ Z_v ds, and physical elapsed time is ∫ℓ² ds. No assumption of time monotonicity of any nonlinear channel. An exponentially shrinking ℓ can make these integrals finite even for an indefinitely long rescaled history; this does not establish that a corresponding v solving the equations exists.

For example, enforce the **actual global-energy normalization**, not an arbitrary geometric ansatz: pick reference length ℓ0 and `ℓ(t)=ℓ0 E_u(t)/E_u(0)`. Then E_v=E_*=E_u(0)/ℓ0 is constant and `a(s)=ν Z_v/E_*` is dictated exactly by the physical energy ledger. The rescaled enstrophy equation is
Z_v′=2(P_v−D_v)−ν Z_v²/E_*.
That final term is normalization, not another dissipative cost. The rescaled energy is a coordinate convention, not a physical replenishment. This exact reduction cannot prove Z_v uniformly bounded by itself.

## 2. Established theorem rules out endlessly repeated bounded critical shapes

The norm ||u(t)||_{L³(R³)} equals ||v(s)||_{L³(R³)} for *every* ℓ and center. By Escauriaza, Seregin and Šverák's endpoint regularity theorem a Leray-Hopf/suitable energy solution with bounded L∞ in time L³ in space up to finite T cannot lose regularity there. Hence any finite-time singularity would require unbounded critical norm, irrespective of shrinking scale or translation. Even a nonstationary whole-field family whose rescaled shapes remain bounded in L³ cannot blow up. Fixed-shape finite-energy smooth backward self-similar profiles are already known to be excluded by Nečas–Růžička–Šverák (1996) and Tsai (1998); this is credited prior mathematics, not a new DRNAS theorem.

Under the compactly supported smooth solenoidal initial-data hypothesis explicitly stated by Seregin's Theorem 1.1 (2012), there is the stronger conclusion ||u(t)||₃→∞, not just limsup. By Sobolev and interpolation, ||u||₃⁴≤C E_u Z_u=C E_v Z_v. Thus in this stated data class a potential finite singularity requires E_u Z_u→∞ and in energy-normalized coordinates Z_v→∞. Under the general endpoint criterion the corresponding limsup statement suffices to exclude a bounded E_u Z_u history. Neither provides the missing bound for arbitrary data.

Primary sources:
- L. Escauriaza, G. Seregin, V. Šverák (2003), Russian Mathematical Surveys 58(2), DOI https://doi.org/10.1070/RM2003v058n02ABEH000609
- G. Seregin (2012), Commun. Math. Phys. 312(3), Theorem 1.1 and assumptions https://arxiv.org/abs/1104.3615
- J. Nečas, M. Růžička, V. Šverák (1996), Acta Math. 176, DOI https://doi.org/10.1007/BF02551584
- T.-P. Tsai (1998), Arch. Rational Mech. Anal. 143, original paper https://personal.math.ubc.ca/~ttsai/publications/leray.pdf

## 3. Exact scale-invariant signed critical pressure balance

Write r=|u| (or |v| in the rescaled frame) and Y=(1/3)∫r³. The chain rule for |u|³/3, using a smooth approximation at zeros if needed, gives the local identity

D_t(r³/3)=−r u·∇p+νΔ(r³/3)−νr(|∇u|²+|∇r|²).

Equivalently pressure term = −div(p r u)+p u·∇r. Global integration cancels transport and local fluxes. Thus

Y(t)−Y(0)+ν∫_0^t ∫ r(|∇u|²+|∇r|²) = ∫_0^t W_3(s) ds,
W_3=−∫r u·∇p=∫p u·∇r.

No absolute value is taken in this exact identity, and there is no assumption of positive pressure work. It is an account of concentration in the **critical velocity norm**, not kinetic-energy work: ∫u·∇p=0 still holds. The weighted dissipation here is not an extra payment from E_0. Its exact weight is r, not a new independent reserve, and must not be added to the energy debit.

All terms in this integrated identity are invariant under the preceding arbitrary space-time change of scale. In the rescaled PDE, the dilation term paired with |v|v integrates to zero because ∫|v|³+(1/3)∫y·∇|v|³=0 in dimension three; translation and advection cancel by divergence. Equivalently r u·∇p and r|∇u|² scale as ℓ⁻⁵, spacetime dxdt as ℓ⁵, and Y itself is invariant. Thus the signed critical pressure ledger sees neither an artificial normalization brake nor arbitrary coordinate acceleration. Any singularity must drive Y arbitrarily large under the endpoint theorem. In the Seregin stated data class Y→∞, so necessarily ∫_0^t W_3→+∞, despite the unweighted kinetic energy accounting remaining finite. This is a genuine necessary nonlinear redistribution condition. It does NOT prove that such a signed pressure history is realizable.

## 4. Low-speed pressure-work sector rigorously closed

For every fixed velocity threshold K>0, split the actual pressure-gradient form before applying any estimates:

W_low=−∫_{r≤K} r u·∇p, W_high=−∫_{r>K}r u·∇p.
W_low+W_high=W_3 exactly. Keep the pressure-gradient form; if integrating by parts separately on the moving sets one must include their interface terms, which cancel only in the sum.

Pressure Poisson and Calderón–Zygmund boundedness on L^{3/2} (whole space, decaying pressure gauge) give
||∇p||_{3/2}≤C||u·∇u||_{3/2}≤C||u||_6||∇u||_2≤C Z.
Also
||1_{r≤K} r u||_3³=∫_{r≤K}r⁶≤K⁴∫r²=2K⁴ E.
Therefore,
|W_low|≤C K^{4/3} E^{1/3} Z,
∫_0^{T*}|W_low| dt ≤ C K^{4/3} E0^{4/3}/ν,
uniformly through every number of episodes or spatial scales. This is a closed sector in the critical pressure representation, independent of resolution. The same estimate works for variable K(t) whenever its actual weighted integral ∫K(t)^{4/3}E(t)^{1/3}Z(t) is finite. We do not assume such a clock bound for an arbitrary growing K.

Consequently any finite singularity in the Seregin stated setting must have net signed high-speed pressure work ∫_0^t W_high→+∞ for EVERY fixed K; with the more general endpoint criterion the necessary limsup is +∞. This is not a new claim of equivalence or a new regularity proof: the remaining high-speed pressure contribution has not been controlled. It expresses precisely how a hypothetical singularity would have to advance through genuine coupled pressure/deformation dynamics without violating the unweighted energy account. No finite-energy, bounded-critical-shape repeated configuration can do it.

## 5. Conclusion

A genuine hypothetical singularity would obey every exact identity on [0,T), but must continue generating new critical concentration, not simply reset or repeat a bounded rescaled shape. The two exact budgets distinguish global physical dissipation from the high-speed pressure-mediated redistribution required to grow critical concentration. We have excluded bounded critical profiles and low-speed cumulative pressure working as an explanation, while not proving impossibility of all evolving critical concentrations. The existing DRNAS record budget and previously closed Fourier sectors remain intact. Do not add overlapping representations as extra physical energy and do not claim global regularity.
