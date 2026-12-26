# Actual R³ scalar diagonal pressure obstruction: nonzero homogeneous pairing
This is an exact smooth-solenoidal initial-data result: no universal scalar diagonal pressure cancellation analogous to the full traceless projector cancellation. It is NOT a witness on the full surviving masked middle, not a long-time or cumulative counterexample, and no singularity claim.

## 1. Periodic algebraic seed, exact pressure
On the 2π-periodic cube take c=e1, v=(B cos y+C sin(x+y), A cos x−C sin(x+y),0), A,B,C nonzero. This is mean-zero solenoidal and uses a nontrivial interacting triad (one invariant coordinate is harmless for this seed). Direct differentiation gives
q=tr((∇v)^2)=2AB sin x sin y−2AC sin x cos(x+y)+2BC sin y cos(x+y).
In the Poisson equation −Δp_v=q, the x+y mode of p_v is −(AB/2) cos(x+y). The only frequencies of v_1 are y and x+y; the y pressure mode has ∂_1 p_v=0. Therefore normalized cube average is exactly
⟨v_1 ∂_1 p_v⟩=ABC/4.
Let g_v=∇p_v. For c+εv the pressure gradient is ε²g_v by incompressibility (constant background gives no Poisson source). At c=e1, h(c)=c, Dh(c)=I+e1e1ᵀ. With ε small,
h(c+εv)=c+ε(I+e1e1ᵀ)v+O(ε²),
uniform pointwise because c+εv stays away from zero. Constant pairing with g_v vanishes and isotropic v pairing vanishes by div v=0, leaving
⟨h(c+εv), ε²g_v⟩=ε³ ABC/4+O(ε⁴).
Choosing fixed A=B=C=1 and sufficiently small positive ε yields strict positive sign; choosing C negative gives negative sign. This shows scalar mean pressure need not cancel, as distinct from the exact traceless rotation multiplier.

## 2. Finite-energy full R³ localization preserving strict integrated sign
To avoid using a periodic field with a global constant mean as a finite-energy witness, construct actual smooth compact divergence-free data in R³. Let χ,η real smooth compact cutoffs in the scaled coordinate x/R, 0≤η≤1, η not identically zero, support η strictly within the region χ=1. Choose bounded smooth periodic vector potential A_v of the mean-zero v via curl inverse on its finite nonzero Fourier modes. Set
U_R=curl[χ(x/R) (c×x)/2], v_R=curl[η(x/R) A_v(x)], u_R=U_R+ε v_R.
U_R=c exactly on the whole support of v_R, ∇U_R=0 there; U_R is uniformly bounded, ∇U_R=O(R^-1), smooth compact support of volume O(R³). v_R=η(x/R)v(x)+O(R^-1), with the latter and its spatial first derivative uniformly O(R^-1), also compact support O(R³). Thus u_R is an admissible C_c∞ solenoidal datum. It may now vary in all three coordinates due cutoffs.

The cross Poisson source tr(∇U_R ∇v_R) is exactly zero pointwise because the gradient supports are disjoint. The actual R³ pressure-gradient of u_R is therefore g_{U_R}+ε²g_{v_R}, where each uses the original full-space Poisson inverse and decaying gauge. From the longitudinal projection of U_R·∇U_R, ||g_{U_R}||₂≤C R^(1/2). Since ||h(u_R)||₂≤C R^(3/2), its pressure pairing is O(R²).

For the principal fluctuating pressure, let η_R=η(x/R). The actual order-one pressure symbol m(ξ) for each stress component is a constant imaginary multiple of ξ_a ξ_i ξ_j/|ξ|², defined zero at ξ=0. It is globally Lipschitz: homogeneous degree one, bounded derivative away from the origin, continuous zero extension, and line-segment integration (or split at origin). For each fixed finite periodic stress mode k, Plancherel and Lipschitz estimate give
||m(D)(η_R² e^{ik·x})−m(k)η_R² e^{ik·x}||₂≤C||∇η_R²||₂=O(R^(1/2)).
This also holds for k=0. The stress correction v_R⊗v_R−η_R² v⊗v has H¹ norm O(R^(1/2)) by the stated support and derivative estimates, so its order-one pressure-gradient contribution obeys the same bound. Summing finite Fourier modes yields
||g_{v_R}−η_R² g_v||₂=O(R^(1/2)).
Pairing error with h(u_R) again O(R²). On support η_R, U_R=c and h(u_R)=h(c+εη_R v)+O(R^-1) uniformly, so replacing h there costs only O(R²) in the integrated pairing. Expand as before:
∫ h(u_R)·∇p_{u_R} =
ε² ∫ η_R² c·g_v + ε³ ∫ η_R³ [(I+e1e1ᵀ)v]·g_v + O(ε⁴ R³)+O_ε(R²).
The first periodic integrand has mean zero and the second mean ABC/4. Weighted periodic averaging against smooth η_R^m gives leading volume R³ times weighted mean and error O(R²) (integrate each finite oscillatory mode by parts once, derivatives of η_R cost R^-1). Thus
∫ h(u_R)·∇p_{u_R} = ε³ R³ (ABC/4) ∫ η³ + O(ε⁴ R³)+O_ε(R²).
Fix ε sufficiently small, then R sufficiently large; the sign is strict as claimed. By standard smooth local unforced NS existence for this finite-energy datum and continuity, a short actual smooth trajectory retains this sign. No imposed pressure or external force is used.

## 3. Exact implication and limitation
For scalar constant receiving operator T=m I, homogeneous identity Dh(u)u=2h yields P(T,g)=−3m∫ h(u)·g. The constructed actual R³ pressure gives a nonzero value (either sign), refuting any automatic zero by solenoidality, phase symmetry or full scalar mean alone. For any general scalar T the exact commutator formula is P(T,g)=−3⟨h,Tg⟩−⟨g,[Dh(u),T]u⟩, so the diagonal contribution cannot be dismissed by the traceless projection algebra. This proof neither says that the actual masked strong compact residual is nonzero for this field nor that it avoids all previous allocations: those must be checked separately. It supplies no bound or counterexample for repeated arbitrary reactivations of the same fluid. No D3 debit, no regularity claim.