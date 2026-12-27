# GENESIS — exact physical alpha net and energy-Dini product-growth sectors

27 Dec 2026. **DOKAZANO**: full signed physical integrand for the order-independent alpha balance, exact strain variance split, and genuine energy-paid submasks for that balance and for positive critical-product variation. A weaker weighted-alpha sufficient criterion is also exact. **OTVORENO**: uniform upper bound of the full signed alpha integral, all complementary product-growth regimes, and global regularity. No new J_E/A debit or ¾D3.

Use real smooth unforced solenoidal Navier–Stokes on R³, ν>0, with sufficient pre-terminal regularity for the indicated moment derivatives, e.g. smooth rapidly decaying initial data and classical H^s prefixes. All identities are on these prefixes, not at a hypothetical singular terminal time. Raw U=||u||₂², Z=||ω||₂²=||∇u||₂², A=||Lu||₂², B3=||∇Lu||₂², L=−Δ. E=U/2, U'=−2νZ. Define N=−𝓟((u·∇)u), P=∫ω·Sω=⟨N,Lu⟩, G_A=⟨N,L²u⟩, Y=P−νA=Z'/2. No factor-of-two redefinition. Write B_c=UZ for the critical product, c=Z/U, K=UA/Z² (instantaneous; K=K_rec on genuine enstrophy records), χ=UY/(νZ²). For a hypothetical finite singular time we can restrict to U,Z>0: zero energy yields zero subsequent solution and continuation; Z=0 for finite-energy R³ solenoidal field also means zero field. On χ>1, Y>0 and α=Z Y'/(2Y²) is well defined.

## 1. Signed source directly from the full equations

Let S=(∇u+∇uᵀ)/2, Ω=(∇u−∇uᵀ)/2, H_p=∇²p, D_t=∂t+u·∇. Exact full NS gives
```
D_t ω = Sω + ν Δω,
D_t S = −S²−Ω²−H_p+νΔS,
Ω ω = 0.
```
Using incompressible transport and differentiating the actual production:
```
P' = ∫ [ |Sω|² − ωᵀH_pω + ν(2 Δω·Sω+ωᵀΔSω) ] dx
   = ∫ [ |Sω|² − ωᵀH_pω ] dx
     −2ν Σ_j ∫ ∂_jω·S ∂_jω dx
     −4ν Σ_j ∫ ∂_jω·(∂_jS)ω dx.
A' = 2G_A−2ν B3.
Y' = P'−2ν G_A+2ν² B3.
```
Integrations by parts are legitimate on smooth Sobolev prefixes by cutoffs and convergence of the integrable products; formulas may first be derived for smooth decaying fields. In full NS pressure, Δp=−tr((∇u)²)=−|S|²+|ω|²/2. With H_p^0=H_p−(Δp/3)I, the pressure term splits exactly
```
−ωᵀH_pω = −ωᵀH_p^0ω + |S|²|ω|²/3 − |ω|⁴/6.
```
Thus no presumed local or global sign is assigned to anisotropic pressure, mixed viscosity or deformation. On χ>1 let T_α=Y'−4Y²/Z. The exact signed integrand per physical time is
```
(α−2)(log Z)' = T_α/Y.
T_α = ∫ [ |Sω|² + |S|²|ω|²/3 − |ω|⁴/6 − ωᵀH_p^0ω ] dx
      −2ν Σ_j ∫ ∂_jω·S∂_jω dx
      −4ν Σ_j ∫ ∂_jω·(∂_jS)ω dx
      −2ν G_A + 2ν² B3 − 4Y²/Z.
```
In particular the positive 2ν²B3 is the derivative of the subtraction −νA, NOT a new available dissipative credit. Neither a previously reserved D3 fraction nor J_E/A has been introduced or used.

There is an exact variance split before estimates:
```
V_S=∫ |Sω−(P/Z)ω|² dx = ∫|Sω|²−P²/Z ≥0,
∫|Sω|²−4Y²/Z = V_S + (νA−Y)(νA+3Y)/Z.
```
Its second term is nonpositive on χ≥K, because χ/K=Y/(νA). This does not sign V_S, pressure, or the viscosity derivative. It is an exact reduction of the signed source, not a sector claimed closed merely because one term is favorable. On general fields χ>1 does not imply χ≥K.

## 2. Original order-independent identity and explicit energy-paid source selector

Exact differentiation:
```
χ' = 2ν c χ[(α−2)χ−1] on χ>1,
(log Z)'=2ν c χ,
(log B_c)'=2ν c(χ−1).
```
For F=log max(1,χ) the scalar map is globally Lipschitz, and local AC chain rule gives F'=1_{χ>1}χ'/χ a.e.; χ'=0 a.e. on its level set χ=1. This covers tangencies, plateaus, infinitely many crossings and accumulation of episodes without summing boundary terms. Thus
```
I(t):=∫_[0,t] 1_{χ>1} T_α/Y ds
     = F(t)−F(0)+2ν∫_[0,t] 1_{χ>1} c ds.
```
If sup_{t<T*} I(t)≤C, set D=C+F(0)≥0. Then sup χ≤exp D, 2ν∫_{χ>1}c≤D, and TV_+ log B_c≤(exp D−1)D. This cannot alone prove the required uniform I bound.

One exact energy-paid sector can be identified without touching any derivative budget. Fix any nonnegative measurable gauge ω_E(a) on 0<a≤U(0) with finite logarithmic energy integral W_E=∫₀^{U(0)}ω_E(a)da/a. On the actual selector
```
A_E={χ>1, T_α≤2ν c Y ω_E(U)}
```
the signed α contribution satisfies, uniformly on every classical prefix,
```
∫ 1_AE (α−2)dlogZ ≤ ∫ 1_AE 2ν c ω_E(U)dt
                       ≤ ∫_(U(t))^(U(0)) ω_E(a)da/a ≤ W_E.
```
This uses the original exact U' law, not another dissipative term. No assumption of continuous membership, number of episodes, lower bound on U or bounded K. Every omitted point with χ>1 satisfies T_α>2νcYω_E(U)≥0. For the concrete dimensionless choice ω_E(a)=C(a/U(0))^β, β>0, W_E=C/β. Equivalently this selector is (α−2)χ≤ω_E(U). The selector is only a sufficient, expressly restricted regime; no claim that all full NS states enter it. If choosing a state-dependent ω_E without a previously fixed integrable deterministic envelope, the proof gives no uniform bound.

## 3. Weaker exact weighted-alpha target and additional genuinely paid growth sector

The original I controls both F and the total exposure c on χ>1, including exposure at χ−1 arbitrarily small. For the critical-product continuation it is enough to control positive product variation itself. Define the nonnegative locally Lipschitz primitive
```
G(x)= x−1−log x, x>1; 0, x≤1.
```
It is C¹ at 1. Multiply the exact α identity by χ−1 INSIDE the actual mask, before any estimates:
```
I_w(t) = ∫ 1_{χ>1} (χ−1)(α−2)dlog Z
       = G(χ(t))−G(χ(0)) + ∫ 1_{χ>1} 2ν c (χ−1)dt
       = G(χ(t))−G(χ(0)) + TV_+ log B_c(t).
```
No extra switching terms, no positivity assumed for individual derivative components. A uniform upper bound for I_w implies a uniform upper χ bound (G(x)→∞) and TV_+ log B_c bound; hence B_c(t)≤B_c(0) exp(TV_+ log B_c). It need not bound unweighted ∫_{χ>1}c; the near-threshold exposure has zero cost in the limit χ↓1. The original upper I bound implies this weighted sufficient bound, as Section 2 already controls both χ and product variation. The weighted target is NOT claimed proved universally and must not be used to replace an open I estimate by a closed theorem.

For positive product growth one can unconditionally pay the explicit further selector
```
B_E={χ>1, χ−1≤ω_E(U)}.
∫ 1_BE d(TV_+ log B_c) ≤ ∫ 1_BE 2νc ω_E(U)dt ≤ W_E.
```
The same example C(U/U0)^β costs ≤C/β. This excludes contribution of arbitrarily long or repeated weak-supercritical episodes in this precise regime, even if ∫c diverges. No assertion that this selector pays the unweighted signed I. No combining identical debit twice: Sections 2 and 3 address alternative sufficient targets, not independent allowances. If all positive growth were covered by B_E and other disjoint already proved product-growth masks with finite total cost, critical-product continuation would follow; no such full cover is shown here.

For completeness the known endpoint criterion applies to the actual solution on each smooth prefix and a uniform product bound: interpolation gives ||u||₃≤C (UZ)^(1/4) using the Sobolev inequality, so uniform B_c yields uniform L∞_t L³_x. The existing Escauriaza–Seregin–Šverák endpoint regularity theorem supplies continuation for finite maximal classical T*, with no assumption that U has a positive lower bound. Reference: L³,∞-solutions of Navier–Stokes equations and backward uniqueness, Russian Math. Surveys 58 (2003), 211–250, https://doi.org/10.1070/RM2003v058n02ABEH000609 . This is only the conditional continuation step, not a derivation of the missing bound.

**Precise remaining barrier:** prove uniform upper signed integral on the actual complement χ>1, T_α>2νcYω_E(U), including the strain variance, anisotropic pressure, −2νG_A+2ν²B3 and mixed viscosity within the same full NS history. Alternatively, obtain actual full coverage or a uniform signed weighted estimate sufficient for B_c without assuming U floor. The original energy account alone does not bound these remaining terms. **GLOBAL REGULARITY — OPEN.**
