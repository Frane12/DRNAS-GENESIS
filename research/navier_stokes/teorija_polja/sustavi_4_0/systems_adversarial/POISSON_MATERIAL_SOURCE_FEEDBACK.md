# Full Poisson source partition and exact material trace–deviation feedback

2027-01-01. Continuation of `MATERIAL_HANDOFF_KINETIC_PRESSURE_AND_ACTUAL_REACTION.md` at 34298ce. Same irregular initial full periodic solenoidal field; no reset, no imposed donor forcing, no removed source. GLOBAL REGULARITY OPEN; ¾D₃ untouched.

## 1. Exact source decomposition: do not confuse source labels with a unique physical handoff

Write A=∇u, S=sym A, O=skew A, ω=curl u, m=|ω|², P=ω·Sω, q=tr(A²)=|S|²−m/2. For smooth incompressible flow, −Δπ=q=∂i∂j(u_i u_j). The pressure has its full trace, and mean-zero gauge on the torus. Choose four nonnegative smooth material weights χ_A,χ_B,χ_C,χ_E with Σχ=1, D_t χ=0. E is the actual full complement, including the thin diffuse interfaces. Define
```
−Δ π_s = χ_s q − <χ_s q>,           Σ_s π_s = π,
−Δ π_s^S = χ_s |S|² − <χ_s |S|²>,
−Δ π_s^O = −χ_s |O|² + <χ_s |O|²>,  π_s=π_s^S+π_s^O.
```
All pressure fields are derived linearly from the same full fluid, not from four independently evolving systems. Receivers V_r may be the original sharp transported material cubes. The kinetic, axial, turning and production-pressure channels are
```
K_rs=−∫_{∂V_r} π_s u·n,
A_rs=−∫_{V_r} ξ·H_s ξ,
B_rs=−∫_{V_r} b·H_s ξ,
Π_rs=−∫_{V_r} ω·H_s ω,
```
H_s=∇²π_s, ξ=ω/|ω|, b=(I−ξξᵀ)Sξ. For each receiver the sum over s equals its actual full pressure response. For each source the K_rs sum across all disjoint receiving regions and their actual complement is zero, from div u=0. This conservation identity is not `K_rs = −K_sr`. A source's localized q need not be the mechanical energy donor; π is nonlocal.

A different exact partition is −Δπ_s^σ=∂i∂j(χ_s u_i u_j). Its sum also gives π. The difference from the local q partition is the mean-zero boundary commutator
```
∂i∂j(χ_s u_i u_j)−χ_s q
= u_i u_j ∂i∂j χ_s + 2 ∂iχ_s (u·∇)u_i .
```
The sum of these commutators is zero; individual channel signs can change. Thus a source-resolved number is conditional on the specified projection/partition. No direct A→B attribution from its sign alone.

## 2. Same pressure Hessian: exact reciprocity, Gram and trace

Let B(T)=∂i∂j T_ij and G(T,M)=<(-Δ)^(-1/2)B(T),(-Δ)^(-1/2)B(M)> (zero modes removed). For the stress partition with M_s=χ_s u⊗u, T_r=χ_r ω⊗ω, the pressure production matrix is 
```
Π^σ_rs=−G(T_r,M_s).
```
Same real symmetric bilinear kernel, not necessarily a symmetric cross matrix because T and M are different fields. block Gram [[G(T,T),−Π^σ],[−(Π^σ)^T,G(M,M)]] is positive semidefinite. In the local-q partition the second Gram vector is (-Δ)^(-1/2)(χ_s q−mean). This proves the pressure-source/receiver rows share one response and exact cancellations, but does not establish a cumulative bound on their signed cross term.

Define H^0=Hπ−(Δπ/3)I. Then Hπ=H^0−qI/3, and
```
−ξ·Hπ ξ = q/3−ξ·H^0 ξ,
−b·Hπ ξ = −b·H^0 ξ,
−ω·Hπ ω = m q/3−ω·H^0 ω.
```
For every q_s (mean-zero), Parseval exactly gives ||H_s^0||₂²=(2/3)||q_s||₂², and analogously for full q. No separate arbitrary pressure budget. With X=ω⊗ω−mI/3, normalized directions x=X/||X||_F, y=S/||S||_F when defined, c=x:y=α/(sqrt(2/3)||S||_F), h=H_s^0, a=x:h, b0=y:h, the two-component Gram constraint is
```
a²−2c a b0+b0² ≤ (1−c²)||h||_F²,
(η a+θ b0)² ≤ (η²+θ²+2cηθ)||h||_F².
```
These include |c|=1 without division by a spectral gap (at the endpoint b0=c a). The pressure production dev response −||X||a and pressure source regeneration response −2||S||b0 cannot be treated as independent maxima. The trace contribution is exactly known from q. This is a joint physical constraint, not a proof of global regularity.

## 3. Exact feedback law and a natural normalized damped pair

From D_t A=−A²−Hπ+νΔA (plus ∇e for finite Galerkin residual), Oω=0 and O²=(ω⊗ω−mI)/4. Hence tr(A³)=tr(S³)+3P/4. For the unforced smooth PDE,
```
D_t q = −3P/2 −2tr(S³) −2 S:H^0 + 2ν tr(A ΔA),
D_t P = |Sω|² + (m/3)q −ω·H^0ω
                  +ν[ω·ΔS ω + 2 Δω·Sω],
D_t m = 2P+νΔm−2ν|∇ω|².
```
With residual e add respectively 2 tr(A∇e), ω·sym∇e ω+2 curl e·Sω, 2ω·curl e. The trace contribution is `m||S||²/3 − m²/6`, including a genuine negative quartic term. **Positive P lowers q through −3P/2; q controls the sign of the trace pressure feedback on P.** The remaining deformation, deviatoric pressure and diffusion are indispensable. The geometric + trace part equals m(α²+|b|²+||S||²/3−m/6). It is nonpositive if ||S||²≤m/6, but the other terms can still feed P. This is a local conditional reaction, no imposed reversal.

Let R_P=D_t P−m q/3 and R_q=D_t q+3P/2. The cross terms cancel exactly in the polynomial identity, including through ω=0:
```
D_t [P²+(2/9)m q²] = 2P R_P + (4/9)m q R_q + (2/9)q² D_t m.
```
On ρ=|ω|>0, let α=P/m, β=q/ρ, g=D_tρ/ρ, U=D_tα−q/3 (contains b²−α², deviatoric Hessian and full viscous/residual effects). Then
```
D_t α = ρ β/3+U,
D_t β = −(3/2)ρ α −g β+R_q/ρ,
D_t [α²+(2/9)β²]+(4/9)gβ² = 2αU+(4/9)β R_q/ρ.
```
The *same* local stretching and pressure trace form a signed oscillator-type feedback; growing vorticity (`g>0`, actual, not assumed) supplies an explicit nonnegative damping term in the normalized pair. The polynomial version avoids division at zeros. This identity does not bound the residual work; it identifies exactly what must be controlled, rather than inventing a monotone process. Separate cancellation of the primary stretching term is also exact in `D_t(q+3m/4)=D_t(|S|²+m/4)`: it contains −2tr S³−2S:H^0 and the full viscous/residual terms. Globally this is not a new conserved energy (∫|S|²=∫m/2); no double counting or new reserve.

Material source regeneration: Q_s=∫χ_s q. Advected χ and the equation above yield
```
Q_s' = ∫χ_s [−3P/2−2tr S³+2ν tr(AΔA)] + Σ_j R_sj,
R_sj=−2∫χ_s S:H_j^0.
```
Each pressure column Σ_s R_sj=−2∫S:H_j^0=0 by periodic incompressibility and integration by parts. The full source sum is zero; mean-zero correction of a pressure source affects neither this tracefree pairing nor gradient work. At each point q_s regeneration and P dev work share the Gram in §2. Infinite regeneration needs control of these actual joint residuals, not just of q or K pressure sign.

## 4. Numerical protocol: actual 3DNS, material inverse label, no separate source forcing

Previous irregular initial full Fourier field, periodic 2π box, ν=.02, same RK4 and 2/3 dealiasing, pressure recomputed on padded grid including full trace. Inverse flow label a=x+D obtained independently alongside forward material map from the passive spectral equation ∂t D+u·∇D=−u (same RK stages). Material label discrepancy checked at actual forward volume/face quadrature, and inverse Jacobian determinant checked. Smooth nonnegative χ windows are functions of this inverse label, transition halfwidth .08 and .14 around original cube halfwidth .25; sum with complement exactly one. Any overlaps normalized in initial-label space, preserving continuum material character. N32 dt=.0025 to .36, N48 dt=.0025 to .24 q4, N48 dt=.00125 to .24 q5; gauge comparison N32 to .12 on the same weights. One-dimensional source Fourier terms formed from actual q and separate strain/rotation terms; pressure source Hessian sums recover the original full stress-Poisson pressure. No edits to momentum evolution. Additional Q ledger, trace/deviation and feedback controls N32/N48; original Galerkin residual retained. Finite numerical evidence, not continuum interval certification.

On N48 half dt q5 over [0,.24], inverse label mismatch ≤9.67e-6 and the smooth .14 windows have ≤.00284 initial-unit-volume drift; max full Hessian spectral source closure 1.67e-15 and signed source matrix closure near 3.1e-13. Global kinetic storage falls 0.03227896186→0.03057638942. Sharp material B: Z 9.12659068→11.34589138, ΔZ=+2.21930070; α .788414→.541472, actual P 14.44316350→12.44876357. Production decreases while enstrophy and local K rise. Integrated material production derivative (all axes): geometry +6.66470661, full pressure −6.57463716, viscosity −2.08328553, projection +.00019192; endpoint closure −.00137577. Full pressure almost cancels geometric reinforcement over this interval, viscosity brings P down. N32 continues to .36 with same directions; no infinite recurrence assumed.

All pressure-source channels (local-q partition .14, same N48 half-step q5, [0,.24], volume normalized) **receiving sharp B**:

| source | kinetic pressure work | alpha pressure action | pressure action on P derivative |
|---|---:|---:|---:|
| A | +.00663238 | −.00378573 | −.07584594 |
| B | −.00674414 | −.38288702 | −8.23341833 |
| C | +.00879677 | +.01562073 | +.31876859 |
| full ambient E | +.03652284 | +.06031960 | +1.41585851 |
| full sum | +.04520785 | −.31073241 | −6.57463716 |

Same signs for two widths .08/.14, N32/N48 and time refinement. Self source B is braking total axial pressure and production response; ambient compensates partially and supplies most kinetic pressure flux in this **local-q** convention. Source split is not unique. N32 same labels .08 and [0,.12] under *stress* decomposition gives B-source kinetic +.018672 instead of −.002743, and ambient +.010819 instead of +.023029. Full kinetic +.029082 is unchanged. The two definitions still show own B pressure braking P and ambient compensating, but dramatically different magnitudes. Actual shared stress Gram full pressure contraction matches direct all-domain pressure work to 4e-13; no proof of universally favorable or unfavorable pair signs.

## 5. Source regeneration, precise numerical defect separation, trace feedback

Full q on diffuse B (.14 window, [0,.12]), N48:
```
Q_B: −5.53389980 → −7.43284575 (change −1.89894595)
geometry −2.703733, split −3P/2 = −2.457298095 and
−2tr S³ = −.246347530 (feedback control, .01 output step)
viscosity +.361125, pressure-source regeneration +.433078,
projection −.000049.
```
Thus positive integrated P is the dominant measured mechanism making q more negative, while full pressure partly replenishes q. The source-regeneration pressure matrix columns sum zero to ~2e-14. Local diffuse P derivative pressure split in the feedback run: trace −5.094613712, dev +2.403961848 (net negative); geometry +3.422499529, viscosity −1.021164560, projection +.000085503. N32 trace −5.099401441 and dev +2.403613914: stable signs and close terms. The measured self-braking here is primarily the **trace** pressure mechanism; the dev pressure actually feeds production. This is distinct from claiming the pressure Hessian always brakes. Pointwise cubic identity geometryQ=−3P/2−2tr(S³) to ~4e-14; shared normalized dev Gram nonnegative at sampled grid points up to arithmetic. Do not equate exact PDE identity with finite-grid quadrature certification.

Important: direct diffuse Q continuum-form budget from grid samples has raw closure .12644 on N32 and .01396 on N48; source masks are not bandlimited. We independently differentiate the displayed grid functional `Σχ q`: χ time derivative from the spectral inverse-label ODE, q time derivative from the full semidiscrete momentum ODE. Both physical inverse-label residual `∫q D_tχ` and the nonphysical discrete transport quadrature defect are **explicitly separated**. The all-source discrete closure then improves to 2.59e-4 on N32 and 1.27e-4 on N48. For B N48 the discrete transport defect is +.010759, inverse-label material defect approximately zero. These defects are not added to the physical PDE, and the diffuse P budget has larger spatial errors (N48 B around .0364 over .12; sharp material cube production balance is much tighter). No numerical promotion to a continuum statement.

## 6. Next analytical target (OPEN)

The full coupled q–P feedback exposes a physically meaningful local damping term in the normalized pair, but its residuals can have either sign. To rule out infinitely renewed production one must bound the **same** joint dev Hessian/strain feedback and diffusion/transport on all record intervals, through all zeros and returns; polynomial cancellation form is the safe starting point. The positive part of the normalized residual `2α U+(4/9)β R_q/ρ` is not shown summable; no global conclusion. Energy dissipation alone does not close this. Keep surrounding zones, common source–receiver Gram and signed material ledger, no ¾D₃ use. No imposed monotonicity or fixed direction of transfer.

Reproducers and raw gzipped diagnostic traces in `material_pressure_source_control`; original prior material cube program unchanged. For exact identities no numerical assumptions are required beyond smooth unforced NS and the stated domain/gauge. Full-field controls only periodic and finite resolution.
