# Independent centered stretching and signed alpha coupling audit

27 Dec 2026. **DOKAZANO**: centered-vorticity-stretching variance law, shared pressure/viscosity cancellations, true moving mask and BV storage derivative, and exact unresolved alpha coupling. **OTVORENO**: an independent upper feedback estimate for the actual cumulative signed source. No additional J_E/A or reserved ¾D3 is spent.

All differentiations and integrations by parts on classical preterminal compact smooth prefixes with sufficient Sobolev regularity, as for admissible smooth NS strong solutions there; no higher-norm bound uniform up to a hypothetical singular time is assumed. The physical fluid pressure is denoted π in this note, to distinguish it from the scalar p below. Use raw U=||u||₂², Z=||ω||₂²=||∇u||₂², A=||∇ω||₂², ν>0, P=∫ω·Sω, Y=P−νA=Z′/2, m=A/Z, c=Z/U, p=P/Z. Consider nonzero fluid states, so U,Z>0. S=symmetric part ∇u, Ω=antisymmetric part, H_p=∇²π. Define q=Sω, v=q−pω, V=||v||² and Σ=Σ_j(∂_j S)(∂_j ω).

## 1. Exact centered stretching dynamics

The full incompressible NS gradient and vorticity laws are

    D_t S=−S²−Ω²−H_p+νΔS,
    D_t ω=Sω+νΔω=q+νΔω.

Since Ωω=0 (antisymmetric velocity-gradient part acts by cross product with ω up to sign/convention), Ω²ω=0 as well. In D_t(Sω), the two S²ω terms cancel exactly, leaving

    D_t q=−H_pω+ν[(ΔS)ω+SΔω]
         =−H_pω+νΔq−2νΣ.

There is no sign assumption on the actual Hessian. Because ∫v·ω=P−pZ=0 and ||q||²=V+p²Z,

    D_t v=−H_pω−pv−(p²+p′)ω+νΔv−2νΣ.

Integrate v against this law, using incompressibility to remove material transport and integration by parts for full viscosity:

    V′+2pV+2ν||∇v||²=−2∫v·H_pω−4ν∫v·Σ.                 (1)

Define the actual signed pressure and viscous terms

    C_p=−∫ω·H_pω,
    C_ν=2ν∫q·Δω−2ν∫ω·Σ.

Differentiation of P=∫ω·q, using the same D_tq and D_tω, yields

    P′=||q||²+C_p+C_ν=V+p²Z+C_p+C_ν,
    p′=V/Z+p(νm−Y/Z)+(C_p+C_ν)/Z.                       (2)

These include all shared viscosity cross-terms; the pressure term is retained signed.

## 2. Actual moving source weight and no spurious activation

Let χ=UY/(ν Z²), b=1+f≥1, R=(χ−b)_+, and define

    ξ=R/χ=1−b/χ on χ>b;   ξ=0 otherwise.

The masked definition is essential. The literal positive part (1−b/χ)_+ is WRONG on χ<0 and undefined at χ=0. On the active/contact sector χ≥b≥1, p=νm+νcχ≥ν(m+c)>0, uniformly separated from zero on each nonzero compact smooth prefix. Thus define

    a0=U/(2ν pZ²), a=a0 ξ on the active sector; a=0 otherwise.

Use any locally smooth nonsingular extension of a0 equal to the displayed value near active/contact states; outside the mask its value is multiplied by zero and is immaterial. No division at p=0, χ≤0 or Y=0 is required. On the active sector, 2pa=R/Y.

For the log-energy clock s=log(U0/U), the already defined source I_b=∫(α−2)χR ds gives on physical time, with α=ZY′/(2Y²) on Y>0,

    T_α=Y′−4Y²/Z,
    I_b,t′= R T_α/Y = 2pa Y′−4RY/Z.                     (3)

Off the active mask the integrand is zero without evaluating α or dividing by Y. As Y′=P′−νA′, this includes every original signed contribution.

## 3. Shared physical cancellation before estimates

Multiply (1) by a and combine with (3), (2). The pressure terms combine exactly:

    2pa C_p−2a∫v·H_pω=−2a∫q·H_pω.

For viscosity, expand ∇v=∇q−p∇ω and apply ∫q·Δω=−∫∇q:∇ω. The mixed gradient and commutator terms combine as

    2pa C_ν−2νa||∇v||²−4νa∫v·Σ
       =−2νa||∇q||²−2νap²A−4νa∫q·Σ.                 (4)

In particular there is no leftover independent mixed bound obtained by adding the same negative cross term twice. Also 2pa||q||²−2paV=2p³aZ. Therefore the exact active signed equation (extended by zero off mask) is

    I_b,t′+a V′
       = 2p³aZ−4RY/Z−2νpa A′
         −2a∫q·H_pω−2νa||∇q||²−2νap²A−4νa∫q·Σ.      (5)

For the true time derivative of stored aV, the missing term is necessarily a′V on the right, not zero.

## 4. Exact derivative of weight and unresolved common alpha term

For locally AC b in physical time (equivalently log-energy clock on smooth compact prefixes), use a.e. derivative on the active mask:

    a0′/a0=−2νc−p′/p−4Y/Z,
    ξ′=(b/χ) T_α/Y−(b′+2νcb)/χ.

The latter follows directly from χ′/χ=T_α/Y−2νc. Inserting (2) gives

    a′V=−a(2νc+3Y/Z+νm)V
         −a V²/(pZ)−a V(C_p+C_ν)/(pZ)+a0 ξ′V.          (6)

The actual shared alpha contribution from the last term is

    T_couple=a0 V(b/χ) T_α/Y.

It couples to (3) with the same signed T_α, not an independent pressure or viscosity term. Where R>0 and T_α≠0, their formal ratio is

    T_couple / I_b,t′ = a0 V b/(χ R).

This quotient need not be bounded as χ↓b (R→0), so no global operation dividing by R is justified, and no θ<1 follows from the favorable pieces of (4) or (6) alone. At contact the masked original terms have finite one-sided coefficients on each smooth prefix; ξ is continuous through AC activation and its a.e. derivative on a level set is handled by the AC level-set chain rule. If b has BV jumps, define a by the same masked formula with the actual one-sided b values. Then a is locally BV and since V is continuous AC,

    d(aV)=aV′dt+V da^c+Σ_j V(t_j) Δa_j δ_(t_j).

I_b itself is an ordinary time integral and has no jump. The true stored derivative includes the full V Δa at a threshold jump and V da^c on continuous threshold variation. The physical time b′ formula in (6) describes its absolutely continuous part; any singular threshold contribution must remain in the Stieltjes ledger. No artificial reset or apparent source from dropped endpoint storage is used.

Equations (5)–(6) verify the centered physical rearrangement and isolate the actual additional signed coupling; the uniform control of this coupling together with pressure, higher-gradient A′, and remaining commutator terms along a full NS history is still missing. A cancellation at one state or a nonpositive explicit square does not prove a global integral or the previously identified independent feedback inequality. No new dissipation budget is allocated.

**GLOBAL REGULARITY — OPEN.**
