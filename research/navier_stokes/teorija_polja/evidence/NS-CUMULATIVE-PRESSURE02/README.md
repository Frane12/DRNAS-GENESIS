# DRNAS CUMULATIVE-PRESSURE02: one signed pressure–viscosity pair

**Exact coupled identities and obstructions, no new DNS. The weighted D-clock and signed cumulative bound remain open.** Continue HANDOVER29 and CONTINUUM CERTIFICATE01. All continuum manipulations are on smooth unforced intervals, with sufficient Sobolev decay for spatial integration by parts; cutoffs retain the displayed fluxes. For periodic data flux integrals vanish. For a finite region they do not.

## Shared coefficient and two weighted divergence identities

Set s=|ω|², ξ=ω/|ω|, a=(ξ·Sξ)₊, A_ij=∂jω_i, ℓ=Δu=−curlω, J=2ξξᵀ−I (orthogonal reflection). Define W_j=∫s a^j, K=(W₃/2)^(1/3)/M^(4/3), w=(Z/M)^(4/3), X=wF₊, C_X=w 1_{F>0}/Z³, C_K=2K/(ZW₃). Use clipped K at zero as in HANDOVER29; use products with a as zero off their support. B=4ASω/s−ℓ on a>0. Here H_p=∇²p, V_P=2∫Δω·Sω+∫ω·ΔSω, D_f is the spatial integral of the joint Hessian of s a³ on (∂jω,∂jS). The common pressure weight of the two budgets is β=C_X+3C_K a².

For an arbitrary smooth spatial weight φ the two exact local formulas are

    φ Σ A_ij (∂j S_ik) ω_k
      = div(φ ASω − φ s ℓ/4) − ∇φ·ASω
        − φ Σ S_jk A_ij A_ki + (s/4)∇φ·ℓ,
    −φ ω·H_pω
      = div[−φ ω(ω·∇p) + φ s∇p/2]
        +(∇φ·ω)(ω·∇p)−(s/2)∇φ·∇p
        −(φs/2)Δp+φ(ω×ℓ)·∇p.

The first follows from ∂jS_ik=∂kS_ij+ antisymmetric vorticity derivatives or direct expansion, using div ω=0 and Δu=−curlω. The second follows by integrating the ω-directional pressure derivative and decomposing (ω·∇)ω=∇(s/2)+ω×ℓ. Both vector fluxes matter in cut-off domains. Insert −Δp=|S|²−s/2 and ∇β=6C_K a∇a. Integrated tensors are
V_P=∫[−2S:AAᵀ+4S:A²], and G_D=∫[−2S:A²+2S:AAᵀ−2S:AᵀA], so D′=G_D−2νL with L=||Δω||².

## Reflected completion in the full signed pair

Without sign choices on the named terms, the part ℘=−∫β ω·H_pω+νC_X V_P−νC_K D_f is exactly

    ℘ = ∫β[ (s/2)(|S|²−s/2)+(ω×ℓ)·∇p
               +ν(−2S:AAᵀ+4S:A²) ]
        +4ν C_K∫a³|A|²
        −6ν C_K∫s a|∇a−B/2−J∇p/(4ν)|²
        +(3ν C_K/2)∫s a|B+J∇p/(2ν)|².

This is the same β across pressure and viscosity, not estimates of unrelated absolute values. The pure pressure term in the completed positive square is 3 C_K/(8ν) ∫ s a|∇p|² because |J∇p|=|∇p|. Cross and B terms remain inside the same signed calculation. Nothing here gives automatic dominance or permission to drop the remaining term. The HANDOVER sum satisfies

    (X+6K)_τ+(2/3)w F₊²
      ≤ C_X[∫s(α₋²+V)−νG_D+2ν²L]+3C_K∫s a² V+℘,

where V=|(I−ξξᵀ)Sξ|², and extra record-normalization losses may be retained. Do not treat −2F² normalization as viscosity or suppress +2ν²L stock recovery. The clipped record-prefix criterion remains conditional. Projected solver states require their own derivative/projection correction.

## Adverse exact checks

Periodic pressure-bearing seed v=(sin z+ε cos y, cos z+sin x, cos x+ε sin(x+y)), pressure p=−ε sin y cos x+(2ε/3)cos(x+y)(cos z−sin z)−sin x cos z. At ε=1/2 and x=y=z=0, α=5/6, s=3/2, raw −ωH_pω=2/3>0 and local joint Hessian density −85/32 gives a positive viscous contribution to the cubic stock. On the same field the common-weight base pressure density is 1/3 and the integrated-form V_P tensor density 7/2; the raw V_P density is −19/4, differing by a divergence. The periodic mean P=1/16 and D=21/8 give H>0 at ν=.01. These are compatible same-state controls, not a sign claim for the integrated residual. Symbolic weighted pressure and mixed-Hessian flux checks also run with nonconstant φ on a pressure-bearing Beltrami seed.

For a genuine compact R³ local obstruction, choose the jet u=(−x/2−y/2+y²/2,x/2−y/2,z), so at 0, ω=e_z, α=1, ℓ=e_x and ω×ℓ=e_y. Curl a cutoff of the polynomial potential (for each homogeneous solenoidal u_d, use −x×u_d/(d+2)); all local jets are kept. Add a disjoint remote packet curl(ψ e_y) centered at ±Re_y. Its stress T=∫v⊗v is nonzero and Te_y=0. Cross velocity stresses vanish by disjoint support; the pressure Poisson sources add. The third derivative Newton kernel gives ∇p_v(0)=−3 tr(T)e_y/(4πR⁴)+O(R⁻⁵) for the packet at +Re_y, with reversed leading sign at −Re_y. Select R large, then scale packet amplitude: (ω×ℓ)·∇p at the origin has either arbitrarily large sign while all these local jets remain fixed. This is not a counterexample to a weighted integrated signed estimate.

## Why the remaining term is not closed

Hölder gives ∫s a|∇p|²≤W₃^(1/3)(∫s|∇p|³)^(2/3)≤C W₃^(1/3) Z^(2/3)D². Indeed ∥∇p∥_(9/2)≤C∥u∥_18∥∇u∥_6≤C Z^(1/3)D^(2/3). On active phases W₃^(1/3)≥νD/(2Z)^(2/3), so this route to bounding the positive reflected pressure contribution is at best controlled here by Cν⁻² w D/Z in energy clock: integrating asks for ∫w Ddt, not ∫Zdt. Inactive recharge is not covered even by that active reduction.

Attempting time integration by parts for the cross pressure term uses β(ω×ℓ)·∇p=(β/ν)(ω×D_tu)·∇p. Since the budget integrates dτ=Zdt, the boundary primitive is Z/ν ∫β(ω×u)·∇p, not the same expression without Z. Standard active Sobolev estimates only bound this boundary by O_ν(w Z), which permits exponential growth on dyadic records, not the needed O(N² log(N+1)) prefix cap. Derivatives of Zβ, ω and ∇p plus remaining inactive refeeding still require new work. No uniform signed bound is obtained by this rearrangement.

The local receipt contains exact symbolic and engine validation. GENESIS independently checks the monomial elimination, NEMESIS/NHC rejects the underestimated 1/3 pure-square coefficient at x=1/4, ν=p=1, and actual native CORE/NS-SAT checks the two finite sign catalogues. Those finite tests neither prove the pressure PDE identity by themselves nor imply continuum regularity.
