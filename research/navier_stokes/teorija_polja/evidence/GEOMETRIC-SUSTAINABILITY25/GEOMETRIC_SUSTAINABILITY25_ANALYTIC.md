# GEOMETRIC-SUSTAINABILITY25: cubic positive alignment stock

**Status:** exact smooth whole-space identities and conditional continuation criterion. The physical residual estimate is open. No DNS or SAT is needed for the two local polynomial controls below.

For unforced incompressible NS, write r=|ω|, ξ=ω/r on r>0, S=sym∇u, α=ξ·Sξ, E=||u||²/2, Z=||ω||²/2, P=∫r²α, D=||∇ω||², H=P−νD, F=H/Z² and dτ=Z dt. Then E'=-2νZ and Z'=H. Nonzero smooth solutions have Z>0 on the interval considered; if Z reaches zero, then u=0 in finite energy and uniqueness continues zero.

## Exact material and viscous budgets

Use D_t=∂t+u·∇. D_tω=Sω+νΔω and D_tS=−S²−Ω²−∇²p+νΔS, with Ω=antisym ∇u and Ωω=0. Pressure satisfies −Δp=tr((∇u)²)=|S|²−r²/2. For r>0, D_tr=αr+ν(Δr−r|∇ξ|²) and D_tξ=P⊥Sξ+ν(Δξ+|∇ξ|²ξ+2∇log r·∇ξ). Hence
D_tα=−α²+|P⊥Sξ|²−ξ·∇²p ξ+ν[ξ·ΔS ξ+2(Sξ)·(Δξ+|∇ξ|²ξ+2∇log r·∇ξ)].
Equivalently (D_t−νΔ)α has viscous bracket
2(Sξ)·(|∇ξ|²ξ+2∇log r·∇ξ)−4 Σ_j (∂jξ)·(∂jS)ξ−2 Σ_j(∂jξ)·S∂jξ.
Removing the Laplace term from α does not remove diffusion of alignment stock or allow the remaining signs to be inferred.

Set f(ω,S)=(ω·Sω)_+³/|ω|⁴ when ω≠0 and f(0,S)=0. Thus W₃=∫f, and W₄=∫r²α_+⁴. f is locally C^{1,1} in (ω,S); near ω=0 its ω-gradient is O(r), its S-gradient O(r²), and its second derivatives are locally bounded away from zero and a.e. across zero. This follows by degree-two homogeneity in ω and the C² angular function given by the cubic positive part. On the spatial zero set ∂jω=0 a.e. and derivatives in pure S directions vanish there, so set the viscous integrand to zero there. This formulation avoids introducing a surface source from a choice of ξ at zero. Under smooth decay/integrability, integrate by parts (or use cutoffs):
    
    W₃' = −W₄ + 3 I − ν D_f,
    I = ∫ r²α_+² (|P⊥Sξ|²−ξ·∇²p ξ),
    D_f = ∫ Σ_j Hess_(ω,S) f[(∂jω,∂jS),(∂jω,∂jS)].

Proof: inviscid ∂ along material trajectories of q=ω·Sω is |Sω|²−ω·∇²p ω, and that of r² is 2q. Applying chain rule to q_+³/(r²)² gives −r²α_+⁴ + 3r²α_+²(turn−pressure). Joint diffusion gives νΔf minus ν times its directional Hessian, and transport/diffusive flux vanish upon whole-space integration. In a moving subset they do not vanish: add ∫∂V[f(v_b−u)·n+ν∂_n f]. −W₄ is the net loss after vorticity amplification has paid back 2 of the 3 copies of −α²; it is not an assumption that pressure, turning or viscosity help.

## Coercivity at the critical normalized power

Let m_j=W_j/(2Z). For K=m₃^(1/3)/Z the exact identity where W₃>0 is
K_τ = −m₄/(3Z²m₃^(2/3)) − (4/3) F K + R,
with R=(3I−νD_f)/(6Z³m₃^(2/3)).
By Hölder, m₄≥m₃^(4/3), and P_+≤2Z m₃^(1/3), hence F_+≤2K. Consequently
K_τ + F_+²/12 ≤ R + (4/3)F_-K.
For the requested F_++K inequality one adds 1_{F>0}[(P'−νD')/Z³−2F²] to the right; it is not necessary to control this extra term if the stock alone supplies the integrated coercivity.

A stronger renewal-safe version avoids artificial normalization gain during falling enstrophy. Set M(t)=max_{s≤t} Z(s), K_*=(W₃/2)^(1/3) M^(−4/3). This uses the running record only to normalize the present physical stock, with no reset or measured response kernel. For W₃>0,
    
    (K_*)_τ = −K_* W₄/(3Z W₃) − (4/3)(log M)_τ K_* + ℛ_*,
    ℛ_* = K_*(3I−νD_f)/(3Z W₃).
    (K_*)_τ + (F_+²/12)(Z/M)^(4/3) ≤ ℛ_*.
    
Indeed W₄≥W₃^(4/3)/(2Z)^(1/3), so the loss is at least K_*²(M/Z)^(4/3)/3. Also F_+≤2K_*(M/Z)^(4/3). For full rigor near zero, use (K_*−δ)_+, integrate with RHS 1_{K_*>δ}ℛ_*; the clipped function is locally absolutely continuous and F_+=0 wherever W₃=0. If for a possible finite endpoint the signed physical prefixes ∫₀^τ 1_{K_*>δ}ℛ_* dσ are uniformly bounded above independently of δ>0 and τ, monotone convergence gives a finite integral of weighted F_+². On advancing enstrophy records M=Z and (log M)_τ=F_+ a.e.; off records the log-record derivative is zero. Therefore
[log(M/Z₀)]² ≤ τ ∫ F_+²(Z/M)^(4/3) dτ,
and finite clock (≤E₀/(2ν)) bounds the record, giving standard H¹ continuation. This is a sufficient signed integrated physical-residual target, not a proof of its estimate. Pressure/deformation can supply fresh positive alignment during refeeding; inactive intervals are not discarded in this physical RHS. No control of full unweighted J+ is asserted by this criterion alone.

## Exact controls and scale

At the origin take u=(-x/2−y/2,x/2−y/2,z), so ω=e_z, S=diag(-1/2,-1/2,1) and α=1. Add u_z=y²/2. The only nonzero joint spatial jet is along y, with δω=e_x and δS_yz=δS_zy=1/2. Along this straight joint direction, f(s)=(1−s²/2)³/(1+s²)²; its second derivative is −7. So −νD_f has positive local density +7ν. Instead at the original affine jet add ∇φ with harmonic φ=(z³−3zx²)/6. Now ∂jω=0 and ∂jS_zz=δ_jz; the relevant f(s)=(1+s)³ has f''(0)=6 and the viscous density is −6ν. Each polynomial velocity is incompressible and compactifies exactly near the origin by taking curl of a cutoff vector potential; for a solenoidal homogeneous polynomial u_d its potential is −x×u_d/(d+2). These are local signs, not integral sign claims. The earlier remote disjoint packet controls can independently change the ξ-projected pressure Hessian with either sign, without changing these finite local jets. The physical geometric residual cannot be discarded based solely on local favorable α and its immediate gradients.

Under fixed-ν NS scaling u_λ=λu(λx,λ²t), W₃ scales λ⁷, W₄ and 3I−νD_f as λ⁹, M and Z as λ, K_* and F as λ, ℛ_* and F² as λ² and τ as λ⁻¹. Thus the loss has the correct normalized degree; neither instantaneous sign nor a same-flow signed cumulative estimate follows from scaling. Verify any numerical version with full unprojected pressure/derivative terms and a signed cumulative residual prefix, not merely a τ endpoint or asynchronous comparison of two peaks.
