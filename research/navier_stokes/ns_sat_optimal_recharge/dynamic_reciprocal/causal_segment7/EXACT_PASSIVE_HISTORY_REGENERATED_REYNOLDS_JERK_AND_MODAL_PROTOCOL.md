# GENESIS / NS-SAT — actual passive history, regenerated Reynolds/Hessian jerk, exact modal protocol

**DOKAZANO:** exact shared material and Fourier identities for the inherited–regenerated pressure split, initial onset constraints, low-output double-divergence cancellation and a fixed-data alternative low-frequency estimate. Exact finite modal protocol for a same-history adversarial test. **OTVORENO:** actual cumulative high-output regenerated-self pressure, full signed jerk/covariance closure and global regularity. Neither J_E/A nor ¾D3 is spent.

This is additive to bab3d792cf7f91d8e5716b4bbccd7812e1d25b58 and 5caf34d8931e888c89636316952bdfaf9d88cc9f. Use the same one actual unforced NS solution u on each smooth R³ prefix, ν>0. All pressure multipliers and material derivatives act on this complete actual field. Periodic modal checks below are separate and do not imply R³ certificates.

## 1. Exact passive/history split and material gradient law

Define L=−Δ, Biot–Savart B=curl L^-1, full material diffusion operator ℒ=∂t+u·∇−νΔ, A=∇u, S=sym A. From t=0,

    ℒω_o=0, ω_o(0)=ω0,
    ω_r=ω−ω_o, ℒω_r=Sω, ω_r(0)=0.
    u_e=Bω_e, A_e=∇u_e  (e=o,r),  A=A_o+A_r.

Neither ω_o nor ω_r is assumed solenoidal; advection of vector components does not preserve that constraint. The reconstructed u_e ARE solenoidal by the curl multiplier; they sum to u. On the flat torus use zero mean velocity or track the conserved mean separately. In R³ use the homogeneous realization; actual split velocities have L² on smooth prefixes by Section 4. Set f_o=0,f_r=Sω,

    F_e=B f_e+[u·∇,B]ω_e.

Because the multiplier commutes with ∂t and Δ, the exact full component acceleration laws are

    ℒu_e=F_e,
    F_o+F_r=ℒu=−∇p,
    ℒ A_e=∇F_e−A_e A.

Here (A_e)_(ij)=∂_j u_(e,i). The last term follows from the material derivative/gradient commutator and involves the **total actual** A, not A_e alone. Thus the split velocities are not independently solving NS; neither term F_e may be silently substituted for the gradient of its assigned pressure piece.

## 2. Full pressure source/Hessian and the genuine shared cancellation

Let Q_oo=tr(A_o²), Q_or=2tr(A_o A_r), Q_rr=tr(A_r²), Q=ΣQ_j=tr(A²)=Lp. Let Hmult=∇² L^-1 and H_j=Hmult Q_j, so ΣH_j=H_p, the actual pressure Hessian.

Using exact product rule for ℒ (diffusion gives −2ν common gradient products),

    ℒ Q_ee = 2tr(A_e ∇F_e)−2tr(A_e² A)−2νΣ_l tr[(∂_l A_e)²],
        e=o,r,
    ℒ Q_or = 2tr(∇F_o A_r+A_o ∇F_r)
             −2tr(A_o A A_r+A_o A_r A)
             −4νΣ_l tr(∂_l A_o ∂_l A_r).

These are fully signed. Summing and using F_o+F_r=−∇p and cyclicity of trace gives the exact common cancellations

    ℒQ = −2tr(A H_p)−2tr(A³)−2νΣ_l tr[(∂_l A)²].

Equivalently D_t Q=−2tr(A³)−2tr(AH_p)+2νtr(A ΔA), with D_t=∂t+u·∇. This is the original full Poisson law; it includes deformation, rotation and the actual pressure interaction. The trace cubic global spatial divergence identity from PRESSURE-JERK-SOURCE-CAUSAL-DERIVATIVE.md remains valid, not a local sign for an individual split Hessian.

Apply actual Hessian multiplier:
    ℒH_j=Hmult(ℒQ_j)+[u·∇,Hmult]Q_j,
    D_t H_j=νΔH_j+the same right side.

Equivalently for the physical acceleration jerk from pressure piece p_j=L^-1 Q_j,
    j_j=D_t(−∇p_j)=−∇(p_j)_t−H_j u.
Both equations retain the actual transport commutator. Its Fourier symbol on a normalized torus,
    ([u·∇,Hmult]Q_j)hat(k)
       =iΣ_(p+q=k)(u_hat(p)·q)[M(q)−M(k)]Qhat_j(q),
    M(k)=−kkᵀ/|k|², M(0)=0,
shows exact cancellation of uniform translation (p=0). This does not sign the remaining nonlocal triads.

The same physics can be reconstructed by exact Reynolds tensor products. For e,f∈{o,r},
    ℒ(u_e⊗u_f)=F_e⊗u_f+u_e⊗F_f
                  −2νΣ_l ∂_l u_e⊗∂_l u_f.
Summing the four products gives the full physical
    ℒ(u⊗u)=−∇p⊗u−u⊗∇p−2νΣ_l ∂_l u⊗∂_l u.
In particular the individual commutator accelerations cancel only in the full sum; omitting the cross product destroys actual closure. This is an exact signed cancellation, not a dissipative payment.

## 3. Initial regenerated-pressure onset cannot be chosen freely

At the actual original start, ω_r=0, A_r=0. Let G0=∇B(S0ω0). The forced remainder equation gives (ω_r)_t(0)=S0ω0, (A_r)_t(0)=G0. Consequently, with no arbitrary late anchor,

    H_rr(0)=0, (H_rr)_t(0)=0,
    (H_rr)_(tt)(0)=2 Hmult tr(G0²),
    H_or(0)=0, (H_or)_t(0)=2 Hmult tr(A0 G0).

Since H_rr and its first time derivative vanish as spatial fields at t=0, D_t² H_rr(0)=(H_rr)_(tt)(0). Similarly the regenerated-self pressure acceleration and its material jerk both vanish at t=0; their next derivative contains the actual G0 quadratic. The second derivative and cross linear onset have no imposed sign. For one smooth history, a regenerated pressure already high at a late time must have been produced by these actual forced equations, not injected into the initial Fourier grid. A finite adversarial test that independently initializes ω_o,ω_r at a late state is not a test of this split.

## 4. Exact low-output cancellation and alternative paid low cutoff

For solenoidal u_e,u_f (regardless of separate div ω_e),
    tr(A_e A_f)=Σ_ij ∂_i∂_j(u_(e,j) u_(f,i)).
In Fourier lattice form p·u_e(p)=q·u_f(q)=0 yields
    Qhat_ef(k)=−Σ_(p+q=k)(k·u_e(p))(k·u_f(q))
for the unmultiplied bilinear source (multiply by 2 for or). Thus each separate pressure source has exact zero mean and a double output-frequency factor. This is genuine cancellation among derivative contractions before absolute estimates. The inherited–regenerated pressure split does not violate div-curl merely because the component vorticities have divergence. On R³ the L¹ velocity-product estimate below justifies this low-output identity distributionally.

From the already proved same-history forced remainder L¹ budget
    ||ω_r||₁≤∫||Sω||₁≤U0/(2sqrt(2)ν),
and ||ω_r||₂≤sqrt(Z)+sqrt(Z0), the reconstructed u_r has L²: for any R>0, unitary Fourier at c0=(2π)^(-3/2),
    ||u_r||₂² ≤4π c0² R ||ω_r||₁² +R^(-2)||ω_r||₂².
Optimizing at R³=2||ω_r||₂²/(4πc0²||ω_r||₁²) gives
    ||u_r||₂²≤C||ω_r||₁^(4/3)||ω_r||₂^(2/3), 
with C=3·2^(-2/3)(4π c0²)^(2/3), treating zero field separately. In particular on actual Z≥z0>0, U_r=||u_r||²≤C_data Z^(1/3), no future high norm. Because u_o=u−u_r, it too has L² on the prefix.

Let P_K be the same smooth compact output multiplier as independent_regenerated_self_low_output_pressure_gate.md. By the double output-frequency identity,
    ||P_K H_rr||∞ ≤ C_χ K⁵ U_r ≤ C_data K⁵ Z^(1/3)  on Z≥z0.
The companion true low-output bound C K³ Z remains valid; take their minimum **on the same source**, not two payments. The actual matched density weight has L¹ norm ≤3, so
    |z_rr,low| ≤ C_data min(K³ Z,K⁵ Z^(1/3))/(ν² c²), c=Z/U.
The existing cutoff K³≤a c gives |z_rr,low|≤C a U/ν². The alternative K⁵≤a' Z^(5/3)/U gives the same type of bound (dimensionful a,a' fixed for this history). One may choose the larger of these two actual cutoffs using the corresponding estimate; either integrates against ds=2νc dt via ∫U ds≤U0. No claim of universally strict improvement: near U→0 the former power of U may be stronger, and constants depend on data. This only pays the linear rr low-output contribution. It does not pay its derivative, unbounded coefficient times it, or high-output HH remainder. A moving K(t) needs actual multiplier derivative ∂_t P_K in any jerk/storage derivative of the filtered piece. Use fixed K for such a test or retain this term explicitly.

## 5. Frozen finite native NS-SAT/CERBERUS history protocol

Adapt the old frozen 8–128 support screen to **one** coupled actual periodic Galerkin history for each candidate, with same original u0,ν,ε, U0 and independent H^s norm cap declared in advance. Do not independently assign late ω_r. Integrate the actual u equation and passive ω_o using exactly the same u at every RK stage and the same dealiased numerical convention. Set ω_r=curl u−ω_o, independently evolve/check its forced equation under the declared discretization if desired. Preserve t=0, original hashes, full accepted state ancestry and time alignment across dt,dt/2,dt/4 and independent spatial resolution. Do not enforce div ω_o/r artificially. Periodic numerical evolution may be Galerkin-truncated; label it as such.

For exact instantaneous full PDE jets of a saved finite Fourier state (separate from its numerical trajectory derivative), use all generated modes. Write Taylor coefficients u_n, ω_(o,n) (derivative divided by n!), with original ω_(o,0)=curl u0; at later checkpoint use its **actual saved** ω_o, not curl u anew. For normalized lattice measure,

    u_(n+1)(k)=[−ν|k|² u_n(k)−iΠ_k Σ_(j=0)^n Σ_(p+q=k)
                  (u_j(p)·q)u_(n−j)(q)]/(n+1),
    ω_(o,n+1)(k)=[−ν|k|²ω_(o,n)(k)−iΣ_(j=0)^n Σ_(p+q=k)
                  (u_j(p)·q)ω_(o,n−j)(q)]/(n+1).
    ω_(r,n)=i k×u_n(k)−ω_(o,n).
    u_(e,n)(k)=i k×ω_(e,n)(k)/|k|², k≠0; A_(e,n),ij=i k_j u_(e,n),i.
    Q_(ee,n)=Σ_j tr(A_(e,j) A_(e,n−j)),
    Q_(or,n)=2Σ_j tr(A_(o,j) A_(r,n−j)),
    H_(e,n)=M(k) Qhat_(e,n)(k).

All bilinear products are full convolution including generated modes outside initial/saved support. At k=0 use exact zero mode identities; no division. Then H_t by first coefficients, H_tt by twice second coefficients; full material D_tH adds u·∇H and higher derivative commutators, and pressure acceleration jerk j_e=−∇p_e,t−H_e u. Check independent ℒQ_j and summed identity from Section 2; verify exact recombination of u and A, all Q and H, pressure jerk and their first derivatives. Distinguish a full instantaneous PDE derivative from the derivative of a truncated Galerkin path, with errors/tail noted. Full modal jets alone do not validate nonzero-time interval signs.

Matched physical source on the same entropy field is
    z_e_raw=−∫(b−C0)ω·H_e ω/(Z B_e),
    z_e=z_e_raw/(2ν² c²).
Differentiate numerator using full D_tω=Sω+νΔω, D_t(b−C0) and D_tH_e; incompressibility cancels integral transport. Include true denominator derivatives Z', B_e', c'; combine oo/or/rr **before** positive clipping or the weighted joint ledger. For receiving high-density mask ρ>aZ and output high regenerated-self Hrr,hi=(I−P_K)Hrr, declare actual spatial/output masks and cutoff motion; high output does not mean only high-high inputs. A piece restricted to the mask may be bounded with another ownership estimate, but mask derivative must be accounted if differentiated as storage. Preserve actual high-density, inherited self, cross-log and rr output order; no double debit.

For each frozen 8–128 candidate print declared finite support and actual generated sizes, physical initial norm/energy, χ,Y, raw K,C_p,B_e, z split, exact raw and normalized signed source, all objective margins of CERBERUS full ledger, actual Hrr,hi and material jerk terms, ξ derivative and joint source. Report sample values vs rigorous interval sign certificates separately; validate original time quadrature and dt/2,dt/4 agreement plus independent spatial controls at matching actual t. Finite support rational algebra can be exact; log-weighted integrals need rigorous interval quadrature if claiming proof. No floating optimizer failure is UNSAT. A finite SAT/UNSAT result is limited to the exact encoded finite grid with independently checked proof trace if used; no CDCL or no-CDCL claim without checking actual solver execution. No new run duplicated here; give this protocol to NEMESIS for existing same-history campaign.

**GLOBAL REGULARITY — OPEN.** Exact shared Reynolds/Hessian commutators and low-output cancellation are available, but full high-output regenerated pressure with temporal jerk/covariance and critical weighting is not yet a uniform cumulative bound.