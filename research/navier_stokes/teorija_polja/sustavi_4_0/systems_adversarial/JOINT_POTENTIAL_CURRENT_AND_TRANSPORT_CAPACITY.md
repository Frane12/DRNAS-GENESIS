# Joint potential/current capacity and actual stretching production

Continuation of f18ad6b9 (pressure-potential difference), a241c5aa (common velocity stress) and 3aff9234 (the still-open signed upper). Full unforced incompressible R³ Navier–Stokes on regular prefixes; same u,p and full trace, all returns. No new energy store, no use of ¾D₃. GLOBAL REGULARITY OPEN.

## 1. Pressure potential is a common scalar projection of the SAME source that drives transport

Let T=u⊗u, T^o=T−|u|²I/3, and C=L^(-1)curl N, L=−Δ, N=−Π div(u⊗u) the actual solenoidal nonlinear acceleration. By T3 in a241c5aa, with ψ_u=M T^o=−p−|u|²/3,

    (2/3)||u||₄⁴ = (3/2)||ψ_u||₂²+2||C||₂²+||Π_plane T^o||₂².  (VC1)

All three terms are orthogonal Fourier projections of one quadratic tensor, not independently available reserves. The full actual pressure potential is p=−ψ_u−|u|²/3; its trace-related kinetic scalar is retained. The Bernoulli potential p+|u|²/2=−ψ_u+|u|²/6. These are decompositions of actual potentials, not two pressure fields.

Let f be any real square-integrable zero-mass current with legitimate pressure pairing. The exact signed pressure power W_f=⟨p,f⟩=Q_f(average p on positive current−average p on negative current) was derived in V5. Define W_f^o=W_f+⟨|u|²/3,f⟩=−⟨ψ_u,f⟩; the superscript now denotes only the axial projection contribution to the full power. It is not the whole W_f.

For a finite family of actual currents f_i, coefficients c_i, f_c=Σ c_i f_i, the joint inequality is

    (3/2)|Σ c_i W_i^o|²/||f_c||₂² + 2||C||₂² + ||Π_plane T^o||₂²
       ≤ (2/3)||u||₄⁴.                              (VC2)

If f_c=0 the corresponding pairing is zero and the quotient is omitted. This is simply Cauchy in the SAME pressure scalar in VC1. The actual current Gram ||f_c||² includes all cross terms. No inverse Gram bound at a change of rank is needed.

Now α=P/X, X=||ω||₂², w=ω/√X, d=ν(Δ+K)w. The exact energy-neutral T1 gives −⟨d,C⟩=ν√X α, so for D=||d||²>0 we have

    (3/2)|W_f^o|²/||f||₂² + 2ν² X α²/D + ||Π_plane T^o||₂²
       ≤ (2/3)||u||₄⁴.                              (VC3)

At D=0 α=0 and the transport quotient is taken as zero; retain the true C if known. This is the exact competition sought: the actual nonlinear production restricts the available compatible pressure-potential work on every actual current. In particular with U₄=||u||₄²,

    W_f ≤ −⟨|u|²/3,f⟩
         +||f||₂[ (4/9)U₄²−(4/3)||C||₂²
                           −(2/3)||Π_plane T^o||₂² ]^(1/2).  (VC4)

The radicand is exactly ||ψ_u||², hence nonnegative. It can be bounded above by using the lower bound on ||C||² in VC3. For U₄>0, concavity of the square root gives the transparent reduction relative to incorrectly maximizing the axial pressure part alone:

    W_f ≤ −⟨|u|²/3,f⟩ + (2/3)U₄||f||₂
                  − (||C||₂²/U₄)||f||₂
                  − (||Π_plane T^o||₂²/(2 U₄))||f||₂. (VC5)

These last two terms are an upper-capacity reduction, not a second actual energy loss. They cannot be stacked onto D9 as additional dissipations. If the current vanishes, there is no corresponding pressure work.

## 2. Use exactly the full pressure-Hessian receiver of the previous signed upper

The relevant pressure work in the normalized shape identity is p_w=−⟨H,w⊗w⟩, H=∇²p, not just an arbitrary current. Choose the exact signed current

    f_w=−div div(w⊗w)=−tr((∇w)²),
    p_w=⟨p,f_w⟩.                                   (VC6)

The equality uses div w=0 and full integration by parts. It is a zero-mass scalar source, but NOT physical mass flow crossing a material boundary. It is the exact pressure-potential current of the vortex geometry probe. VC4–VC5 now apply to the very p_w in the exact identity

    ℛ = ||r||²+p_w−α²/2+2νc_comp−2||d||².

Thus there is an alternative independent upper to U7 that retains the signed kinetic trace −⟨|u|²/3,f_w⟩ and links the pressure receiver to the actual transport projection. The negative-square version U7 and this exact receiver version are two descriptions of the same ℛ, not additive ledgers.

For four smooth active/material weights χ_i as earlier, set f_w,i=−divdiv(χ_i w⊗w). Their sum is f_w, and ⟨p,f_w,i⟩=−⟨H,χ_i w⊗w⟩ exactly. ALL mask derivatives are in the current. No sharp-region L² estimate is claimed: for characteristic masks interpret distributionally or use genuine smooth partitions and controlled convergence. VC2 applies simultaneously to the four smooth current tests. The physical zone power current is instead f_i=u·∇χ_i. Both may be included in the same family of pressure tests but must not be identified.

The potential-current history also retains recruitment explicitly. For any smooth χ_i with appropriate finite integrals, since f_i=D_tχ_i−∂tχ_i,

    W_i=⟨p,D_tχ_i⟩ +⟨p_t,χ_i⟩−d/dt⟨p,χ_i⟩.    (VC7)

For materially frozen χ_i the first term vanishes. For the four products of a transported material marker M and active indicator C, D_tM=0 but D_tC need not vanish; the membership terms are precisely the changes between retained/recruited/escaped/other groups, summing to zero. The p_t in VC7 is the actual tangent 2 L^(-1) div(A u_t) of V9. The derivative of the potential integral is not an independent pressure storage. For an unbounded complement use finite paired differences or cutoff/limits when absolute integrability of ⟨p,χ_i⟩ is unavailable. The original signed work always sums to zero over the complete partition.

## 3. Uniform strict pressure-capacity reduction at the SAME productive times in A

Use the genuine rescaled A records of C5–C7 and T6. Tildefields are the actual NS fields in the natural record scale ℓ_i=ν²/R_i, h_i=ν³/R_i², viscosity 1. On the common subset E_good of C7, measure ≥e_M/2 in rescaled time,

    αtilde≥a_M,  Xtilde∈[2/L_M,4],
    ||ΔΩ||₂²≤B_*,  ||Otilde_perp||₂≥κ_M.

The actual Dtilde=||dtilde||²≤||ΔΩ||²/Xtilde≤L_M B_*/2 there. By T2, with λ=||Ctilde||²/Xtilde (scale invariant),

    λ≥λ_min=2 a_M²/(L_M B_*)>0
     on the very same E_good.                       (VC8)

If B_* vanishes, the required positive α is impossible. From the actual heat-history bound T6, ||Utilde||₄⁴≤C_u(M)^4 at all sufficiently late records. Thus each E_good satisfies

    3||Ctilde||₂²/||Utilde||₄⁴ ≥ ε_M,
    ε_M=min(1/2, 6λ_min/[L_M C_u(M)^4])>0.

By VC1, for every actual rescaled current on these times,

    |W_f^o| ≤ (2/3)√(1−ε_M)||Utilde||₄²||f||₂.      (VC9)

This is a strict upper reduction of the pressure-potential axial capacity on the SAME productive subset where the incompatible-vortex and spectral deficits were proved. It does not assume nonzero current: in that case the inequality is trivial. If the real current is nontrivial, the available pressure cap is strictly lower than its independent axial maximum. The full pressure includes the signed kinetic trace correction in VC4. No universal sign or positive lower on a particular regional current is assumed, and the actual pressure cap may increase in other times.

## 4. A genuinely joint cumulative capacity inequality, with the original receiver weights

On a block from s_j (the true final-upcross anchor) to t=t_(j+L), use the same normalized fields on each record i and integrate dτ=dr/h_i. Denote summation of integrals over those actual partial/full rescaled intervals by ∬. For the actual pressure work in ℛ, the original time kernel becomes a_i(r)=(t−r)/h_i because p_w and α² have rate-squared units. Let the following use f=f_w in normalized variables or any of the actual pressure-current tests with the appropriate normalized units:

    P_ax=∬ a_i W_f^o dτ,
    F_test=∬ a_i² ||f||₂² dτ,
    A_prod=∬ αtilde dτ,
    D_X=∬ Dtilde/Xtilde dτ,
    Plane=∬||Π_plane(Utilde⊗Utilde)^o||₂² dτ,
    Credit=∬||Utilde||₄⁴ dτ.

All signed contributions are taken before squaring P_ax and A_prod. We put a_i on the pressure *test* rather than altering the physical source capacity. The transport pairing αtilde=−⟨dtilde,Ctilde⟩/√Xtilde is unweighted, matching the actual signed log identity. There is no assumption of positive α at every time or that the pressure work occurs at the same instant as its maximum. Apply space-time Cauchy to the two orthogonal channels and integrate VC1 exactly:

    (3/2) P_ax²/F_test + 2 A_prod²/D_X + Plane
          ≤ (2/3) Credit.                           (VC10)

Zero denominator cases carry zero corresponding pairing. This uses the same physical time intervals, but the pressure test includes the required original terminal kernel. For multiple current tests apply the same inequality to any actual linear combination, with the full block test Gram. It is not legitimate to maximize each current separately.

On a hypothetical A path, the true signed integral on every complete record gives ∫αtilde=l+β≥l+b_M, l=(log2)/2. The incomplete first record starting at s_j contributes nonnegatively since X(s_j)≤2R_j at its final upcross and ∫K≥0. Thus

    A_prod≥(L−1)(l+b_M).
    D_X≤(L_M²/4) B_M^sharp L=:D_X,M L

by C5, since Dtilde/Xtilde≤||ΔΩ||²/Xtilde². This yields an independent **linear deduction from the pressure axial source budget**:

    (3/2) P_ax²/F_test + Plane
       ≤ (2/3) Credit
          − [2(l+b_M)²/D_X,M] (L−1)²/L.             (VC11)

This is the actual cumulative joint capacity, not an upper obtained from the desired total regularity inequality. In particular the necessary stretching continuously takes a positive share of the same quadratic stress source. The credit itself is a measured, scale-dependent source norm, not the ordinary kinetic energy. We have Credit≤H_time C_u^4 L; the coefficient is not known to be sufficiently small.

For f_w, F_test also has an independent finite O_M(L) bound from the true past derivative estimates. Brief verification: in fixed normalized viscosity-one units let Y=||∇²U||², B=||∇³U||², B₄=||∇⁴U||². Differentiating three spatial derivatives and pairing with ∇³U cancels the top transport term; remaining terms are controlled by C∫|∇U||∇³U|²+C∫|∇²U|²|∇³U|. Hölder 3,3,3 and interpolation give first ≤C||∇U||₃ B^(1/2)B₄^(1/2), second ≤C Y^(1/2)B^(3/4)B₄^(1/4); Young gives B'+B₄≤C_M B since X,Y bounded. The previous record's C5 integral of B (scaled to current units, fixed factors of 2) and its positive minimum duration allow a real past point of bounded B. Gronwall over the finite previous-plus-current interval then bounds B uniformly. Therefore ||f_w||₂≤||∇w||₄²≤C_S^(3/2)||∇w||₂^(1/2)||∇²w||₂^(3/2) is bounded at all late normalized times. Since a_i≤H_time, F_test=O_M(L). This yields an explicit independent O_M(L) upper on the axial pressure response WITH the strictly lower available stress share from VC11. We have not proved the needed sharp coefficient after including the signed kinetic trace and remaining geometric work.

## 5. NEMESIS: actual full archived fields, no altered dynamics

Use the four original periodic trigonometric full fields as in a241c5aa, padded above 4K. Recompute the true pressure and vortex-current f_w, verify p_w against the independent Hessian contraction, and measure the actual axial residual. Torus averages and separate zero Fourier mode of T^o are retained; they are not R³ Sobolev constants or proof of a terminal trajectory.

| Field | full p_w | W_f^o (axial signed) | isolated axial cap | shared axial cap | cap ratio |
|---|---:|---:|---:|---:|---:|
| n80half/initial.f64 | -89.3658 | 2941.39 | 14276.4 | 7391.89 | 0.51777 |
| n80half/record_1.f64 | -7870.28 | -8500.38 | 37713.1 | 23185.9 | 0.614797 |
| n96/record_1.f64 | -7867.71 | -8512.68 | 37952.9 | 23331.4 | 0.614745 |
| n96/end.f64 | -9127.11 | -10167.7 | 55232.9 | 33167.2 | 0.600497 |

Max abs full pressure current vs Hessian 3.64e-12; max abs axial residual vs independent stress projection 3.64e-12; max cap closure 5.09e-11. The actual pressure and transport capacities obey the joint constraint (including the separate torus zero-mode).

On the actual first record the axial cap is only about 61.5% of the isolated pressure-maximum norm expression. Its fraction is HIGHER than the initial 51.8%, consistent with the previously measured decrease in transport share. Yet the actual signed axial pressure work turns from positive to strongly negative; the true full p_w becomes strongly negative too. This is the concrete distinction between available potential capacity and actual signed current response. A larger available pressure fraction does not imply a favorable current. The N96 warning remains REFINE.

DOKAZANO: VC1–VC11 under scope, strict shared axial cap at the same productive A times and independent cumulative transport allocation from the actual source. NUMERIČKI: four actual instantaneous diagnostics. OPEN: independent upper of the *full* signed pressure + geometric compensation below the required threshold in U9/D11, including the kinetic trace term. The pressure projection cap is not a new loss, and does not alone imply regularity for A or B. ¾D₃ untouched.
