# Axial causal response: two distinct signed instantaneous and cumulative ratios
26 Dec 2026. Preserve each numerical trajectory from its OWN native history; no physical reset, no assumption ratio reaches 1. This note gives exact general pair calculus and numeric dense prefix (not a continuum or master R_rem bound).

## 1. Longitudinal compression response
Actual material pair y=ρ n, d=δu, q=n·d, z=P⊥d, b=−q/ρ, a=a_p+a_ν=−∇p+νΔu at endpoints, F_g=δa_g, J_g=δD_t a_g. Dρ=q, Dn=z/ρ.
Define actual opposing longitudinal reaction R_g=n·F_g/ρ (g=p,ν), R=R_p+R_ν, radial self source F_b=b², separate angular term A_b=−|z|²/ρ². The exact already audited law
 b′=F_b−R+A_b.
For F_b>0 define r_b=R/F_b, signed (positive means opposition, not necessarily net braking), r_{b,p}=R_p/F_b and r_{b,ν}=R_ν/F_b. Keep individual pressure/viscosity until summing; if signs differ, report signed total and separate positive opposing and negative feeding variations. At b=0 retain undivided source budget; do not divide by zero. No division by angle or |z| occurs.
Full derivative:
 R_g′=b R_g+(z·F_g)/ρ²+n·J_g/ρ,
 A_b′=−2z·(F_p+F_ν)/ρ²−4b|z|²/ρ²,
 b″=2bb′−R′+A_b′
 =3bb′−b³−n·(J_p+J_ν)/ρ−3z·(F_p+F_ν)/ρ²−3b|z|²/ρ².
Full actual material jerk D_t a_p=−∇D_t p+Gᵀ∇p, D_t a_ν=ν[Δa−C u], C f=(Δu)·∇f+2Σ_i∂i u·∇∂i f; −ΔD_t p=2tr(G D_tG)−C p, D_tG=−G²−∇²p+νΔG. These are the full pressure Poisson and deformation dynamics, not independent forcings.
Hence exact ratio derivative r_b′=(R′ b²−R 2bb′)/b⁴. Equivalent decomposition
 r_b′=[2bb′(1−r_b)+A_b′−b″]/b².
On exact axis z=0:
 r_b=1−b′/b²; r_b′=2(b′)²/b³−b″/b² for b≠0.
Pressure/viscous effectiveness derivative split r_b′=R_p′/b²+R_ν′/b²−2r_b b′/b. On axis R_g′=F_long,g′/ρ +b R_g, so the actual pressure jerk, viscosity jerk and geometric dilution/strengthening enter separately. If b>0, b′>0, b″<0 then longitudinal opposing ratio grows, but nothing here forces it ever reach 1.

## 2. Cumulative ratio is a signed weighted average (not additive new energy)
Fix reference t_* at actual raw scalar pressure crossing (distinct from longitudinal pressure sign; the latter can oppose before t_*). Let I_b=∫_{t_*}^t b², J_b=∫R, C_b=J_b/I_b where I_b>0.
 C_b′=(R I_b−J_b b²)/I_b² = (b²/I_b)(r_b−C_b) when b≠0.
 J_b=I_b+∫A_b−[b(t)−b(t_*)].
Thus on axis C_b=1−Δb/I_b exactly. Positive and negative individual R_g account separately as variations, but signed net J_b is the quantity in b budget. No inference of a future crossing or proof of a forced response.

## 3. Actual critical scalar pair stock (NOT homogeneous h or whole spatial R_rem)
Current NEMESIS solver uses h(u)=m(|u|)u, m(r)=r²/(r+CAP), CAP=1; K=κ I+3nnᵀ, κ=1/4; H_h=δh, B=H_hᵀK d, S=B/ρ³. In particular do not replace this actual excess map with |u|u used in a separate homogeneous scalar theorem. Define raw B pressure/viscous productions
 P_B=δ(Dh(u)a_p)ᵀK d+H_hᵀK F_p, V_B analogously.
 A_B=H_hᵀK′d, K′=3(n′nᵀ+n n′ᵀ), B′=P_B+V_B+A_B.
 Then P_S=P_B/ρ³, V_S=V_B/ρ³, A_S=A_B/ρ³, F_S=3bS; exact S′=F_S+P_S+V_S+A_S. Define R_S=−(P_S+V_S), r_S=R_S/F_S where F_S>0. Keep A_S independently; on exact axis A_S=0. Longitudinal r_b and critical r_S are different physical responses even on the same pair; only the critical one has this speed map and cubic radius weight.
For exact derivative use material endpoints and true pressure and viscosity jerk; for g=p,ν set H_g=δ(Dh a_g), F_g=δa_g, J_g=δD_t a_g. Then
 B_g′=δ(D²h[a,a_g]+Dh D_t a_g)ᵀK d
      +H_gᵀK′d+H_gᵀK F
      +δ(Dh a)ᵀK F_g+H_hᵀK′F_g+H_hᵀK J_g.
This differentiates RAW production B_g itself. For the actual cap map, m′=1−CAP²/(r+CAP)², m″=2CAP²/(r+CAP)³, n_u=u/r for r>0,
 D²h(u)[a,c]=m′[(n_u·a)c+(n_u·c)a]
 +[m″(n_u·a)(n_u·c)+(m′/r)(a·c−(n_u·a)(n_u·c))]u.
Continuous extension D²h(0)=0 since CAP>0. No singular angular division; norm u=0 handled by extension.
 R_S′=3b R_S−(P_B′+V_B′)/ρ³,
 F_S′=3b′S+3bS′,
 r_S′=(R_S′F_S−R_S F_S′)/F_S².
On bB≠0 the common radius cancels exactly in instantaneous ratio:
 r_S=−(P_B+V_B)/(3bB),
 r_S′=−(P_B′+V_B′)/(3bB)−r_S(b′/b+B′/B).
The factors ρ^-3 do NOT cancel in cumulative time integrals. This separates genuine raw force derivative from geometric weight. On axis B′/B=−3b r_S and (log S)′=3b(1−r_S) (on positive B,S); it explains how raw velocity-weighted B can discharge while S still rises by compression. No inference that r_S reaches 1.
For general signs let I_S=∫(F_S)_+, I_S^- =∫(−F_S)_+, J_S=∫R_S signed, C_S=J_S/I_S if I_S>0. Then
 ΔS=I_S−I_S^-−J_S+∫A_S,
 C_S′=(R_S I_S−J_S(F_S)_+)/I_S².
Only on F_S>0 can express derivative as weighted average of instantaneous ratio. Record separate pressure/viscosity opposing variations (−P_S)_+, (−V_S)_+, and feeding variations, never count their negatives twice. On exact compressing axis I_S^-=0,A_S=0, C_S=1−ΔS/I_S.
At b=0, B=0 or zero integral, do not report a finite ratio; exact undivided identities remain. All these relations are kinematic/material identities for full NS, not unweighted global residual bounds.

## 4. Actual existing dense three-branch prefixes
Use verified native traces 51840558588, original rawPressure crossing numerical interpolation in each branch (not certified event). For prefix integration, linearly interpolate each rate to its own estimated crossing t_*, then trapezoids in that branch; no mixing, no claimed exact integration. Companion JSON retains raw derived numbers, signed per-component cumulative and secant ratio derivatives. Important: rawPressure zero is not necessarily at zero critical pressure under separate interpolations of raw and ρ^-3-weighted values; tiny interpolation differences retained rather than forced cancellation. New continuation from own endpoints 51854136574 inherits the corresponding own cumulative prefix.
N192 half/quarter at .592: r_b=.3351574772, cumulative .33218827865; r_S=.00787164568, cumulative .00453219779. N224 terminal .58925: r_b=.3306491323, cumulative .3299261290; r_S=.00279060659, cumulative .00197684065. All are opposing, none near unity in observed slices, not directly comparable in time without matching times. N192 endpoint secants r_b slope ~1.63403, r_S slope ~1.84264 in last sampled interval; these are numerical differences, not exact material slopes. Maximum signed b quadrature defect 2.13e−9 and S quadrature defect 2.78e−7 over these interpolated prefixes. 
The raw-pressure event .58837211 (numeric) is DIFFERENT from earlier rawRate crossing [.587625,.58775]; longitudinal pressure already opposing there. Separate prefix from first accepted negative P sample .588375 was documented 5beb97..., no retroactive reclassification. New full material b″/relative jerk and actual critical ratio derivative require endpoint vector jets; reconstruct from full existing saved quantities or actual spectral field, never infer from b″ alone. Agent independent implementation replays rawPressure′ on earlier full jets before claiming new values. 
This is a local pair proxy (finite periodic full solver), not spatially integrated matched R_rem. Any continuum statement requires uniform actual error from original t=0. Existing adaptive certificate still below event, no reset, ¾D3 whole.
