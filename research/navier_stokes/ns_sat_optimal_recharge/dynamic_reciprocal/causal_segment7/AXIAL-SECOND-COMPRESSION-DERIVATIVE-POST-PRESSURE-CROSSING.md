# Exact general second compression derivative and signed axial post-pressure history

Retain previous general chord law f8051... and exact axis symmetry. Material endpoints y=ρn, ρ>0; d=δu,q=n·d,v=(I−nnᵀ)d, k=|v|², F=δa, J=δ D_t a, a=−∇p+νΔu; b=−q/ρ. Dρ=q, Dn=v/ρ, Dq=n·F+k/ρ, Dk=2v·F−2qk/ρ. Then
b'=b²−n·F/ρ−k/ρ²,
q''=n·J+v·F/ρ+k'/ρ−qk/ρ²,
**b''=3bb'−b³−n·J/ρ−3v·F/ρ²−3b k/ρ².**
No transverse denominator, no arbitrary independent pressure terms. On true reflection axial path v=0, b''=3bb'−b³−(F_p'+F_ν')/ρ, F_g=n·δa_g, and b'=b²−(F_p+Fν)/ρ. Companion 512 exact rational checks are algebraic, not PDE realization. The underlying full axial invariant symmetry and actual positive H/pressure witnesses already established.

## Full material longitudinal pressure derivative
For G=∇u with G_ij=∂j u_i, a_p=−∇p:
D_t a_p=−∇D_t p+Gᵀ∇p,
F_p'=(v/ρ)·δa_p+n·δD_t a_p.
a_ν=νΔu: D_t aν=ν[Δa−C u], C f=(Δu)·∇f+2∑∂i u·∇∂i f, Fν' likewise. Pressure Poisson q_p=tr G², −Δp=q_p, D_tG=−G²−∇²p+νΔG:
−Δ D_t p = 2tr(G D_tG)−C p.
Use physical Poisson gauge: gradient determined on periodic or decaying R³; no assigned pressure. This includes exact material advection commutators.
For K=∇²p, D_t K_ij=∂ij D_t p−(∂i u_l)K_lj−(∂j u_l)K_il−(∂ij u_l)∂l p. For straight chord Xθ=Y+θρn at fixed θ, velocity Wθ=(1−θ)u(Y)+θu(X); actual chord derivative not D_t alone:
d/dt ⟨K_nn⟩=⟨ nᵀ[D_t K+(Wθ−u(Xθ))·∇K]n ⟩+2(Dn)·⟨K n⟩.
Equivalent exact endpoint identity ⟨K_nn⟩=−F_p/ρ implies its derivative −F_p'/ρ+b⟨K_nn⟩. This preserves full pressure transport and actual nonmaterial interior mismatch. On axis angle term vanishes, but mismatch generally does not. No separate pressure sign assumed.

## Actual independent dense axial controls post raw pressure crossing
Read native run 51840558588 results archived 0203aa465d37991a68a3b84cacbdecd228fe644d. At first negative raw-pressure accepted t=.588375, same original material pair, N192 quarter continues to .592. Distinguish raw pressure B_p production from F_p longitudinal acceleration. b=1.29414156335→1.29820869845, b′=1.12344595647→1.12048956997; F_p=.492774177606→.502530998159 positive, hence longitudinal pressure opposes b' even while b remains increasing. Trapezoid b budget: +.00609026716 self b², −.00201067706 pressure/ρ, −.00001245274 viscosity/ρ. Actual Δb=.00406713510, signed quadrature defect −2.264e−9. At .588375, unequal-step centered secant b''≈−.81349306 decomposes +2.19426294 self (3bb′−b³), −3.00691610 longitudinal pressure jerk/ρ, −.00083817642 viscous jerk/ρ, secant defect −1.72e−6. At .5915 secant≈−.81709528. These are secant evaluations of exact identity from accepted actual fields; not exact full spectral jerk snapshots or rigorous continuous derivative bounds. Spatial N224 common prefix through .58925 confirms signs, at .588375 b'' secant≈−.81350370, self+2.19426244, pressure−3.00692571, visc−.0008399342. Temporal half vs quarter agree to displayed precision. Both pressure response and curvature slow growth, not mandatory reversal.
S=B/ρ³, S'=Pcrit+Vcrit+Acrit+3bS. Over .588375→.592 Scrit grows +.30661546651 even while raw B falls −.00100693824. Signed pressure −.00103902265, viscosity −.00035777045, radial +.30801249394, angular negligible. Sum+.30661570084, quadrature defect −2.343e−7. N224 .588375→.58925 common prefix ΔS=.07371785410, weighted pressure−.00006043272, visc−.00008578442, radial+.07386407764, defect−6.41e−9. These are actual finite local pair proxies, not spatially integrated matched global R_rem. Terminal stock is endpoint, not counted again as production.
Longer same-history N192 accepted coarse .59–.66825: all sampled raw pressure negative, S′ positive, b increases1.295966→1.381105, b′ declines1.122123→1.050574. ∫self=.14034302855, pressure−.05491918093, visc−.00028662053; Δb=.08513889742 (defect+1.67e−6). ΔS=+7.38454361994 despite ΔB=−.35897100507, weighted pressure−.60230473320, viscosity−.00939644173, radial+7.99641723003, angular negligible, quadrature defect−.00017243516. Earlier reported dense and coarse continuations are independently nested along same prior field, not joined across unrelated cases or artificial resets. No assertion concerning later unobserved episodes. No D3 debit, no uniform cumulative R_rem closure, no global regularity claim.
