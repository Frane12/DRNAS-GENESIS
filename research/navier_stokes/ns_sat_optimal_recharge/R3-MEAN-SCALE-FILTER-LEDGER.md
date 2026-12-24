# R³ mean-scale filtered feedback and moving cutoff: exact bounded ledger
24 December 2026. **Full-space smooth unforced 3D solution, no invariant-plane assumption.** This is a closed coarse-scale transfer and moving-filter contribution, not control of the remaining fine-scale stretching.

Use E=||u||²/2, Z=||omega||², M=max Z, rho=log(M/M0), gamma=nu Z/E. By Holder, Sobolev and interpolation,
    P=<−Delta u,−(u·grad)u> <= C ||u||_3 ||Delta u||²
                            <= C (EZ)^(1/4) ||Delta u||².
Choose a universal c_*>0 small enough that EZ<=c_* nu⁴ implies P<=D/2, D=nu||Delta u||². Both E and Z then decrease, so this region is invariant and gives H¹ continuation. This is the standard small-data product sufficient condition, not an assumption of eventual entry. On any hypothetical finite-singular strong branch (or smooth prefix before entry into this regime), EM>=EZ>c_* nu⁴. Work on that open pre-entry interval; all following constants are independent of its length and number of advancing records.

Define physical filter length ell=sqrt(E/M), G_ell Gaussian with variance ell², bar u=G_ell*u, T_ell=G_ell*(u⊗u)−bar u⊗bar u (exact subfilter Reynolds stress). The actual filtered momentum equation contains −div T_ell and the changing-filter source ell' partial_ell bar u. No modeled forcing. Projection commutes with the spatial filter. Young convolution, full L² energy, and div u=0 give
    ||grad (G_ell*(u⊗u))||₂ <= C ell^(-3/2) ||u||₂ ||grad u||₂,
    ||grad (bar u⊗bar u)||₂ <= C ||bar u||_infty ||grad bar u||₂
                             <= C ell^(-3/2) ||u||₂ ||grad u||₂.
Both use derivatives of the actual fields, not independent tensors. Hence
    ||grad T_ell||²/M² <= C ell^(-3) E Z/M²
                         = C Z/sqrt(EM)
                         <= C nu^(-2) Z.
The whole stress-gradient integral at this adaptive *mean spectral scale* is therefore finite (C E0/nu³) before entry or any hypothetical finite breakdown. This is not a bound for filters much finer than sqrt(E/M), nor for the unfiltered local pressure Hessian.

Moving cutoff, explicitly: ell'/ell=−(gamma+rho')/2 a.e. and partial_ell bar u=ell Delta bar u. Let Z_ell=||grad bar u||². The moving filter term in H_ell=Z_ell'/2 is
    C_move=−ell ell' ||Delta bar u||²=(gamma+rho') ell² ||Delta bar u||²/2 >=0.
It is an artificial positive source from resolving more frequencies, not physical dissipation. By the multiplier bound s exp(−s)<=1/e,
    ell² ||Delta bar u||² <= Z/e.
Consequently
    C_move/M² <= [gamma Z/M² +rho' Z/M²]/(2e)
              <= [nu Z/(EM)+rho'/M]/(2e)
              <= C nu^(-3) Z +rho'/(2e M).
The last record term integrates exactly to at most 1/(2e M0) since (1/M)'=−rho'/M. The gamma term uses the same energy clock, no fictitious separate dissipation. This treats moving cutoff without ignoring its positive sign.

For completeness filtered H_ell obeys
    H_ell=P_ell−nu||Delta bar u||² + <Delta bar u, div T_ell> + C_move.
Pressure pairing vanishes against divergence-free Delta bar u; pressure remains in the true projected velocity evolution. For any 0<theta<1 absorb theta nu||Delta bar u||² with Young for the stress work. The remaining paid source normalized by M² is bounded by the above physical C Z. This is one explicit coarse ledger; do not identify it with or spend it as an extra reserve beyond existing dissipation allocations. The cut term enters with its separate exact record payment. At entry into the small-product regime continuation is already proven.

The complementary enstrophy Z−Z_ell>=0 is the exact remaining high-frequency stock since the Gaussian multiplier squared lies in [0,1]; its derivative includes −C_move. The high-high local stretching/deformation and the actual positive record J action still require a uniform signed estimate. No circular use of eventual regularity, no transfer of the periodic orbit-average argument to R³, and no global regularity claim. This result is an actual closed coarse-scale term and moving-cutoff correction in arbitrary full-space dynamics at a specified physical scale.
