# Independent audit — CORE4208b19d2118b49a21f4edb00d8a8e318b400b90

PASS analytic degree bound for each actual frozen field, subject to correct exact input real/conjugate Fourier property (frozen manifest verified). No measured or arithmetic certification. Independent Euler-only exact all512 planner4a6d553b uses narrower rho bound, different stricter per-coordinate 1e−12 target; its grid values should not be mixed with CORE ABS/32 all-leaf gate.

Exact complex integer polynomial convolution P class with denominator, derivative ik, Parseval sqnorm and dotmean implements real periodic polynomials. q_i=G_ij ω_j=Sω because Ωω=0; p=mean j, v=q−pω, h0=j−pρ. Vmean=||v||²/Z, H0=||h0||². Hmax=max(||h0||²,||h0+.01mρ||²) bounds every actual ν∈[0,.01] by convex quadratic dependence on ν; no omitted cross term. Exact rho mean1, d meanm. R=Σ component Fourier real+imag l1 squared /Z upper actual rho; all nonnegative moments sqnorm or exact positive polynomial d|∇ρ|². divFJ_i=Σ_a,l dw[a,l]∂_l G[i,a], exact. mixed gradient mean uses true q derivative. Input parser checks exact canonical hash and divergence; reality/conjugacy established by frozen input generation and checks (otherwise this proof needs that assumption). No floating moment previews used for gates.

Cheb tails: reciprocal degree m δ1 and square δ2 previously audited. For cube use (1/2)∂_a² reciprocal with b fixed; each nth nonconstant coefficient differentiated yields magnitude bounded q^n[(3a²/S⁵+1/S³)+3an/S⁴+n²/S³]. Tail sums T0=Σq^n,T1=Σnq^n,T2=Σn²q^n from n=m+1 onward exactly code. δ3=(3a²/S⁵+1/S³)T0+3a T1/S⁴+T2/S³; plus 1/S³ conservative vs exact signed −1/S³. S rational lower/q rational upper make all tails upper; log tail δlog. Highest polynomial numerator |∇ρ|⁴ degree8K, so N>2Km+8K integrates all products exactly. For Euler center+direction N>2Km+6K (independent proof confirms). In exact-grid comparison every numerator positive moment or signed Cauchy uses same exact grid moments as continuum once N above stated degree; for signed terms use Cauchy separately both. Constant moments (p,Z,B,C0) must be accounted with same grid normalizers: p,Z exact polynomial; B,C0 approximate tail. All errors are grid minus continuum, not arbitrary grid A minus grid B unless combine both error radii.

Per-leaf checked coefficients (νmax=.01):
1. Center V: QK weight b−B error ≤4Vδlog. Qsp b−C0 error≤2(1+ε)Vδlog≤4Vδlog.
2. Direction: 2h²/r error≤4Hmax δ1.
3. Mixed divF raw −2ν/Z〈weight ω·divF〉. Mean abs polynomial≤sqrt(divF2/Z)=mc, signed grid Cauchy same. Weight b−B error ≤4mcδlog (both variable b and mean B); Qsp smaller. Gives 8ν mcδlog.
4. Mixed ∇ω:∇q exact signed mean mixed/Z. QK global coeff4νB yields error8ν|mixed|/Z δlog; Qsp2ν(B+C0) gives4ν(1+ε) same ≤8ν.
5. Weighted strain raw −2ν〈(b+B) d_tensor:G〉 with d_tensor=dwᵀdw/Z, |d_tensor:G|≤d |G|. Cauchy √(d2 Z)=ws since full ∫|G|²=Z. Weight b+B error≤4δlog times ws, gives8ν wsδlog.
6. Fisher strain raw −ν∫(∇ρ·S∇ρ)/r. Cauchy √(dr4 Z/2)=fs, since ∫|S|²=Z/2 full solenoidal periodic. Error≤2ν fs δ1.
7. V1 −2ν²∫(b+B)|Hessω|²/Z, positive polynomial mean V1=Bv/Z; error≤8ν² V1δlog.
8. V2 −ν²∫[|Hessρ|²/r−2 Hessρ:(∇ρ⊗∇ρ)/r²+|∇ρ|⁴/r³]. Positive first/third moments h2,H4, mixed abs≤√(h2 dr4)=hcross. Error≤2ν²(h2δ1+2hcrossδ2+h4δ3).
9. V3 alternative A=4ν²∫dΔρ/r−4ν²∫d|∇ρ|²/r², signed c1=√(d2 laprho2), nonnegative c2=exact ∫d|∇ρ|². Alternative B=−4ν²∫∇d·∇ρ/r, signed c3=√(gdens2 dr2). Each route's grid-continuum error bounded by8ν²[max(c1,c3)δ1+c2δ2], safe shared upper. Comparing two measured routes requires twice this bound plus each arithmetic error, not treating one bound as combined.
10. V4 2ν²∫d|∇ρ|²/r² error≤4ν² c2δ2.
11. V5 −2ν²∫d²/r error≤4ν² d2δ1.

All signed Cauchy factors correct; positive exact complementary moments retained. Per-leaf ABS/32 is a strict sub-budget (not loosened gate), summing 11 errors ≤11ABS/32 before arithmetic, normalized ν>0 additionally requires denominator interval from true B_e,c; planner raw only. q upper dyadic24, S lower dyadic40, cap2048 may give explicit unresolved; binary search minimal common degree for these monotone conservative majorants, not true min grid or optimal separate m per term. Error previews float are just previews, exact comparisons determine gate.

CI52188156764 executes planner; successful jobs don't prove actual integration. No inference full 512 PASS, no erasing previous failures; actual grids may be very large. No NS continuation conclusion, no new J_E/A or 3/4 D3 debit.
