# Independent audit — CORE95f9ca2afb166e35b802a602e317a29d221d82d6

PASS mathematical Chebyshev quadrature bound and conservative **conditional IEEE arithmetic** budget for the specific near_laplacian_gram_00 field, hash9803a0c79ea59ff587b72201be2cc9a4b25f496551ecbffa061ff4768c556522, frozen manifest36f1eea. Numerical executable outcome not used to assess these estimates; separate CI52187076747. No all-field 7+5 continuum interval claim.

## Exact quadrature

A=4ν²∫dΔlog r=4ν²∫(dΔρ/r−d|∇ρ|²/r²), B=−4ν²∫∇d·∇ρ/r. Exact A−B=4ν²∫div(d∇log r)=0 periodic, no physical dissipation spent. Finite grid equality is not automatic because weights nonpolynomial.

0≤ρ≤R, x=2ρ/R−1, a=ε+R/2,b=R/2,S=√(a²−b²), q=b/(a+S)<1. Poisson kernel expansion of reciprocal gives S^-1[1+2Σ(-q)^nT_n(x)]. Tail degree m ≤δ1=2q^(m+1)/(S(1−q)). Differentiate in a with b fixed (uniform geometric derivative tails since a>b locally): q_a=−q/S, S_a=a/S. Negative derivative gives 1/r², its degree m coefficient tail bounded δ2=2q^(m+1)[a/(S³(1−q))+((m+1)−m q)/(S²(1−q)²)] by sum n q^n. Log expansion and tail as stated. No approximation to derivative of rho; only scalar analytic weight.

For input coordinate support≤K, ρ,d degree≤2K, dΔρ and ∇d·∇ρ degree≤4K, d|∇ρ|² degree≤6K; multiplying polynomial in ρ of degree m raises each coordinate by≤2Km. Any integer uniform N>2Km+6K integrates all polynomial products exactly under normalized torus average by root-of-unity sum. Difference exact grid vs integral bounded by approximation error twice. Hence |A_grid−B_grid|≤8ν²[(N1+N3)δ1+N2δ2], correct factor and absolute near-zero applicability.

Independent exact rational Fourier replay of 8 actual signed modes (4 conjugate pairs) gave:
Z=23500018999999994987457259/144000000000000000000000000;
component-l1 Frobenius squared W²=61581211251455366987457259/72000000000000000000000000;
G²=5593166016008455662485753/12000000000000000000000000;
H²=2796587588884455662485753/6000000000000000000000000.
Here W bounds ω, G bounds ∇ω, H bounds Hessω; all squares<1, Z>4/25, W²/Z<21/4 (exact cross multiply). Thus d≤25/4, |∇ρ|,|∇d|≤25/2, |Δρ|≤2(1+2)/Z≤75/2 using |Δω|≤√3H<2. N1≤235,N2≤977,N3≤157. R=21/4 gives a=43/16,b=42/16,S²=85/256,S>9/16, q=42/(43+√85)<81/100. With m171, N350>348, ν=.01 exact BigInt rational majorant 8/10000*(392δ1+977δ2)<1/10^12 independently verified (using rational lower S, upper q). Positive ν smaller scales quadratically; Euler zero.

## Conditional arithmetic budget and actual code audit

Inspected frozen core512_V3_certified_representative.py: all 39 tensor coefficient fields from exact rational modes, both signed modes used in exact W,G,H bounds, four positive pairs evaluated using trig table, no library transcendental. Verified dr=2Σ_i w_i∂jω_i/Z, gd=2Σ_i,j ∂jω_i ∂jlω_i/Z, laprho=2(d+ω·Δω/Z), both raw A,B integrands exactly correct. Slabs sum N² then outer N. Conversion LD(str numerator)/LD(str denominator), not binary64 preview. Assumptions of correctly nearest rounded conversion and elementary longdouble arithmetic with significand≥64 (unit u≤2^-64), including normal/subnormal treatment, are explicit; NumPy availability alone does not establish directed interval environment. Bound is conditional on those ordinary correctly rounded operations, NOT a claim using an interval library or unconditional implementation guarantee.

Independently checked π decimal within 10^-35 by exact Machin identity 16atan(1/5)−4atan(1/239), alternating series 32,12 terms enclosed. π decimal rounding <2e−19; angle multiplication/division at |x|≤π error <1e−18 with exact grid integer phase reduced modulo N. For |x|≤3.2, sum absolute cosine/sine terms<13 (cosh/sinh), weighted Σ n|term_n|<21 (x sinh x/2 or corresponding sinh derivative), verified by positive series or bounds. x² computed once; each recurrence ≤3 elementary relative errors including reused x² rounding, giving total term drift ≤3u Σ n|term_n| times correction (1−90u)^−1 <4e−18. Summation ≤γ30*13<2.2e−17; input error<1e−18, 31-term remainder <10^-40. Conservative trig absolute 5e−17 holds. Rational conversion two nearest integer casts and one division ≤4u. Ordered four-mode pair products/sums yield Frobenius tensor errors bounded by l1 coefficient norm (<1) times trig error plus <O(20u), thus <2e−16 for ω,∇ω,Hessω; Δω error <√3·2e−16 plus sum rounding <4e−16. 

Propagation using true norms≤1, Z>.16: δρ,δd≤2·2e−16/.16 + negligible rounding <3e−15; δ∇ρ,δ∇d≤2·(2e−16+2e−16)/.16 + small <1e−14; δΔρ from 2(d+ω·Δω/Z), true Δω<2 and error<4e−16 gives <3e−14. Computed ρ nonnegative from squared real fields, so perturbed r≥1/16 (ε exact binary). Reciprocal errors ≤16²*3e−15 + rounding <2e−12, reciprocal-square ≤2*16³*3e−15 + rounding <4e−11. ν=.01 conversion and finite elementary products contribute negligible margin. Main A product weight error 4*.01²*977*4e−11=1.5632e−11; other weighted inverse error 4*.01²*235*2e−12=1.88e−13, B weight error ≤4*.01²*157*2e−12=1.256e−13. Numerator perturbations d|∇ρ|² ≤156.25*3e−15+6.25*25*1e−14<2.1e−12 (before multiplying inverse-square and 4ν²), dΔρ <3.1e−13, B cross <2.6e−13; all remaining product error <2e−12 after weights. Thus two-route pointwise budget <3e−11 comfortably. Subnormal absolute round errors bounded by finite operation count times minimal extended precision subnormal, negligible on this calculation under stated IEEE arithmetic.

Naive slab sum count122500, γ<7e−15; A abs integrand≤4*.01²*(235*16+977*256)<102 plus tiny perturbation, B much smaller. Slab normalized reduction error <8e−13 including both routes with outer N summation negligible. Conservative **5e−11** full arithmetic budget for measured difference is safe under stated assumptions; exact quadrature majorant<1e−12 yields total discrepancy budget <5.1e−11. Executable uses even stricter actual measured abs difference +5.1e−11 <1e−10 original ABS gate, no threshold change.

## Scope

This is one-field absolute V3 quadrature and arithmetic-error forecast, math audited before reading actual executable output. It does not erase original baseline failures or certify other nonpolynomial contractions, finer spectral fields, all 512 test rows, or NS regularity. Retain distinction: exact mathematical quadrature (rational proof) vs conditional longdouble implementation error, actual run pending separately.
