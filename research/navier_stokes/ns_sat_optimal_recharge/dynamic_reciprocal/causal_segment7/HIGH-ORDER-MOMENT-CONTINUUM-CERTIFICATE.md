# Independent high-order analytic moment certificate

Same exact seed and actual unforced periodic continuum history from t=0. No recentering/reset. Apply verified analytic ℓ1 bootstrap of commit 41617041d20bdd02b1bfd622c934f81c77178517 (independently audited at 9cd2bda6a32bd4d2f4792b43ae226010482ba708). Use exact degree5/6 polynomials and all-mode remainder from parent commits here; no finite truncation assumption. The improved analytic term bound uses finite support radius R and m moments:
e^{σr} ≤ Σ_{l<m} σ^l r^l/l! +(r/R)^m[e^{σR}−Σ_{l<m}(σR)^l/l!], 0≤r≤R.
Proof: positive Taylor tail and r^j≤R^(j−m)r^m. Use m=4 for M, shifted m=3 for L, m=3 for residual. Each weighted coefficient norm rounded upward to integer. Exponential bounded by 40 terms plus rational geometric tail, valid x≤41 (actual x≤12). M, L, residual integral computed rationally over whole interval; L rounded upward to integer, μ=ceil(M)+1. σ(t)=σ0−μt, actual W tube strictly above Gronwall residual and M+tube<μ. Tube rounded upward to 1e-12 increments after 1% strict margin. Derivative errors D_m(w)≤W(m/(2.7σ_end))^m. Both center and true terms controlled by same error derivative product binomial bounds. DP(v)r and DD(v)r included because center derivative differs from actual NS vector field; no forced relation. All rational endpoints strictly positive. Decimal previews not claim of exact outward rounding.

Results:
- Degree5 h=9/1000, σ0=.3, σ_end=.084: H lower .24336153878, H′ lower1.64104874040.
- Degree6 h=1/100, σ0=.3, σ_end=.06: H lower .24782241872, H′ lower3.65611826971.
- Degree6 h=27/2500=.0108, σ0=.29, σ_end=.0416: H lower .24442990827, H′ lower .32932847107. Positive P,D and their actual time derivatives also. Thus on entire verified periodic continuum time interval [0,.0108] of this particular unforced smooth seed no H turn and actual H′ remains positive. This is 43.2× original h=.00025, but not a certificate of later numerical turning time or general global regularity; no R³ conclusion. The smaller .01 interval has a substantially larger sign margin.
Replay: node verify_high_order_moment_certificate.js degree6_center_and_residual_verified.json 27/2500 29/100.
