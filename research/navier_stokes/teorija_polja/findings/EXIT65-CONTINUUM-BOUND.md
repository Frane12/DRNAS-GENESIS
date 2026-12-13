# EXIT65 — full-space error envelope for targeted Picard correction

13.12.2026. Public research record authorized by owner. Based on EXIT63 v4.20 pp. 361–373 and EXIT64 PR #409. No new DNS, no claim of general regularity or independent formal interval verification.

## Exact residual and full-spectrum envelope

Let Q be the symmetric projected convection, N(w)=-Q(w,w), L=∂t−νΔ. H is the exact heat solution, Lp1=N(H), Lp2=N(p1), d1=p1−H, d2=p2−p1, Lz=−2Q(H,d2), Ly=−2Q(d1,d2)−2Q(H,z), z(0)=y(0)=0. v=p2+z and V=v+y. R_V=Q(d2,d2)+2Q(d1+d2,z)+Q(z,z)+2Q(v,y)+Q(y,y). The symmetric Fourier symbol satisfies |Qhat(a,b)(k)| ≤ |k|/2 (|ahat|*|bhat|)(k); this follows by resolving both vectors into longitudinal and transverse parts relative to k. With B=χ⁰(d1), D=χ⁰(d2), Z=χ⁰(z), Y=χ⁰(y), M=χ⁰(v), F=χ⁻¹(R_V) ≤ D²/2+(B+D)Z+Z²/2+MY+Y²/2.

For τ>0 and j=0,1, heat smoothing yields χʲ(e^(ντΔ)2Q(a,b)) ≤ (2eντ)^(-1/2) Σ_l binom(j,l)χˡ(a)χ^(j-l)(b). Also use the unsmoothed polynomial moment estimate with j+1. If input upper bounds are constant on panels [t_k,t_{k+1}], then for t in panel i each previous panel is weighted by at most 2(√(t_i−t_k)−√(t_i−t_{k+1})); the current panel is weighted by at most 2√Δ. Both are positive and follow by integrating (t−s)^(-1/2). No frequency truncation.

For d1 use the signed Gaussian Gram of EXIT63: T=k×G, C=(2π)^(-3/2), Gα=C^-1 ∫exp(αr²)|T|². χʲ(e^(ντΔ)N(H))² ≤ c_j Gα/(α+2ντ)^(j+1/2), j=0,1,2 with c=(1/√2,1/(2√2),3/(4√2)). Preserve all six grouped Gaussian pairs in Gram and their cross terms; all spatial integrals analytic on R³. Use age lower bound on each pair of time panels; then propagate d2,z,y with the minimum of valid moment/heat bounds as implemented. Triangle heat moments use angular average π/4. The Gram step uses mpmath.iv 35 digits, alpha=.2,.3,.4, 120 panels Δ=.02; endpoints rounded upward as rational decimals, scalar replay uses Fraction. Interval library is trusted rather than formally verified.

## Results and limitations

A=.2, ν=.08, same three Gaussian curls (σ=1,1,1.5; centers (0,0,0),(1,0,0),(0,1,1); axes e_i), T=2.4. At final panel upper χ⁰(d1)=.093293801407, d2=.185503005371, z=.278661148251, y=.440882468182. Integral F upper .507073787546 and integral old amplification upper 7.222521832936. This fails the target; positive envelopes lose the signed cancellations of the higher sources. Previous EXIT64 periodic measured integral F≈8.575e-6 is not a continuum upper bound. Old EXIT63 amplification for p2 cannot be transferred unchanged to V.

Use elementary K=.5, b=.0015, eta=.0001, a=ν−Kb−eta, Gamma=(upper χ⁰(V))²/(4a). If X=χ⁻¹(u−V)<b, X'+eta χ¹(u−V)≤Gamma X+F. For each panel E_new≤exp(ΔGamma)(E_old+ΔF), with rational positive Taylor upper exponential. First touching b excluded whenever the rational upper E_new<b. For |A|≤.2 the positive envelopes scale at most r, r², r³, r⁴, r⁵ for H,d1,d2,z,y, respectively, r=|A|/.2, by their source recurrences (not a monotonicity claim on exact norms).

| Amplitude magnitude | Error-envelope prefix | Conditional last passing bound |
|---|---|---|
| .05 | 2.4 | .000059490181 |
| .08 | 2.4 | .001164224628 |
| .1 | 1.6 | see audit.json |
| .15 | .78 | see audit.json |
| .2 | .48 | .001364803050 |

At A=.2 first failing panel ends at .50 (upper .001614875928); this is failure of bound, not breakdown of the NS solution. Later formal scalar outputs after a failed panel are not solution error bounds. Six independent floating-point Gauss-Hermite checks of first-source Gram at t=0,1.2,2.4 and alpha=.2,.3 (orders 24/40) had max relative difference 3.506e-10 at order 40. They are diagnostic only. No spatial quadrature error from a Fourier cutoff enters the analytic Gram; the remaining higher-order bounds are far too pessimistic.

## Independent global H1 result for the specified family

Recheck EXIT62 p369 by exact physical-space polynomial Gaussian moments (h1_initial.py), all nine pairs. U=||u||₂², G=||ω||₂², P=∫ω·Sω, Qp=||∇ω||₂². U'=-2νG, G'=2P-2νQp. Betchov and sharp Sobolev (standard inequalities) imply |P|≤C(GQp)^(3/4), C=2/(3^(9/4)π)<.05375. Since G²≤UQp, |P|/(νQp)≤C(UG)^(1/4)/ν. At A=.2 the exact initial formulas (D=13/4, B=2A²(3/2)³(2π/D)^(3/2)e^(-3/(2D))/D²) are U0=(7/2)A²π^(3/2)+B, G0=(20/3)A²π^(3/2)+(7/D−3/D²)B. Rational upper bounds U0≤.822877022875174, G0≤1.565871544135552 (display rounded; exact fractions in code). With π∈(333/106,355/113), alternating exp sum, integer sqrt ceiling, the rational inequality C_upper^4 U0_upper G0_upper (279/200)^4 < ν^4 passes. Thus |A|≤.279, ν=.08, these widths/centers/axes: first touching G0 excluded and standard H1 continuation gives global smoothness for this special family. Not a new general NS criterion or literature priority. At A=.2 θ=C(UG)^(1/4)/ν<.716 globally; G(t)≤G0/[1+2ν(1−θ)G0 t/U0]. At 2.4 rigorous G upper <1.296762. With the stated Fourier normalization Cauchy-Schwarz optimized over a+b|k|² gives χ⁻¹(u)≤(UG)^(1/4)/√(2π). The same rational decay envelope gives χ⁻¹(u(565))<.16=2ν, an eventual elementary small-data entry, not an early T=2.4 Picard exit. This analytic H1 result is independent of the interval backend. General R³ regularity remains open.

## Reproduction
From evidence/EXIT65: python bound.py 120; python audit.py; python h1_initial.py. Requires SymPy and mpmath. These generate panel and replay JSON locally. Independent external review and CI pending; no native Core execution or main merge. Next target is a signed continuum adapter for d2,z,y, with quantified approximation error before taking norms; mere extra time panels do not close the gap.
