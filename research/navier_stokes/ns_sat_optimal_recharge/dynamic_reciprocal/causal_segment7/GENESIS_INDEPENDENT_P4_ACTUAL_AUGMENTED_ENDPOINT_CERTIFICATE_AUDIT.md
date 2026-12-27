# Independent GENESIS audit of the actual P4 augmented pressure endpoint certificate

**PASS — DOKAZANO for the actual same periodic continuum solution on the compact prefix [0,1/100], fixed threshold 1, ε=1, κ=1/5.** The exact signed cumulative quantity \(\int I_{b,s}ds+[\xi(X+\mathcal H/5)]\) is strictly negative. No instantaneous jerk or derivative sign, no measured physical dissipation, no ℝ³ universal regularity statement.

Audited native certificate c8ab67164de602ff368f238494634f6f8883fd90 and [run52139538675](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/52139538675), job161224988556. Input state17981846686 SHA ecf92a4d76c8001ada8381ade8a1662e4e78b1a2ef88606baf49ca6ad46d6c82; prior actual correlated I_b artifact17985266531 SHA adcd7024766448d02d0847d93cf65c6a3cefb0823e9b69565864f7d37ede0396 from successful run52132288287; actual endpoint result artifact17987663649 SHA dbbb85aabdb514f1904e1ab86c78689517eb5d0c4cbe9d865dad9860fe291a61. Native script p4_augmented_endpoint_interval.py under same directory. Workflow checks both input archive SHA pins, internal actual payload and original exact coefficient hashes.

## 1. Exact Fourier and analytic strip quadrature audit

The full original degree4 rational Taylor coefficients, no spatial truncation, reconstruct same initial polynomial from original module. All five center coefficient hashes checked. Pressure sign: raw convection R=−(u·∇)u has Fourier \(\nabla p=R-\mathcal P R\), so p̂=(k·R)/(i|k|²); script's real part k·ImR/|k|² and imaginary −k·ReR/|k|² agree and are checked modewise.

For each coordinate direction j, real other coordinates, pair exact conjugate Fourier modes at x_j+iy:
\[
 a_ke^{ikx-k_jy}+\overline{a_k}e^{-ikx+k_jy}
 =2\operatorname{Re}(a_ke^{ikx})\cosh(k_jy)
 -2i\operatorname{Im}(a_ke^{ikx})\sinh(k_jy).
\]
Its complex Euclidean norm ≤2|a_k|cosh(|k_j|h), imaginary norm ≤2|a_k|sinh(|k_j|h). Thus full vector/tensor strip norm bounds by grouped coefficient Euclidean upper sum times cosh, imaginary by sinh, valid for one imaginary direction without assuming all-coordinate tube. Exact exp upper uses finite orders0..64 plus first omitted term times geometric bound \(1/(1-x/66)\), x<66; cosh and sinh monotone in e^x≥1. Both endpoints exact inequalities verify imaginary ω norm²≤Z/2 on h=1/4.

Complex analytic density uses bilinear ω·ω, not conjugate square. Then Re(1+ρ)≥1−|Imω|²/Z≥1/2, principal log analytic on entire one-coordinate closed strip. Let rh=W²/Z where W bounds complex ω norm. Then |1+ρ|≤1+rh, modulus ≥1/2, |arg|≤π/2. Hence |log(1+ρ)|≤2+rh by Euclidean complex log bound (if rh≤1 use sqrt(1+(π/2)²)<2, otherwise sqrt(rh²+(π/2)²)<rh+2). Inverse denominator≤2; gradient ρ norm≤2W Dw/Z. The script's B,Jb,Db,I,F analytic magnitude bounds follow by true complex contractions and Cauchy. No observed sampled approximation accepted as continuum integral.

Periodic one-dimensional Fourier alias error ≤2 M/(exp(Nh)−1) by shifting contour separately ±h and summing aliases n=mN, geometric sum. Telescope three mean-vs-grid operators, each bound uniform in remaining **real** coordinates, error≤6 M/(exp(Nh)−1). Thus no cross-axis analytic strip assumption. exp(Nh) lower by positive finite Taylor sum. Both endpoints exact quadrature pressure errors ≤10077/10^13 confirmed log. All integrand signs preserved.

## 2. Floating node reduction with rigorous enclosure

This is rationally controlled binary64, not a black-box FFT estimate. Machin π=16 atan(1/5)−4 atan(1/239), alternating 40 terms lower +next term upper. Exact rational π bracket width<2^-100. Twiddle real angle midpoint error and real Taylor remainders for sin/cos (all derivatives absolute ≤1) plus exact float conversion checked ≤eps=2^-52 per component. Complex error≤2eps.

Radix2 inverse without normalization (actual torus Fourier convention), bit-reversed initial array for each axis, root order ascending, N=128. Every exact intermediate butterfly value is a sum over a subset of original coefficients multiplied by unit complex phases (distinct subset, no duplication), so complex norm≤M=max(1,sum coefficient real+imag absolute). Input conversion error verified exactly ≤2eps M; view E as complex Euclidean error (verified input L1 stronger). If exact input errors ≤E, ideal butterfly A±wB propagates ≤2E plus root error and binary64 arithmetic ≤64eps(M+E), conservative for the four real products, two multiplication sums and two final adds, even including absolute subnormal rounding because M≥1. The recurrence E_next=2E+64eps(M+E) therefore encloses the 21 stages. Finite arrays checked; exact mean-real symmetry verifies imaginary residual≤E. No assumption of FFT vendor accuracy.

Every elementary real interval operation encloses RN binary64 via np.nextafter outward; scalar rational conversions one ulp both directions, denominators positivity checked. On real nodes ρ≥0, safe lower clipping only. log1(ρ)=2 atan h(ρ/(2+ρ)); sum terms through y^159/159 with y∈[0,1), nonnegative series tail bounded by y^161/[161(1−y²)], interval outward. Grid sum reduction for n=N³ terms, any binary tree depth≤n: relative-standard absolute aggregate ≤gamma_n nM, normalized divide by n gives ≤2n eps M since 2n eps<1; M≥1 also covers subnormal absolute errors. Both endpoints and sums finite. This justifies rigor of node intervals under standard IEEE binary64 operations; no empirical rounding acceptance.

## 3. Actual carried error and pressure contraction audit

The script uses actual E0,E1 from prior historical polynomial-radii proof, E2/E3 clipped by independently verified anchored E3=268800t^5 and E4=1275000t^5. At .01 actual values:
E0=16611261/10^15, E1=64966043/10^15, E2=E3=21/781250, E4=51/400000; initial error exactly zero. No reset. The anchored bound was independently proved in 7d7bf347c6e3795fdec09c3b01945af4361b967d using full residual H3/H4/H5 norms and true NS error carry. On normalized mean-zero torus,
\[
 \sum_{k\ne0}|k|^{-4}\le\sum_{n\ge1}(24n²+2)/n^4<52<64
\]
by max norm lattice shell count and integral bounds on ζ(2),ζ(4). Thus ||curl e||∞,||∇e||∞≤8E3 from Cauchy. U,Z,A difference inequalities \(|\|u\|²-\|v\|²|\le(2||v||+||e||)||e||\) with appropriate derivative norms and positive denominators valid.

For density, ρ_u−ρ_v from both numerator ω² difference and divisor Z; L∞ and L² bounds exactly as script. b=log(1+ρ) Lipschitz≤1, b upper rational atanh. B=∫ρb difference ≤(b_u upper+1)||δρ||₂ by derivative of scalar ρlog(1+ρ) and normalized measure1. Weighted stretching Jb difference uses \(\delta(\omega^T G\omega)=\omega_u^T(G_u-G_v)\omega_u+[\omega_u^TG_v\omega_u-\omega_v^TG_v\omega_v]\), L² bound by \(W_u² E1+G_v(W_u+W_v)E1\), plus true divisor; then b_u δj and j_v δb by Cauchy. Gradient density d uses L¹ numerator difference (2||∇ω_v||+E2)E2 and actual divisor; multiplied by b appropriately, δb L∞ on the second term. Fisher I difference via
\(\delta\nablaρ=2[(\omega_u-\omega_v)·\nabla\omega_v+\omega_u·\nabla(\omega_u-\omega_v)]/Z_u+\) divisor, yielding egr L². Reciprocal 1/(1+ρ) Lipschitz≤1, giving eI=(2grv+egr)egr+grv² erhoinf. All valid with actual error, no C4.

Actual pressure Hess Fourier multiplier \(H_p=\nabla² L^{-1}\operatorname{tr}(G²)\) tensor Frobenius L² norm multiplier1 (for k≠0, ∑_{ij}k_i²k_j²/|k|⁴=1). Therefore
\[
 ||H_p(u)-H_p(v)||₂\le||\operatorname{tr}(G_u²-G_v²)||₂\le(G_u^\infty+G_v^\infty)E1 .
\]
This follows from actual product decomposition of two gradient matrices and trace contraction; not L∞ assumption on Leray. Weighted tensor \(\mathsf M=b\,\omega\omega^\top/Z\) error:
\[
 ||\delta\mathsf M||₂\le
 [b_u^{\max}(W_u+W_v)E1+W_v²||\deltaρ||₂]/Z_{\rm lo}
 +b_v^{\max}W_v\sqrt{Z_v}|\delta Z|/(Z_{\rm lo}Z_v).
\]
And \(||\mathsf M_u||₂≤b_u^{\max}W_u(\sqrt{Z_v}+E1)/Z_{\rm lo}\). Thus eF=||δM||₂||Hp_v||₂+||M_u||₂||δHp||₂ valid for actual signed pressure contraction. No pressure sign from absolute error, only endpoint enclosure.

P=∫ω·Gω=〈Lu,N〉 center exact by solenoidal integration; actual eP via P=Z∫j and Z interval; Y=P−νA correct. χ=k/(ν c) positive strict >1 at both verified endpoints, ξ=1−1/χ. K=∫bj+ν∫bd+νI/2−kB and H=z_++X²/2 exactly same original augmented endpoint (not shifted Splus, though shift would be bounded and different). All interval multiplications and actual positive divisors valid. Interior pressure or activation sign not inferred from endpoints; original I_b source integrated actual active masks separately.

## 4. Prior actual correlated I_b source dependency audit

Source run52132288287 artifact above from code 3464225bc204fc61b485540889f9ab0c4f4cc3c0. Reviewed p4_Ib_correlated_first100.py: checks original state/chain/terminal hashes, full original polynomial coefficient hashes and 100 row dependencies. E0,E1,E2 are min historical verified actual polynomial radii and actual anchored E3; E3/H4 as above, no hidden H5 inference.

True Y=⟨Λu,Λu_t⟩, Y′=||Λu_t||²+⟨Lu,u_tt⟩ from physical Z′=2Y. Center polynomial Y_v=Z′_v/2 not treated as exact NS stretching; full e_t/e_tt error accounts residual. e_t=N(u,e)+N(e,v)−νLe−r, H1 via product rule and H2 via verified Fourier norm estimate. True e_tt L² product combines N(e_t,e)+N(e_t,v)=N(e_t,u) and N(v_t,e), N(u,e_t), N(e,v_t), residual time derivative, exactly as script, no missing acceleration. Thus dY,dY′ valid including true viscosity. Correlated numerator \(ZY′−4Y²\) exact polynomial before absolute error; actual α source \(I_{b,t}=\xi U(\,Y′−4Y²/Z\,)/(\nu Z²)\) correct. Active mask interval handled χ>1 exact, χ≤1 inactive or uncertain interval. All leaves retain chronological ownership and signed integral bounds, not positive-only dynamic surrogate.

## 5. Exact cumulative arithmetic

Retrieved actual logged raw Fraction endpoints from job161224988556 and independently recomputed with arbitrary-precision integer fractions:
\[
 L=I_{\rm lo}+S_{\rm last,lo}-S_{\rm first,hi},\quad
 H=I_{\rm hi}+S_{\rm last,hi}-S_{\rm first,lo}.
\]
Both exactly equal stored result endpoints by cross multiplication. Actual previews (not proof decimals) −357.5871403957394, −351.073675541194. Independently exact checked \(-357587141/10^6\le L\le H\le -351073675/10^6<0\).

Reproduce final exact checks with downloaded result JSON:
```python
import json
from fractions import Fraction as F
r=json.load(open("p4_augmented_endpoint_interval.json"))
q=lambda x:F(x["exact"])
L=q(r["I_b"][0])+q(r["last"]["S"][0])-q(r["initial"]["S"][1])
H=q(r["I_b"][1])+q(r["last"]["S"][1])-q(r["initial"]["S"][0])
assert L==q(r["augmented"][0]) and H==q(r["augmented"][1])
assert F(-357587141,10**6)<=L<=H<=F(-351073675,10**6)<0
```

Display caution: rounded S0/S1 outer displayed intervals alone yield slightly wider net (roughly one last decimal digit). The exact raw rational artifacts and calculation above are required for stated tight rational enclosure, which is independently valid.

**Verdict:** no mathematical or sign defect found in audited endpoint and cumulative proof. It rigorously certifies actual finite-prefix augmented signed source, not local pressure/jerk sign, not measured physical dissipation, not recurrence cost at arbitrary T*, not universal ℝ³ regularity. Global regularity remains open. No new J_E/A or ¾D3.
