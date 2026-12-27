# CORE: actual P4 all2220 compact-prefix unweighted mixed orientation variation envelopes

**DOKAZANO for the same verified periodic P4 prefix 0≤t≤111/500=0.2220.** All ordered pairs' unweighted absolute temporal variation for D=A_a, D=W A_a and D=W A_a/Z has a finite rigorous upper bound. This extends earlier first100 result f9e8f6553cd05bbcb0f30fb0596df5e9bfefa79d using original native and signed moment history, no new spectral weights, no PDE replay or reset. These are conservative theoretical bounds on actual continuum variation, NOT measured pair variation, signs, or proof that the actual variation grows at the displayed rate. No future regularity or R³ universal claim; J_E/A and ¾D3 untouched.

## 1. Verified exact inputs and reproductions

Actual native 2220 run [52124381846](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/52124381846), artifact17984177477 SHA256 1af876680f64af333bfd8ab7b4ca5c3d807efc04a4b6d71a5a2ef0c58347a79f, exact center hash 1357e814d33cb70f6a5055babea6f217c4ba53ef5638900f191a7d7a240682a5 and original payload939b88c1dd609ac2d211e7f03d2dd44394c351af6dab6c78b012f38615d43ca4. Previous 2213 state inherited unchanged, 64 centers, 2220 microintervals. Actual signed [52130005346](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/52130005346), artifact17984321587 SHA bd23746cbe6f130e91507d5002ceff72337ce6c07f7ea98e95acc699eb368ca6, all22 archive pins passed and all2220 actual true growing records. The actual dependency chain and dynamic H²/H³ error radii (all rows) preserved exactly.

Initial independent reducer [52133854977](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/52133854977), code0ced151bb17840d0c269c7a6809f5e31b2d2ee50 and workflow3173e7988bf57ed5b0d7769922012f9cc2414854, successful. Artifact17986265158 SHA f498133ab3b4153e36d1fdc950a6646dfcc1046ef43a6f31f284b0beb41540a7. Native stored center moment polynomials present for 336 rows; earlier1884 fallback to rigorous but coarse center support bound. At .2220 that initial envelope H3≤2271.463,I4≤1.432e9, TV A≤2.638e24, WA≤3.602e36, WA/Z≤4.502e35 (conservative rounded up displays). These are valid, but do not reflect actual moment bounds already stored in all historical signed shards.

**Tightened final reducer** [52134083269](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/52134083269), code f3167a86825428c4a19f07a1b7a685daed26eaba, fb6914fd309da7cf6f6f4ee1fa7e4e50d5399105, workflow1048fc31853d41f8b54e351294a80928698624ac. Successful exact historical moment-shard coverage 2220/2220 and row dependency matching. Artifact17986036137 SHA256 fae68220a835f042dee8c40d9fe91ff02ae44604f2f1ca2aa3759c3ab9693aeb contains exact rational original true moment intervals and every actual reducer row plus six checkpoints. The workflow reuses all original SHA pins from signed2220 workflow, includes latest native and signed archives, no reconstruction of center PDE. Old 1884 rows and every subsequent append are verified against actual original row start/end/segment/hash of all2220 chain. The tighter result below uses these actual moment upper bounds, not unrelated comparison fields, and intersects native bounds rather than silently discarding them.

## 2. Actual norm and H⁴ integration proof (no future norm assumption)

For each actual microinterval [l,h], dynamic proof gives actual heat-center derivative bounds V2,V3, and actual true error radii Y,W in H²,H³ with full carried history. Thus true H²≤V2+Y, H³≤V3+W. When original center polynomial moments stored, use signed polynomial moment interval upper plus outward square root and actual heat tail/error. The tightened reducer also intersects true historical A,B moment intervals from signed shards on each row, so H²≤sqrt(A_hi), H³≤sqrt(B_hi) throughout that exact row. Center H³ can further be bounded by true H³ radius plus carried error W (triangle), valid whether or not a polynomial moment was stored. All 2220 rows checked; all square roots integer-directed, row sums directed upward, exact rational denominators. For first100 intersect prior accepted bound m=25174987197469/5000000000000 and I4<109.

Two rigorous actual ∫H4² routes, take minimum, without treating numerical error as physical dissipation:

**Direct full NS H³ energy.** Let B=||u||dotH3². From original periodic NS, moving one derivative from nonlinear term onto test,
`B′+ν||u||dotH4²≤||D²N||₂²/ν.`
Previous archive proved `||D²N||₂≤32||u||dotH3²` by mean-zero Fourier convolution. Also direct Leibniz gives `||D²N||₂≤35||u||dotH2||u||dotH3`: u L∞≤8H2 by Fourier sum |k|^-4<64, and three mixed terms ∇u∇²u bounded L4×L4 with periodic H1→L4≤3, total 8+27=35. Leray L² contraction. For each row actual bounds m2,m3, integrate min(32 m3²,35 m2 m3)²/(ν²) times row duration. Initial B0=401/16 exact original Fourier coefficients; include B0/ν, no negative final energy assumed except legitimate nonnegative discard. Alternative begin at certified first100 endpoint .01, use prior actual ∫H4²<109 plus actual H³ endpoint bound mfirst²/ν and tail source integral; not a reset, merely exact concatenated upper bound.

**Carried error + actual center.** Existing dynamic H3 error inequality is
`(W_error²)′+ν||e||dotH4² ≤(8α+338√(Y W)) W²+(12V2Y+8V3X)W+(V3E+r2)²/ν.`
Here E,X,Y,W are verified actual error norm radii on each row, α,V2,V3,r2 from same stored proof. Integrate exact positive RHS bound/ν over rows. Initial error exactly zero. At each actual recenter, e_new=e_old+(center_old−center_new); add at most (2 W J3+J3²)/ν to integrated error bound, with verified J3 actual recenter norm. No lost error or artificial reset. Actual finite-support heat center has |k|≤2Kv, hence H4≤2Kv times center H3 bound, integrate square. Then ∫ true H4²≤2(center integrated square + error integrated square including jumps). Min with direct route valid. None of these uses H4 beyond accepted interval or pointwise H4 from H3. All finite-prefix estimates are standard a priori differentiation on actual smooth prefix already certified to exist.

## 3. Exact unweighted TV formula and tightened actual-prefix envelope series

Use exact signed mixed-pair derivative, Schur tail and viscosity integration by parts once in f9e8f6553cd05bbcb0f30fb0596df5e9bfefa79d. For any actual coefficient D (A,WA or WA/Z), uniform prefix bounds d0=||D||op∞,d1=||∇D||4,d2=||∇²D||2,dt2=||∂tD||2, define Cpair=5d0+288d2,Cmix=30d1+288d2. If m3 actual supremum H3, I=∫actual H4² on prefix length t, then
`Σ_{n,m}∫ |(C_nm^D)′| ≤ 134 Cpair m3² sqrt(t I) + 2ν(Cpair+Cmix) I +126 dt2 I.`
All ordered pairs included (factor2 offdiag), no hidden spectral weights. Absolute derivative sum before time integration with exact coefficient high-frequency tails. For A orientation d0=1,d1=9m,d2=3m+144m²,dt2=3(νm+16m²). For centered W=log(1+ρ)−B, ρ=|ω|²/Z with actual Z≥Z0=137/16>8 on all true growing records, z=8 coarse fixed denominator. Use rho_max≤64m²/z, ||∇ρ||4≤48m²/z, ||∇²ρ||2≤34m²/z, ||ρ_t||2≤16mΩ/z+16m³Ω/z² where Ω=νm+16m². Then ||W_t||2≤(rho_max+2)||ρ_t||2 including actual B′; D product derivatives use those bounds. WA/Z retains exact derivative of 1/Z (|Z′|≤2mΩ), not frozen normalization. All square roots and sums rounded outward rationally. No measured actual C_nm′ quadrature.

Final tightened successful artifact gives following **outward rounded upper displays** (exact rational checkpoint values in artifact). These are envelopes for each whole prefix, not its endpoint storage or observed total variation.

| accepted t | sup H3 upper | ∫H4² upper | ordered pair TV A upper | TV WA upper | TV WA/Z upper |
|---:|---:|---:|---:|---:|---:|
| .01 | 5.034302 | 50.402203 | 2.553·10^9 | 6.037·10^11 | 7.563·10^10 |
| .05 | 5.209686 | 1389.077 | 3.449·10^10 | 9.612·10^12 | 1.207·10^12 |
| .10 | 5.573457 | 5386.288 | 1.260·10^11 | 4.297·10^13 | 5.400·10^12 |
| .15 | 6.118030 | 13040.160 | 3.486·10^11 | 1.537·10^14 | 1.932·10^13 |
| .20 | 6.949749 | 32127.799 | 1.052·10^12 | 6.748·10^14 | 8.487·10^13 |
| .2220 | 7.580164 | 53469.858 | 2.024·10^12 | 1.709·10^15 | 2.150·10^14 |

These display values rounded conservatively from log previews (m3/I4 values have extra outward last digit; exact artifact is authoritative). This is much sharper than support-only envelope, proving importance of actual carried true moment intervals. Coarse norms still make TV ceilings huge, especially centered coefficients. No physical conclusion that actual transfer is that large or that observed cumulative TV has that growth.

## 4. First genuine future gap

This compact-prefix proof depends on actual certified m3,I4. It does NOT show that `sup_{t<T*}||u||H3` or `∫_0^{T*}||u||H4²` is bounded for arbitrary smooth initial data at a hypothetical finite maximal time. For A coefficient the envelope grows roughly as polynomial O(m^4 sqrt(T I4)+(1+ν)m² I4); centered coefficients have higher m dependence (W derivatives and 1/Z). Growth of this conservative upper envelope neither proves divergence nor rules out a different sharper signed control. No necessity of exponential or polynomial actual growth is asserted.

A direct actual H³ energy continuation route above would require control of `∫_0^{T*} A(t) dt = ∫||u||H2²` since B′+νH4²≤1225/ν A B and Gronwall would then give H3 and integrated H4 finite from original B0. But the original unforced kinetic energy only proves ∫Z finite, not this higher unweighted integral; convex orientation entropy gives weighted F1/√(R+a*) and leaves amplitude-aligned/high-curvature sectors. We do not assume ∫A finite, which is much stronger than the existing energy budget. The truly desired alternative is a direct **signed** bound on the actual critical high receiver/mixed orientation source using full nonlinear refill, pressure, projection and W migration, without requiring absolute all-pair future H³/H⁴ bounds. That cancellation/feedback is still unproved. This is the exact limitation of the current route, not a replacement open lemma declared closed.

The prior P4 spectral sign acceptance remains separate: low receives 100/100 first actual intervals, low-mediated spectral high curvature positive 99/100 (first slab undecided, not negative), no projected F2 derivative sign inferred. This reducer does not compute actual decline+refill ratios or measured signed pair TV. Initial empty H receiver C_react undefined, no unique packet label unless one fixes projectors and Duhamel ownership. Existing NEMESIS actual field audits separate periodic/3D numerical histories; no comparison of unrelated fields as one history.

**Verdict:** actual P4 compact-prefix unweighted mixed/diagonal orientation TV is rigorously finite all the way to .2220 with full certified history; arbitrary T* unweighting remains OPEN. No new J_E/A or reserved ¾D3 expenditure, and no global regularity claim.
