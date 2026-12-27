# GENESIS — general integrable envelopes and exact signed moving alpha threshold

27 Dec 2026. **DOKAZANO** general energy-clock integrable-envelope product-growth sector, exact moving-threshold identity and sufficient boundary absorption under explicit conditions. **OPOVRGNUTO** as a purely scalar inference: integrability of an arbitrary moving envelope alone does not make its boundary signed contribution harmless. The adversarial example below is NOT a Navier–Stokes trajectory. **OTVORENO** actual uniform signed source control on the full NS complement. No new J_E/A, ¾D3 or double-counted dissipation.

## 1. Energy clock, arbitrary integrable envelope

Use raw U=||u||₂², Z=||∇u||₂², Y=Z'/2, ν>0, c=Z/U, χ=UY/(νZ²), B_c=UZ. On a nontrivial classical pre-terminal prefix U,Z>0. The original unforced energy identity gives U'=−2νZ and the strictly increasing clock

    s=s(t)=log(U(0)/U(t)),  ds=2ν c dt.

Locally this is a smooth/AC clock with positive derivative on nontrivial prefixes, no future energy lower bound needed. Let S*=lim_{t↑T*}s(t)∈(0,∞]; U*>0 corresponds to S*<∞. As exact identities (all signed),

    dlog Z/ds=χ,
    dlog B_c/ds=χ−1,
    dχ/ds=χ[(α−2)χ−1] wherever χ>0,
    α=ZY'/(2Y²) on Y>0.

We use the last identity only on positive masks. Let f(s)≥0 be any fixed measurable envelope, integrable on the actual clock interval [0,S*) (an a priori bound by ∫₀∞ f is sufficient when S* unknown). No monotonicity, continuity, finite peak bound or finite number of active episodes is required for this first result. Put b(s)=1+f(s). Then exact positive product variation satisfies

    V_+(s)=∫₀ˢ(χ−1)_+ dσ
          =∫₀ˢ min{ (χ−1)_+, f } dσ + ∫₀ˢ(χ−b)_+ dσ
          ≤ ∫₀^{S*} f dσ + V_b(s),
    V_b(s)=∫₀ˢ(χ−b)_+ dσ.

On the selector 1<χ≤b the whole positive product growth is therefore paid by the original energy clock. Even on χ>b the common interval of height f is separately bounded; only the positive excess χ−b remains. This identity partitions the same positive variation; it does not spend the original energy or any dissipation twice.

Examples of fixed all-horizon integrable choices, C,ε>0:

    f(s)=C/(1+s)^(1+ε),
    f(s)=C/[(e+s)(log(e+s))^(1+ε)],
    f(s)=C/[(exp(e)+s)log(exp(e)+s)(log log(exp(e)+s))^(1+ε)].

Each has total integral C/ε by successive substitutions. With logarithmic endpoint exponent equal to 1 they diverge on the infinite clock, so no finite payment follows in that borderline case. More iterated logarithms are analogous. On a finite clock S*<∞ even an unbounded or sharply oscillating f can qualify if its integral on [0,S*) is finite. For example f(s)=(S*−s)^(−p), 0<p<1, is integrable on that finite interval; the sufficient selector does not require bounded f or bounded χ. No proof that an arbitrary NS history obeys one of these envelopes everywhere is supplied.

## 2. Exact moving-threshold signed alpha law

For the moving-threshold derivative, now assume b=1+f≥1 is locally absolutely continuous. Define

    G_b(x) = x−b−b log(x/b), x>b; 0, x≤b,
    ℓ_b(x)=log_+(x/b), meaning log(x/b) on x>b and zero otherwise.

G_b is nonnegative, extends as a C¹ function of (x,b) on b>0 across x=b (both partials zero there), including x≤0 since logarithm not taken outside x>b. On x>b,

    ∂_x G_b=1−b/x,  ∂_b G_b=−log(x/b).

Therefore by local AC chain rule, with x=χ(s),

    dG_b(χ)/ds
      = 1_{χ>b}(χ−b)[(α−2)χ−1] − b'(s)ℓ_b(χ)
      = 1_{χ>b}(χ−b)(α−2) dlog Z/ds − (χ−b)_+ − b' ℓ_b.

The derivative of the moving boundary has sign **−b' ℓ_b** in the evolution of G_b. Integration gives the exact signed identity

    I_b(s):=∫₀ˢ 1_{χ>b}(χ−b)(α−2)dlog Z
          = G_b(χ(s))−G_{b(0)}(χ(0)) + V_b(s) + ∫₀ˢ b'ℓ_b ds.     (1)

All products are locally integrable on smooth prefixes and locally AC b; G_b's C¹ extension at the boundary eliminates jump terms even at tangencies, plateaus, infinitely many entrances/exits and accumulated switching. No assumptions on the signs or order of individual physical derivatives. In particular b decreasing makes the boundary term in (1) negative, NOT automatically favorable for an upper-bound continuation argument.

## 3. Exact sufficient moving-boundary absorption regimes

Suppose, as a genuinely additional future proof obligation, I_b(s)≤C uniformly for all s<S*. Put D=C+G_{b(0)}(χ(0))≥0. Let H(s)=G_b(χ(s))+V_b(s)≥0. By (1),

    H(s) ≤ D+∫₀ˢ b'_- ℓ_b ds.

(a) If b'≥0 a.e. the last term is absent, H≤D, V_b bounded. This is possible for nontrivial integrable f on a finite clock (nonnegative increasing f integrable on an infinite clock forces it to vanish). G_b may stay bounded while b grows unbounded, so no χ supremum is asserted in that case; V_b bound suffices.

(b) If b'_-/b≤κ<1 a.e., use ln(1+y)≤y for y≥0:

    b'_-ℓ_b ≤ (b'_-/b)(χ−b)_+ ≤κ(χ−b)_+,
    G_b(χ(s))+(1−κ)V_b(s)≤D,

uniformly without a total-variation condition. No new dissipative debit; this is a deterministic constraint on the chosen threshold, not on any presumed physics of χ.

(c) More generally finite negative total variation of the chosen b also suffices, even if its downward slopes are not small. Put M=∫₀^{S*} b'_- ds <∞. For r≥1 the exact elementary inequality

    log r ≤ r−1−log r + c_*,
    c_*=2 log 2−1,

follows by maximizing 2log r−r+1 at r=2. Thus ℓ_b≤G_b/b+c_* also outside the mask. Consequently

    H(s) ≤ D+c_* M+∫₀ˢ (b'_-/b) H(σ)dσ
         ≤ (D+c_* M) exp(∫₀ˢ b'_-/b)
         ≤ (D+c_* M)e^M.

First inequality is exact upper accounting and second follows from scalar Gronwall on compact subintervals; constants independent of S* and number of recrossings. For the common decreasing integrable envelopes in Section 1, M≤b(0)−1=f(0), so this absorbs every boundary term without energy lower bounds. If b bounded, G_b bound additionally implies sup χ bounded; if b unbounded, only V_b bound is needed. Note M is a property of the chosen threshold, NOT an additional dissipation or physical assumption.

Under any (a),(b),(c), a uniform bound of the still OPEN signed I_b combined with ∫f finite would yield V_+ bounded by Section 1, hence B_c(t)≤B_c(0) exp V_+. Sobolev interpolation yields uniform ||u||₃ and then the known Escauriaza–Seregin–Šverák endpoint continuation theorem, as in previous notes. We have not proved the needed upper bound of I_b for the actual complement or universal coverage by the low-growth selector.

## 4. CORE scalar obstruction: L¹ envelope alone is insufficient to absorb boundary term

This is an exact scalar-clock countermodel only, designed to show what is lost if one asserts boundary absorption purely from f∈L¹; no actual solenoidal field, Fourier evolution or Navier–Stokes solution is supplied.

Let ε=1/2, choose κ₀=∫₁^{3/2} log(2/r)dr>0, h=κ₀/4, δ_n=κ₀ 2^{−n}/100 for n=1,2,…. On each consecutive unit clock interval [n−1,n] choose smooth monotone ramps with all derivatives flat at endpoints and the following sequential stages:

1. over δ_n increase b:1→3/2 while χ=1;
2. over δ_n increase χ:1→2 while b=3/2;
3. over δ_n decrease b:3/2→1 while χ=2;
4. hold χ=2,b=1 for time h;
5. over δ_n decrease χ:2→1 while b=1;
6. remain χ=b=1 for the rest of the unit interval.

These lengths fit since κ₀≤(log 2)/2. Both χ and b smooth and in [1,2], b∈[1,3/2]. The nonnegative envelope f=b−1 is supported on the first three short stages and ∫₀∞ f≤(3/2)∑δ_n<∞, but its negative variation is infinite. At each unit endpoint G_b(χ)=0. Boundary integral per cycle is −κ₀ exactly: it vanishes on the increasing threshold stage since χ=1 and on every constant threshold stage, while threshold descent contributes ∫_(3/2)^1 log(2/b) db. It is nonpositive on every partial cycle.

Meanwhile V_b grows by at least h per cycle, and at most h+4δ_n<κ₀/2 per cycle (all χ−b≤1). Identity (1) implies I_b decreases between successive endpoints by at least κ₀/2. Within each cycle, G_b≤G_1(2)=1−log2 and the extra V_b≤κ₀/2, so I_b≤1−log2+κ₀/2 uniformly on [0,∞), despite V_b→∞. Thus f∈L¹ and even bounded χ,b and uniform upper I_b do not alone bound V_b if b has arbitrarily rapid repeated downward moves.

The model can satisfy the exact scalar energy and χ/α relations: set U(s)=U0 e^(−s), B_c(s)=B0 exp(∫₀ˢ(χ−1)dσ), Z(s)=B_c(s)/U(s); let t(s)=∫₀ˢ U/(2νZ)dσ, strictly increasing to a finite limit since B_c≥B0 and U² decays. Set Y=νχ Z²/U and α=2+(χ_s/χ+1)/χ. Differentiation gives U'=-2νZ, Z'=2Y and α=ZY'/(2Y²) exactly, with U→0 and product unbounded. This is NOT a physical realization, any assertion of full NS compatibility would be false. It disproves only the proposed inference from the scalar equalities and integrable envelope alone. The extra signed boundary control in Section 3 is genuinely needed for a general moving threshold or must be replaced by an actual full-dynamics argument.

**Conclusion:** selectable integrable envelopes of arbitrary shape rigorously pay the stated weak-supercritical sector using the existing energy clock. Moving-threshold signed I_b is exactly related to the remaining product growth; for monotone decreasing integrable envelopes, finite negative variation absorbs its boundary term, and for controlled slopes the direct absorption holds. The arbitrary-envelope moving-boundary inference without such conditions fails at the scalar level. Full physical signed I_b on all remaining states, original signed I and actual coupled nonlinear histories remain open. No extra J_E/A or ¾D3. **GLOBAL REGULARITY — OPEN.**
