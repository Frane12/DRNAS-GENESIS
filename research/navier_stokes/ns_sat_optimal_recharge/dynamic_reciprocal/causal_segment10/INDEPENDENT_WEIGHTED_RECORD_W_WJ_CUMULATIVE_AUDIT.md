# Independent weighted record-geometric closure audit; precise continuation gap

Definitions use actual smooth unforced NS on R³, ν>0. U=||u||², Z=||∇u||², A=||Lu||², B=||L^(3/2)u||², L_op=−Δ; P=<N,Lu>, T=GA=<N,L²u>, g=T/A,p=P/Z,m=A/Z,b=B/A,c=Z/U,γ=c/m,Δ=m−c,δ=1−γ,V=b−m,j=J_E/A=b−2c+cγ,n=g−νc(3−γ). j≥0 by exact orthogonal residual and j≤b since γ≤1. For nonzero smooth trajectory U,Z,A positive. U′=−2νZ, Z′=2(P−νA), A′=2(T−νB). Hence exact n−νj=(log AU)′/2. M=running maximum of Z, X=M/Z0, ζ=Z/M, μ=Z′/Z, μ_M=M′/M. All running maxima and clamped logs are locally AC before T*. At level-set equality `χ_K=1_{K>κ}` gives chain rule a.e.; no boundary jump, no finite number of episodes assumed.

## Exact weighted K identity

K=UA/M², L=log_+(K/κ), χ_K=1_{K>κ}:

    d(L/X) = 2χ_K(n−νj) dt/X −(2χ_K+L)dX/X².

Equivalent protected form with +2νχ_K j dt/X on LHS and +2χ_K n dt/X on RHS, not two additive dissipation budgets. Define actual Q=A/Z^(5/3), energy clock ds=Z dt, W=(log Q)′/Z, W_J=W+2ν(j−c)/Z=2n/Z−(5/3)μ/Z. Then also

    d(L/X)+2νχ_K j dt/X+(χ_K/3+L)dX/X²
     = χ_K W_J ds/X+(5/3)χ_K dlogζ/X.

The selector is measurable; no BV integration by parts on χ_K. Every off-record transfer is retained. The weights on `dX` are exact original measures. On growing records dlogζ=0 a.e. but integrals on inter-record phases cannot be erased.

## Actual PDE cumulative bounds, no unknown future norm

Assume a hypothetical finite maximal smooth time T*. Sobolev/convolution bound |P|≤C_P Z^(3/4)A^(3/4) and Gram A≥Z²/U give |P|/A≤C_P(UZ)^(1/4). If UZ enters threshold aν=(ν/(2C_P))⁴ at any smooth time, then Z′≤−νA and U nonincreasing while in the closed threshold; invariance follows by AC barrier, bounded H¹ prolongs smooth solution, contradiction. Thus UZ>aν, Z≥z_min=aν/U0, A≥a_min=z_min²/U0, and AU≥z_min². This deterministic floor is derived, not assumed positive U*.

Use reciprocal enstrophy exact differential (1/Z)′=−2P/Z²+2ν A/Z². Young |P|/Z²≤C_P(A/Z²)^(3/4) Z^(1/4) gives ν∫A/Z²≤C(z_min^-1+ν^-3∫Z), with ∫_0^T*Z≤U0/(2ν). Thus ∫|Z′|/Z²<∞ and ∫√(ZA)/X≤Z0 (∫Z ∫A/Z²)^(1/2)<∞. In particular weighted actual off-record |dlogζ|/X ≤ Z0 |Z′| dt/Z²+dX/X² is finite; dX≥0 and ∫dX/X²≤1.

For true differentiated A use GA=<∇N,∇Lu> and Leray L² boundedness. Product estimate ||∇N||₂≤C(||∇u||₄²+||u||∞||∇²u||₂)≤C Z^(1/4)A^(3/4) from Sobolev/Agmon. Therefore

    A′+νB ≤ Cν^-1 √Z A^(3/2).

This is a net actual higher-energy inequality, not a second J_E or D3 spending account. With B≥A²/Z it implies derivative A′≤0 wherever A≥C²ν^-4 M³. The barrier H(M)=max{A0,C²ν^-4 M³} is AC nondecreasing. On {A>H} derivative of (A−H)_+ is ≤0 a.e.; initial 0 gives A≤H on all prefixes, no assumed monotone A. Consequently K≤C(u0,ν)(1+X) and L≤C+log(1+X), so L/X uniformly bounded, ∫L dX/X² finite and L/X→0 if X→∞.

For the weighted j bound divide the same A differential by AX. Let f=log(A/a_min)≥0 and integrate ∫f′/X=[f/X]+∫f dX/X². Thus ν∫ B/(AX) dt≤ data constant +Cν^-1 ∫√(ZA)/X dt<∞. Since 0≤j≤B/A, ∫j/X dt finite. Do NOT infer unweighted ∫j; this diagnostic bound does not allocate j a second time in a master proof.

A′/A positive part weighted by X^-1 is finite from the same A inequality. Since f≥0, exact d(f/X)=f′dt/X−f dX/X² yields finite negative derivative part too. Similarly h=log(AU/z_min²)≥0 has positive derivative part ≤(log A)′_+ since U nonincreasing; exact d(h/X) gives both parts finite. Difference f′−h′=2νc, hence ∫c/X finite even U→0. This proves

    ∫|W| ds/X = ∫ |(log A)′−5μ/3|dt/X <∞,
    ∫|W_J| ds/X ≤ ∫|W| ds/X +2ν∫(j+c)dt/X <∞.

In particular each selected weighted term in the K and W_J exact balance is controlled, including weighted n because n=(n−νj)+νj. No additional J_E/A is financed from these identities: the upper estimates use the same actual net A dynamics. The full signed unweighted source is NOT thereby bounded. Weighted cancellation controls record-geometric storage but the weight integrates even over divergent X: ∫dX/X² finite. Thus NO direct continuation claim, no contradiction to scalar-compatible blowup profiles.

## Exact W and protected W_J differentiated identities

c′=2c(p−νΔ), m′=2m(g−p−νV), γ′=2γ(2p−g−νΔ+νV), g′=T′/A−2g(g−νb). Therefore

    n′=T′/A−2g²+2νg(j+2cδ)−6νcδp+2ν²c[(3−2γ)Δ+γV].

Using μ′=2(P′−νA′)/Z−μ²,

    (W_J)_s =
      2T′/(AZ²)−(10/3)(P′−νA′)/Z³
      −4g²/Z² +4νg(j+2cδ)/Z²−12νcδp/Z²
      +4ν²c[(3−2γ)Δ+γV]/Z²
      −(μ/Z)W_J +(5/3)(μ/Z)².

This exact cancellation removes raw B′; it does not change sign of actual signed T′=GA′ and P′. They are the full nonlinear derivative contractions with pressure and viscosity. The other normalized terms retained together; no invented Riccati damping. W_s=(W_J)_s−2ν[(j−c)′−μ(j−c)]/Z². The latter is not a second estimate using the same j; raw B′ present. No uniform future H^s norm assumed.

## One precise weaker sufficient signed lemma; still OPEN

Let Y_L=UQ=UA/Z^(5/3), Ψ=log_+(Y_L/Z0^(1/3)), Ω={Y_L>Z0^(1/3)}, J=log(1+Ψ). Gram gives Y_L≥Z^(1/3). Exact chain

    J(t)−J(0)+2ν∫_Ω j/(1+Ψ)dt = ∫_Ω W_J/(1+Ψ) ds.

Thus it would suffice to prove the data-dependent signed upper

    ∫_Ω W_J/(1+Ψ) ds ≤ J(t)−Φ(J(t))+C,       Φ(r)→∞,

uniformly up to hypothetical T*: yields Φ(J)≤C+J(0), bounds Ψ and hence Z; H¹ continuation. No assumption U*>0 or bounded K. This lemma is **not proved** here. On true growing records Ψ=log K+(1/3)log X, 1≤K≤C(1+X), hence Ψ lies between (1/3)log X and (4/3)log X+C. Existing weighted controls have weight 1/X; required 1/(1+Ψ) is of order1/log X on records and cannot be deduced from 1/X. These gates are alternative signed ledgers, not stacked budgets. Actual remaining work is the unclosed cumulatively signed nonlinear W_J deficit. Reserve ¾D3 remains untouched.

### Full actual signed nonlinear derivative contractions (no formal C4 assumption)

Let N=−Π(u·∇u), u_t=N−νLu, Π Leray projection. The pressure projection is retained exactly (N=−u·∇u−∇p). For k=1,2 set F_k=<N,L^k u> (F_1=P,F_2=GA=T). N′=−Π(N·∇u+u·∇N)+νΠ(Lu·∇u+u·∇Lu). Since each L^k u is solenoidal and L commutes with Π, one has

    F_k′=||L^(k/2)N||₂²−<N·∇u+u·∇N,L^k u>
          +2ν<Lu·∇u+u·∇Lu−sum_i ∂_i u·∇∂_i u,L^k u>.

This is obtained by combining the signed N′ viscosity term with −ν<N,L^(k+1)u>: use L(u·∇u)=Lu·∇u+u·∇Lu−2 sum_i ∂_i u·∇∂_i u. For k=1 the pairing <u·∇Lu,Lu> vanishes. For k=2 replace last two contractions by ∇(...)·∇Lu; the potentially fourth derivative in u·∇∇Lu cancels because sum_i<u·∇∂_i Lu,∂_iLu>=0. Only (signed) ∂_i u·∇Lu plus the other third spatial derivative terms remain. Nonlinear N derivatives up to second order involve u up to third order, with actual pressure included through Π bounded in Sobolev norms. These identities hold on smooth prefixes and require no *uniform* future H³/C4 estimate. Do not assign each positive square or signed pressure term a new budget; the combined W_J derivative above retains their true signed net.