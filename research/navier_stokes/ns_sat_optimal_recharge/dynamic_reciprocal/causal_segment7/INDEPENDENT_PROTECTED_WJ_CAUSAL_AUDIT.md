# Independent protected W_J energy-clock audit

26 Dec 2026. **DOKAZANO** identities on nonzero smooth R³ NS prefixes. **NUMERIC** saved periodic native tangent comparison. **OPEN** fixed-history uniform cumulative source. No additional use of J_E/A or reserve ¾D3.

Source commits: ec6901ec9b2d84dea14616841a1e0304dce81fb2, 522dd7eeb549624580ca9e65f0ab589130f31562. Let L_op=-Δ, N=-P_Leray[(u·∇)u], U=||u||², Z=||∇u||², A=||L_op u||², B=||∇L_op u||². P=<N,L_opu>, GA=<N,L_op²u>, g=GA/A,p=P/Z,b=B/A,c=Z/U,m=A/Z,γ=c/m,δ=1−γ,Δ=m−c,V=b−m,j=B/A−2c+cγ=V+Δ²/m≥0. μ=Z′/Z, a₁=A′/A. Exact laws U′=−2νZ, μ=2(p−νm), a₁=2(g−νb). All ratios are well-defined for nonzero finite-energy smooth field on R³, since Z,A>0; zero solution separate. Positive limiting U not assumed.

## Independent algebra

s=∫Zdt≤U₀/(2ν), Q=A/Z^(5/3), W=(a₁−5μ/3)/Z. Then
```
W_J = W+2ν(j−c)/Z = 2[g−νc(3−γ)]/Z−5μ/(3Z)
n   = g−νc(3−γ)
(log(UQ))_s + 2νj/Z = W_J
```
The clamp Ω_L={UQ>Z₀^(1/3)} and Ψ=log_+(UQ/Z₀^(1/3)) satisfy Ψ_s+2ν1_ΩL j/Z=1_ΩL W_J a.e. by absolute continuity. All strict growing records after exceeding Z₀ are inside, because UQ≥Z^(1/3). Ω_L is not a growing-record mask and may contain μ<0. Equality at Z=Z₀ is harmless for a.e. derivative of the running record. Zero solution separate.

To audit the derivative, directly calculate
```
c′ = c(μ+2νc)
γ′ = γ(2μ+2νc−a₁)
j′ = B′/A−ba₁−(2−γ)c′+cγ′
μ′ = 2(P′−νA′)/Z−μ²
n′ = GA′/A−ga₁−ν[(3−γ)c′−cγ′].
```
Since b−cγ=j+2cδ and 3δm−(3−2γ)c+γb=(3−2γ)Δ+γV, expansion gives exactly
```
n′ = GA′/A−2g²+2νg(j+2cδ)−6νcδp
     +2ν²c[(3−2γ)Δ+γV].
```
Then W_J,s=[2n′−2μn−(5/3)μ′+(5/3)μ²]/Z² reproduces
```
W_J,s=2n′/Z²−(10/3)(P′−νA′)/Z³−(μ/Z)W_J+(5/3)(μ/Z)².
```
Raw B′ cancels. No sign assigned to any group, no new physical dissipation. In the alternate derivative of W+2ν(j−c)/Z, the B′ contribution from W_s is −2νB′/(AZ²) while j′ supplies exactly +2νB′/(AZ²). This holds before any upper bound.

## Actual pressure and differential order

Write C=u·∇u and G_j=<N,L_op^j u> for j=1,2. Differentiate G_j and integrate transport by parts using ∇·u=∇·u_t=0:
```
G_j′=<u_t,K_j>,   K_j=−(Du)^T L_op^j u+(u·∇)L_op^j u−L_op^j C.
u_t=−P_Leray C−ν L_op u.
```
The outer projection can drop against L_op^j u and L_op^j u_t; it must NOT drop in u_t. Equivalently <u_t,K_j>=−<P_Leray C,K_j>−ν<L_opu,K_j>. Pressure therefore enters actual differentiated production. For j=2 the transport cancellation is explicit. With repeated indices summed,
```
[Δ²,u·∇]u_i =
 (Δ²u_j)∂_j u_i +4∂_aΔu_j ∂_a∂_j u_i
 +2Δu_j Δ∂_j u_i +4∂_{ab}u_j ∂_{ab}∂_j u_i
 +4∂_a u_j ∂_aΔ∂_j u_i.
K₂=−(Du)^T Δ²u−[Δ²,u·∇]u.
```
All fourth derivatives in the integrated pairing can be transferred once by parts against u_t and accompanying first derivatives. Their products become either D³u D²u u_t or D³u Du ∇u_t. H³(u) on R³ implies Du in L∞, D²u in L⁶, D³u in L², u_t in H¹ (bounded projection H¹), u_t in L³. Holder makes both products integrable. The j=1 formula needs no higher derivative. Smooth prefix justification by integration by parts; H³ evaluation does not establish a uniform H³ bound at a possible terminal time.

## Reproducible saved tangent arithmetic (not interval proof)

Source c7ca5e7, research/DRNAS_EXTREME_HRATIO_D_SIGNED_HISTORY_2026-12-26.json, result.native_Dprime four primary actual anchor records; use scale[0], ν=1e−8, with both derivative routes. Native quantities were evaluated floating, not exact R³ certificates. Computed result:
```json
[
  {
    "t": 0.08635000000000002,
    "WJ": 0.006353466540392356,
    "np": 58.93955267911761,
    "npexp": 58.93955267911741,
    "jp": 23125.80763316373,
    "cp": 1064.9322059486392,
    "gp": -5.451185507382843,
    "WJ_s": -0.00003487214014833661,
    "direct": -0.00003487214014833659,
    "terms": [
      0.000005492722209991441,
      -0.00004988162380678607,
      -0.000031530218093370455,
      0.00004104697954182848
    ],
    "mu": 22.990098154457666,
    "j": 446.34808186004744
  },
  {
    "t": 0.08665000000000002,
    "WJ": 0.0063051294440545445,
    "np": 57.628936418544015,
    "npexp": 57.62893641854334,
    "jp": 23465.16078185283,
    "cp": 1073.8917295607469,
    "gp": -5.4075318208718395,
    "WJ_s": -0.000034449850570875406,
    "direct": -0.00003444985057087535,
    "terms": [
      0.000005296955071008618,
      -0.000049229725411199994,
      -0.00003112100803435559,
      0.00004060392780367157
    ],
    "mu": 23.024054471884128,
    "j": 453.3366098353962
  },
  {
    "t": 0.08675000000000002,
    "WJ": 0.006289073927091697,
    "np": 57.19385569709402,
    "npexp": 57.19385569709371,
    "jp": 23579.324559412576,
    "cp": 1076.8932931583174,
    "gp": -5.393062169291994,
    "WJ_s": -0.00003430963657954583,
    "direct": -0.00003430963657954585,
    "terms": [
      0.0000052328071266904385,
      -0.00004901378524465377,
      -0.000030985477298340705,
      0.00004045681883675821
    ],
    "mu": 23.03529679538236,
    "j": 455.6888297233576
  },
  {
    "t": 0.08685000000000002,
    "WJ": 0.006273046949406562,
    "np": 56.75965471063737,
    "npexp": 56.7596547106374,
    "jp": 23694.01488781882,
    "cp": 1079.9024056162057,
    "gp": -5.37863322679453,
    "WJ_s": -0.0000341697029127279,
    "direct": -0.000034169702912727885,
    "terms": [
      0.000005169205405647656,
      -0.000048798524628812516,
      -0.00003085038281971061,
      0.00004030999913014757
    ],
    "mu": 23.046500803105346,
    "j": 458.05249229896674
  }
]
```
To reproduce:
```js
for (const x of data.result.native_Dprime) {
  const {E,Z,A,B,P,GA,Zprime,Aprime}=x;
  const {Pprime,GAprime,Bprime}=x.scales[0];
  const nu=1e-8,U=2*E,m=A/Z,c=Z/U,gamma=c/m,b=B/A,j=b-2*c+c*gamma;
  const g=GA/A,mu=Zprime/Z,a=Aprime/A,n=g-nu*c*(3-gamma);
  const cp=c*(mu+2*nu*c),gp=gamma*(2*mu+2*nu*c-a);
  const jp=Bprime/A-b*a-(2-gamma)*cp+c*gp;
  const np=GAprime/A-g*a-nu*((3-gamma)*cp-c*gp);
  const W=(a-5/3*mu)/Z,WJ=W+2*nu*(j-c)/Z;
  const direct=(2*(GAprime-nu*Bprime)/A-10/3*(Pprime-nu*Aprime)/Z-a*a+5/3*mu*mu-mu*(a-5/3*mu))/Z**2
    +2*nu*(jp-cp-mu*(j-c))/Z**2;
  const cancelled=2*np/Z**2-10/3*(Pprime-nu*Aprime)/Z**3-mu/Z*WJ+5/3*(mu/Z)**2;
  console.log(x.t,WJ,np,jp,direct,cancelled);
}
```
The maximum observed discrepancy is <6e−20. At .08685 n′≈+56.75965, W_J,s≈−3.4169703e−5, j′≈+23694.0. Positive net n′ may coexist with a weakening positive normalized W_J. No obligatory crossing or long-term decay follows.

## Selected sufficient gate and remaining complement

On a fresh sector of Ω_L, the established tensor cap |g|≤C_T(AB)^(1/4) (C_T=√(3/(10π)), independent audit 9c1047f54a9bedb056be61dd9e75b375e549694d) implies
```
W_J ≤2C_T(AB)^(1/4)/Z +(5/3)(−μ/Z)_+.
```
A bounded right side is a sufficient source-only gate with cost at most C U₀/(2ν), retaining full left j. On μ≥0 the second term is absent; on μ≥0,n≤0 W_J≤0. These are selected sufficient conditions, not unconditional regularity, and the μ<0 region cannot be omitted from Ω_L. An Osgood-weighted variant is valid with integrable coefficient and divergent reciprocal integral. All finite paid gates must be assigned disjoint ownership or their min, not additive duplicate budgets.

The open actual source is the positive/signed upper primitive of W_J on the remaining Ω_L complement, uniformly up to a putative maximal time; bounded clock alone does not provide it. Finite native tangent signs do not settle it. If the primitive is bounded, Ψ is bounded by the clamp and UQ≥Z^(1/3) gives a uniform H¹ bound, then standard strong continuation. The existing original geometric R_rem is not identified with W_J without an explicit bridge. Full J_E/A and ¾D3 remain untouched.
