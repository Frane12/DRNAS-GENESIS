# CORE: Relative orthogonal feedback, exact derivative and counter-regimes

Scope: smooth unforced Navier–Stokes on R³, ν>0, L=−Δ and N=−Leray(u·∇u). Raw moments U=2E, Z, A, B are ⟨L^j u,u⟩ for j=0..3. All identities are on the smooth existence interval. This is a new source selector, not closure or a new charged viscosity.

## Exact evolution and its order limitation

m=A/Z, c=Z/U, Δ=m−c, V=B/A−m, G=UA−Z², F=UB−ZA, ell=F/G=m(1+V/Δ), pi=cmV/Δ. R=(L²−ell L+pi)u, R⊥u,Lu. P=⟨N,Lu⟩, GA=⟨N,L²u⟩, S_o=GA−ell P=⟨N,R⟩. At nonzero R³ datum G>0 by strict Fourier Cauchy. On ell P>0 define r=−S_o/(ell P)=1−GA/(ell P). Exact:
    
    r' = −GA'/(ell P) + (1−r)(ell'/ell + P'/P).
    G' = U'A+UA'−2ZZ'; F'=U'B+UB'−Z'A−ZA'
    ell'=(F'−ell G')/G
    U'=−2νZ; Z'=2P−2νA; A'=2GA−2νB;
    B'=2⟨N,L³u⟩−2ν⟨L⁴u,u⟩.
    ell' = 2(⟨(L−c)N,R⟩−ν||R||²)/(A−cZ).
    N_t=−Leray[(u_t·∇)u+(u·∇)u_t].
    P'=⟨N_t,Lu⟩+⟨N,L u_t⟩;
    GA'=⟨N_t,L²u⟩+⟨N,L²u_t⟩.

No estimate of B' by U,Z,A,B alone follows, since its actual viscous derivative includes raw C4. The Gram identity retains that term as a nonnegative quadratic ||R||², not a proof of its cumulative upper bound. In particular do not use a fourth raw moment bound in continuation. r singular at P=0; use undivided GA=ell P+S_o on that complement.

Physical decomposition without losing the pressure:
 D_t=∂t+u·∇, a=−∇p+νΔu; −Δp=tr((Du)²). Write Du=S+Ω, ω=curl u, K=∇²p; D_tω=Sω+νΔω, D_tS=−(S²+Ω²)−K+νΔS. For P=∫ω·Sω, transport integrates away, Ωω=0:
 P'=∫|Sω|²−ω·Kω +ν∫(2(Sω)·Δω+ω·ΔS ω).
 For GA=−∫Δu_i [2∂_jb_k∂_{jk}u_i+Δu_k∂_ku_i] with b=u, differentiate all three factors materially. In detail the replacement rules are
 D_t∂_ju=∂_ja−(∂_ju_k)∂_ku,
 D_t∂_{jk}u=∂_{jk}a−∂_{jk}u_l ∂_lu−∂_ju_l ∂_{lk}u−∂_ku_l∂_{jl}u,
 D_tΔu=Δa−Δu_l∂_lu−2∂_ju_l∂_{jl}u.
 Thus each replacement decomposes into pressure derivative, viscous derivative and signed deformation/transport commutator; full divergence-free advection integrates away, not the differentiated commutators. This is equivalent to the projected tangent formulas, and does not assert component signs. The time-evolution formula still uses higher derivatives and is NOT a raw-C4-free upper bound.

Lower-order endpoint alternative: evaluate U,Z,A,B,P,GA directly on smooth endpoint fields in H³, via exact projected N or GA cubic differentiated convection. r(t+h)−r(t)=[GA(t)ell(t+h)P(t+h)−GA(t+h)ell(t)P(t)]/[(ell P)(t)(ell P)(t+h)], no derivative of B. The actual Duhamel law for u(t+h) transports all modes and error, so conditional validated H³ endpoint/interval enclosures suffice without using C4. It does not by itself give uniform H³ near a possible singularity or a bound on variation of r.

## Exact rational adversarial witnesses

On normalized periodic 2π box let u=(0,a(t)sin x,Re(i e^{iy}Σ_j C_j(t)e^{ijx})). Pressure constant; this solves full 3D NS with a=e^{−νt}, C'_j=−a(C_{j−1}−C_{j+1})/2−ν(1+j²)C_j, no omitted modes. Initialize a=1,C0=−1,C±1=±ε/2,C±2=−η/2 and others zero, ν=1/100. N_j=−a(C_{j−1}−C_{j+1})/2; N'_j=ν a(C_{j−1}−C_{j+1})/2−a(C'_{j−1}−C'_{j+1})/2. For k=0..3 raw moments =a²/2+Σ(1+j²)^k C_j²/2; moments' =−ν a²+Σ(1+j²)^k C_j C'_j. P,GA =Σ(1+j²)^k C_j N_j/2 for k=1,2. Derivatives use Σ λ^k(C'_j N_j+C_jN'_j)/2. These finite sums include all generated modes at this instant. No reset. AV'=B'−2mA'+m²Z'; (ZΔ²)'=Z'Δ²+2ZΔ(m'−c'). D=.5(A'/A−Z'/Z).

Rows, in order (ε,η)=(2,1/2),(3,1/2),(1,−1/2):
```json
[
  {
    "U": "33/16",
    "Z": "53/16",
    "A": "105/16",
    "B": "269/16",
    "Ud": "-53/800",
    "Zd": "259/160",
    "Ad": "6331/800",
    "Bd": "28103/800",
    "P": "7/8",
    "GA": "33/8",
    "Pd": "97/160",
    "GAd": "4959/800",
    "ell": "207/41",
    "ellp": "138324/42025",
    "r": "32/483",
    "rp": "-172019/1166445",
    "d": "49892/139125",
    "AVp": "1422167/140450",
    "JDp": "4239954976/2523675825"
  },
  {
    "U": "53/16",
    "Z": "93/16",
    "A": "185/16",
    "B": "429/16",
    "Ud": "-93/800",
    "Zd": "383/160",
    "Ad": "9471/800",
    "Bd": "42283/800",
    "P": "21/16",
    "GA": "99/16",
    "Pd": "143/160",
    "GAd": "8601/800",
    "ell": "1383/289",
    "ellp": "12671424/2088025",
    "r": "48/3227",
    "rp": "10849086/52067645",
    "d": "131632/430125",
    "AVp": "13168679/864900",
    "JDp": "84539118967/64381858650"
  },
  {
    "U": "21/16",
    "Z": "29/16",
    "A": "57/16",
    "B": "173/16",
    "Ud": "-29/800",
    "Zd": "43/800",
    "Ad": "-1073/800",
    "Bd": "-1921/160",
    "P": "1/16",
    "GA": "-9/16",
    "Pd": "179/800",
    "GAd": "237/160",
    "ell": "495/89",
    "ellp": "-330048/198025",
    "r": "144/55",
    "rp": "-2171054/226875",
    "d": "-8392/41325",
    "AVp": "-109769/16820",
    "JDp": "-716870881/389425050"
  }
]
```

Rows1,2 active record at initial time, positive P, D, GA, both physical gradient channels growing; r>0 but r' has opposite signs. Thus mandatory growth or decline of relative compensation fails, even with both gradient channels growing. Row3 r>1 and GA<0 while Z'>0: actual net source can be nonpositive, yet r' negative and both gradient channels weaken. Strict signs persist for a short interval of each same solution. Compact finite-energy R³ examples follow from the previously proved slow-envelope curl localization of exact periodic amplitude family at fixed ν (dd457dde; all smooth modes and moments including derivatives), selecting thin transition then large L. Ratios normalized by volume, r and r' converge; these are finite histories, not fixed-data infinite records. No global, time-uniform compensation is refuted or established.

## Source-only selector on fresh actual complement

Use z=Z/M, X=M/M0, H=ν⁴A/(M²Z), v=V/m, δ=Δ/m, γ=c/m, τ'=M²/ν³. For P>0 and exact r, with K6=C6^(3/2), existing bound P/Z≤K6(ZA)^(1/4)√Δ gives
 (GA/A)_+/τ' ≤ (1−r)_+ K6 H^(3/4)√z(√δ+v/√δ).
 r≥1 is free (nonpositive GA). Otherwise insert this smaller upper in established fresh clock and price tests: ≤ C z(1+H)/X or ≤ L H(v+1+γ)/X. This retains the complete prior gradients and D3; take source-only union prior selectors, mutually exclusive ownership. A fresh slack-only alternative if (1−r)_+ell P/A ≤ ε ν cΔ/m gives whole physical J_E/A plus remaining (1−ε) slack, only if not previously spent and on disjoint selector. Neither r≈1 in a finite sample nor positive r' implies eventual crossing/dominance; no lower bound for P or Δ on all histories. Uncovered joint signed source remains open. None of these selectors double-charge dissipation.
