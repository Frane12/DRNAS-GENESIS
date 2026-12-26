# Independent full zero-sum quartic kernel, exact time weights, and deep-low leaf sublinear sector

26 Dec 2026. **DOKAZANO** kernel identities, actual receiving-channel cancellations, and conditional low-leaf o(J) estimate for globally bounded K_rec saturated histories. **OPEN** full all-four-high cumulative sublinear upper. Preserve original full J_E/A and ¾D3. Prior full triad Duhamel and divergent required regeneration 8242d1e740f31d160bf2189093f96ed21fb5ae7f, 7d41623d2d799e5fef5fe710f2b66f72d6d7e788. This does not claim regularity.

## 1. Full pressure-bearing quartic external-mode representation

Unitary Fourier c_F=(2π)^−3/2, F=û, λ_k=|k|². Exact full Nhat_p=−i c_F Π_p∫(b·F_a)F_b da with b=p−a. For outer triad k=p+q, cubic C=−i(q·F_p)(conj F_k·Π_kF_q); exact C′+νσ C=Q, σ=λ_k+λ_p+λ_q, Q=Q_p+Q_q+Q_k with each substitution of N in the indicated leg. Substituting full N gives zero-sum quartet r1+r2+r3+r4=0. Denote F_i=F(r_i), r4=−r1−r2−r3, dot products bilinear (complex conjugation encoded by F(−r)=conj F(r)).

- p insertion: p=r1+r2, q=r3, k=−r4. Kernel without common −c_F is
  (r2·F1)(r3·Π_p F2)(F4·Π_k F3).
- q insertion: p=r1, q=r2+r3, k=−r4. Kernel without common −c_F is
  ((r2+r3)·F1)(r3·F2)(F4·Π_kΠ_q F3).
- k-conjugate insertion: p=r1, q=r2, k=r1+r2=−r3−r4. Kernel without common −c_F is
  (r2·F1)(r4·F3)(Π_k F4·Π_k F2).
  Here the negative sign results after converting the conjugate N_k formula from original +c_F times b·conj F_a to b=−r4. Receiver k is an intermediate sum, not necessarily a quartet external leaf.

Each integration transform to independent dr1 dr2 dr3 has absolute determinant one. At zero combined wavevector the nonlinear mean is zero by divergence; define Π_0 arbitrarily consistently, never introduce singular 1/|k| denominators without the projector. All intermediate pressure projectors retained. Outer c_F from convolution/S_w makes common integrated coefficient −c_F² for these explicit kernels. If Q_p etc denote the already integrated substitution including −c_F, there is only one further c_F factor.

Exact full donor/receiver permutation symmetrization is 1/24 sum over all permutations π of r1,...,r4 of each of the above three kernels times **its own** receiver k,p,q and time kernel. Permuting leaves preserves quartet measure (r4 determined) but can alter collapsed intermediate mode, σ and receiver. Do not equate time weights from different channels without proof. For example channel r1+r2 vs opposite collapsing choice has σ=λ_{r1+r2}+λ3+λ4 versus λ_{r1+r2}+λ1+λ2; these need not agree.

## 2. Exact time kernel and receiving/advected cancellation

For a fixed receiving band B_i at actual record b_i, last heat window [d_i,b_i], earlier actual anchor a_i, final energy U_i, w_i(s,k)=1_{B_i}(k)e^(−2νλ_k(b_i−s)). The normalized new quartic receiving contribution is
```
G_i=c_F Re∫ K_i(k,p,q;r) Q_kpq(r) dp dk dr,
K_i=1_Bi(k) 1_[a_i,b_i](r)/U_i
      ∫_{max(d_i,r)}^b_i exp(−2νλ_k(b_i−s)−νσ(s−r)) ds.
```
For τ=b_i−max(d_i,r)≥0, exact scalar kernel:
```
K_i=1_Bi(k)1_[a_i,b_i](r) e^(−νσ(b_i−r))/U_i
     · [expm1(ν(σ−2λ_k)τ)/(ν(σ−2λ_k))].
```
At σ−2λ_k=λ_p+λ_q−λ_k=−2p·q=0 use continuous limit τ. Both signs of p·q allowed, full heat kernel nonnegative. Handle σ=0 trivially by zero-mode interactions. This formula includes the last-window cutoff and earlier anchor, no missing Duhamel endpoints.

Let K_tot=Σ_i K_i, with receiving bands disjoint (factor 32K* record stops). Then each ordered receiving k has at most one owner i, even overlapping time windows. Pair transform (k,p,q)→(q,−p,k) preserves σ and measure. Reality and p·F_p=0 imply Q_p transforms to −conj Q_p and Q_q,Q_k swap with negative conjugates. Consequently the fully summed actual signed source reduces exactly to
```
Σ_i G_i = c_F Re∫ [K_tot(k,p,q;r)−K_tot(q,−p,k;r)] (Q_p/2+Q_q) dp dk dr.
```
This is the same shared cancellation as B(u,N)+<N,wN> in physical commutator form. Do not treat Qp,Qq,Qk as independent positive actions. After receiver difference at most two owner indices can occur for a pair. With equal λ_k=λ_q, both radial receiving owners and kernels coincide, so difference is exactly zero regardless of phases or mediator. For k,q within the same owner band,
```
K_i(k)−K_i(q) = 1/U_i ∫ e^(−νσ(s−r))
 [e^(−2νλ_k(b_i−s))−e^(−2νλ_q(b_i−s))] ds
```
(with same time limits), sign opposite λ_k−λ_q, magnitude ≤
2ν|λ_k−λ_q|/U_i ∫ (b_i−s)e^(−2ν min(λ_k,λ_q)(b_i−s)−νσ(s−r))ds.
Sharp cross-band edge and different owner times do not share this small-factor bound; need actual smooth ownership or retain discontinuity. Equal-radius cancellation survives all full quartet permutations, but no universal extra cancellation across channels with different σ follows.

### Exact resonant regression

At t=0 of periodic true 2D3C u=(0,sin x,sin y), both occupied λ=1; N=−sin x cos y e3 entirely λ=2, pressure constant. With spatially averaged Fourier convention, U=1 and ||N||²=1/4. Receiving band 3/2<λ<5/2 has u_B=0; Qp and Qq vanish against missing receiver, Qk summed is precisely <N,P_B N>=1/4. Every generating triad into λ_k=2 has λ_p=λ_q=1, σ=4=2λ_k. Thus exact resonant time kernel is τ e^(−4ν(b_i−r))/U_i, and weighted full quartet density at r=0 is this positive factor times 1/4. The complete donor/receiver permutations cannot universally cancel a selected receiving quartic kernel. All-mode unweighted cancellation remains exact. This is actual local periodic NS response, not bounded-shape singular record, not general pressure-bearing R³ counterexample.

## 3. New low-external-leaf sublinear cumulative estimate

Assume hypothetical actual saturated smooth history with **global** K_rec(t)=UA/M²≤K_* on the smooth prefix. This follows bounded log_+K_rec under the saturation ledger, but does NOT follow from an endpoint-only K bound. All actual record b_i with M_i=M(b_i)→∞, U_i=U(b_i)>0 (no uniform floor). Use the prior finite receiving band heat windows and earlier-anchor constants from 7d41623. Let H_i=b_i−a_i their total length, X_i=M_i/M0, Y_i=U0/U_i≥1. Substituting R_i=M_i/(2U_i) into the explicit logarithmic time lengths gives
```
H_i≤C (U_i/M_i) L_i,  L_i=1+log X_i+log Y_i.
```
All logarithms of ratios dimensionless; C depends only on fixed reference units, ν,U0,M0,K*, not on record index. This remains true when U_i→0. Record b_i is actual, so on earlier window Z(r)≤M(r)≤M_i and U(r)≥U_i, A(r)≤K_*M_i²/U_i.

For each i fix a wave-number threshold Λ_i>0 across its full window. Let u_l=P_{|k|≤Λ_i}u, u_h=u−u_l (both solenoidal). Exact disjoint low-leaf decomposition of quartic insertion:
```
N_l=B(u_l,u)+B(u_h,u_l),   N_h=B(u_h,u_h), N=N_l+N_h.
```
Terms with inserted N_l own those quartets with at least one of the two inserted leaves low. Terms with N_h retain high inserted leaves; split the two other linear u slots using first-low ownership, and exclude all-high. This gives EXACT partition into all-four-high and at-least-one-low; no double debit or independent overlapping quartet copies. Each insertion has two linear slots outside N, so first-low uses finite terms.

At past r and s≥r write τ=s−r, v=e^(−νL_opτ)u(r), z=e^(−νL_opτ)N(r); outer receiver weight is w_s=1_Bi e^(−2νλ(b_i−s)). The full integrated Q kernel can equally be evaluated as physical three terms
```
Q_{w_s,τ} = <B(z,v)+B(v,z),w_s v> + <B(v,v),w_s z>.
```
This is the triad heat product with actual N insertion, NOT N(v); Leray projection retained in N and B. Use exact skew pairing for middle term to move derivative off z:
<B(v,z),w_s v>=−<z,B(v,w_s v)>.
All bounds below estimate the previously defined disjoint low-leaf part, not independent channel upper bounds on all quartets.

### Inner-low bounds

Fixed sharp Fourier volume gives, by unitary Fourier Cauchy,
||u_l||∞≤C Λ_i^(3/2)√U0,
||∇u_l||∞≤C Λ_i^(3/2)√Z
(use derivative L² rather than weaker Λ_i^(5/2)√U0). Hence
||N_l||₂≤C Λ_i^(3/2)√U0√Z.
Heat propagation is L² contractive. Full other v satisfies
||v||∞, ||w_s v||∞≤(8πντ)^−3/4√U0,
||∇v||₂, ||∇w_s v||₂≤√Z.
The w_s L∞ estimate follows Fourier L¹ with symbol ≤1, NOT L∞ bounded projector. Pair all three Q terms after transport integration by parts:
```
|Q_inner-low|≤C_ν,U0 Λ_i^(3/2) M_i τ^(−3/4).
```
Integrate over a_i≤r≤s≤b_i with s≥d_i, dominated by full triangle. ∫∫(s−r)^−3/4 dr ds≤C H_i^(5/4), finite at τ=0. Divide by U_i:
```
|G_i(inner-low)|≤C Λ_i^(3/2) M_i H_i^(5/4)/U_i
≤C Λ_i^(3/2)(U_i/M_i)^(1/4) L_i^(5/4).
```

### Outer-low bounds

When inserted leaves are high, use N_h (not N) estimate separately:
||N_h||₂≤||u_h||₆ ||∇u_h||₃≤C Z^(3/4) A^(1/4).
Sharp projection need not be bounded L^∞ or arbitrary L^p; H^s norm decreases and Sobolev interpolation acts on filtered field itself. Thus ||z_h||₂≤C M_i^(5/4) U_i^−1/4 by K_rec bound on the time window. In each term with at least one other low slot v_l or w_s v_l, fixed-threshold Bernstein gives its L∞≤CΛ_i^(3/2)√U0 and derivative L∞≤CΛ_i^(3/2)√Z. These are valid under heat and w_s via Fourier L¹. Use the other full/high v slot in L² or H¹, integrate derivative off z by skew transport as before. Hence
```
|Q_outer-low|≤C Λ_i^(3/2) √M_i ||N_h||₂
             ≤C Λ_i^(3/2) M_i^(7/4) U_i^−1/4.
```
Double time volume ≤H_i²/2. Normalized:
```
|G_i(outer-low)|≤C Λ_i^(3/2) M_i^(7/4) H_i²/U_i^(5/4)
≤C Λ_i^(3/2) M_i^−1/4 U_i^(3/4) L_i².
```
All constants fixed. No energy-floor assumption, no C4 or new J_E use.

### Growing cutoff and actual sublinear removal

Choose reference wave-number Λ0>0 and any θ<1/6, Λ_i=Λ0(X_iY_i)^θ (equivalently Λ0(c_i/c0)^θ with c0=M0/U0). Then total absolute integrated low-leaf contribution
```
|G_i(low leaf)| ≤ C Λ_i^(3/2)[(U_i/M_i)^(1/4)L_i^(5/4)
                              +M_i^−1/4 U_i^(3/4)L_i²]
             ≤C' (X_iY_i)^(3θ/2−1/4) L_i² →0.
```
Use X_i→∞, Y_i≥1; the second power has extra factor Y_i^−1/2≤1. This is uniform even U_i→0 because log grows more slowly than any power of X_iY_i. The earlier threshold α<1/10 with Λ^(5/2) bound also works, but the derivative L² Bernstein improves to θ<1/6.

Therefore ∑_{i0}^J |G_i(low leaf)|=o(J) by Cesàro. Since actual full signed G_i≥3/(128K*) on each late receiving level, the true all-four-external-high sector must satisfy
```
G_i(all 4 |r_j|>Λ_i) ≥3/(128K*)−o(1),
Σ G_i(all-high) ≥(3/(128K*))J−o(J).
```
All four external inputs must therefore grow beyond a quantified cutoff along the required late regeneration. This is a genuine sublinear result only for the deeply low leaf contribution, derived from actual full temporal kernels and NS. It does NOT prove sublinear cumulative bound for full quartic source: receiving scale wavenumber≈(X_iY_i)^(1/2), still a wide genuinely high-to-high region including disparate scales and intermediate collapsed low modes. The intermediate sum inside Π may be low even when all external leaves are high; not excluded here. Equal-radius receiver cancellation remains available there but not sufficient globally. No universal closure, no double spending of full J_E/A or ¾D3.
