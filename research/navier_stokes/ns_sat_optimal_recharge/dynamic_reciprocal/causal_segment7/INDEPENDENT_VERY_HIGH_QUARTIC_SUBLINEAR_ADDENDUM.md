# Addendum: very-high external and inserted-intermediate quartic contributions are sublinear

26 Dec 2026. **DOKAZANO** conditional sector removal on hypothetical actual bounded-record-shape saturation history, not a proof of global regularity. Extends bc7984d21c256777f8a347a16e504ba4cb62dfac and a1111a2b5f3ae90770267e66d775dbbdc426b875. Full J_E/A and reserve ¾D3 protected. No fresh dissipative charge.

Use same exact signed new quartic receiving G_i, actual record b_i, M_i=Z(b_i), U_i=U(b_i)>0, c_i=M_i/U_i, X_i=M_i/M0,Y_i=U0/U_i, L_i=1+logX_i+logY_i. Total actual Duhamel window H_i≤C (U_i/M_i)L_i. Assume global K_rec=UA/M²≤K* on windows, as follows in the hypothetical saturated bounded-shape history; no positive energy floor. Thus Z(r)≤M_i,A(r)≤K*M_i²/U_i for each earlier r in window.

Previously removed low external leaves and low collapsed intermediate using threshold Λ_low,i=Λ0(c_i/c0)^θ, θ<1/6 and c0=M0/U0. Now choose upper wavenumber cutoff Λ_hi,i=Λ1(c_i/c0)^β, any fixed β>3/2 and Λ1>0 reference wavenumber. Eventually Λ_hi≥√c_i. At each i keep thresholds fixed throughout its actual history window. Goal remove an actual very-high external leaf (any of four) or very-high inserted intermediate, in the unspent all-deep-high subset, with cumulative o(J).

## 1. Fourier tail norms and full product bound

For real solenoidal f a frequency restriction of u(r), its H¹/H² norms no larger than full. Unit Fourier Cauchy split around any wave-number η:
```
||f||∞ ≤ C[η^(1/2)||∇f||₂ + η^(−1/2)||L_op f||₂].
```
Optimize η=||L_op f||₂/||∇f||₂ to obtain ||f||∞≤C Z^(1/4) A^(1/4). (Zero restriction separate.) For f_H supported |k|≥Λ,
```
||f_H||∞ ≤ C Λ^(−1/2)√A,
||∇f_H||₂ ≤√A/Λ.
```
First is Fourier L¹ from ∫_{|k|≥Λ}|k|^−4=4π/Λ. These bounds also hold after heat and w_s=1_Bi e^(−2νλ(b_i−s)), since their Fourier absolute multiplier ≤1. No need L∞ bounded arbitrary projector, no pressure projection discarded at N.

On each window abbreviate M=M_i,U=U_i,Λ=Λ_hi,i,
```
V∞=C M^(3/4) U^(−1/4), G=C√M,
H∞=C M U^(−1/2)Λ^(−1/2),
HG=C M U^(−1/2)/Λ.
q_i=(√c_i/Λ)^(1/2)≤1.
```
Then H∞/V∞ and HG/G each bounded by constant times q_i (second gives q_i²≤q_i). Use inequalities with these named upper scales, not division by possibly vanishing actual norms. For any restriction f,g of u in this partition, ||B(f,g)||₂≤||f||∞||∇g||₂≤C M^(5/4)U^(−1/4).

## 2. At least one very-high external leaf, exact disjoint ownership

Start only in all external >Λ_low, inserted intermediate >Λ_low partition. Split u_{>Λ_low}=u_mid+u_hi (mid≤Λ_hi, hi>Λ_hi). The true inner pair:
B(u_hi,u_{>Λ_low})+B(u_mid,u_hi) owns first/second high inserted external leaf without duplication. Remaining B(u_mid,u_mid) has inserted leaves not very-high; expand the two outer linear slots and assign first very-high one, leaving both mid. Apply already-defined output >Λ_low filter to all inner products; L² contraction.

For actual inserted pair with at least one hi leaf,
```
||N_insert-hi||₂ ≤ H∞ G + V∞ HG ≤ C M^(5/4)U^(−1/4) q_i.
```
After heat it remains valid. Full physical quartic differential B(z,v), B(v,z), B(v,v) with the appropriate w_s pairings; middle term transfers derivative from z to w_s v by solenoidal skew. All bounds take one v in L∞ and derivative v in L², z in L². If an outer leaf is hi (and inserted pair mid), that preceding product is bounded by H∞ G or V∞ HG instead of V∞ G. This works also when hi is receiving linear factor w_s v_hi (use Fourier high-tail bounds above), and if derivative falls on hi use HG. Thus every term of this disjoint very-high-external group admits shared absolute bound
```
|Q_very-high-ext| ≤ C M^(5/2) U^(−1/2) q_i.
```
Double time volume ≤H_i²/2 and final U_i normalization yield
```
|G_i(very-high ext)|≤C M^(5/2)U^(−1/2) q_i H_i²/U
                   ≤C U_i c_i^(3/4) Λ_hi,i^(−1/2) L_i².
```
Because c_i/c0=X_iY_i→∞, U_i≤U0 and β>3/2, RHS→0 uniformly even U_i↓0; power 3/4−β/2<0 dominates logarithms. Hence sum of absolute contributions from this actual disjoint group o(J). No use of C4 or any additional norms beyond window shape bound.

## 3. Very-high collapsed inserted intermediate

After removing very-high external leaves, all four external fields are u_mid (between cutoffs). Inserted pair B(u_mid,u_mid) still may have combined output |k|>Λ_hi (bounded by 2Λ_hi but not automatically excluded). First preserve earlier >Λ_low restriction, then split inserted output into >Λ_hi and remaining. This does not overlap prior very-high external ownership.

Exact Leibniz and Leray H¹ contraction give
```
||∇ B(u_mid,u_mid)||₂
≤ C (||∇u_mid||₄²+||u_mid||∞||D²u_mid||₂)
≤ C Z^(1/4) A^(3/4)
≤ C M^(7/4)U^(−3/4).
```
Sobolev interpolation for ∇u_mid uses only H¹/H² contraction. For high inserted output z_hi, heat and cutoff imply
||z_hi||₂≤C M^(7/4)U^(−3/4)/Λ_hi.
Other linear fields remain bounded by V∞,G. Again middle derivative moves by skew and w_s contraction. Thus quartic magnitude ≤C M^(5/2)U^(−1/2)(√c_i/Λ_hi). Final normalized double integral gives
```
|G_i(very-high intermediate, other leaves mid)|
≤C U_i c_i Λ_hi,i^(−1) L_i²=o(1)
```
already for β>1; same β>3/2 suffices. No new dissipation square. If inserted output is the final receiver itself, receiving band w_s already vanishes above Λ_hi for all sufficiently late i, but bound does not require that observation.

## 4. Remaining actual linear required receiving sum

All four removal groups are disjoint by sequential priority:
1. any low external leaf;
2. all external > low but inserted intermediate low;
3. all prior conditions satisfied but any very-high external leaf;
4. all four external between cutoffs but inserted intermediate very-high.
Remaining: all four external |r_j| and the substituted intermediate wavevector lie in the window [Λ_low,i,Λ_hi,i] (boundaries assigned half-open consistently), hence all outer triad legs there as well. Each removed group's absolute normalized quartic contributions sum o(J), while exact full G_i≥3/(128K*) at late record levels. Thus actual remaining signed sum ≥3J/(128K*)−o(J). This is a genuine conditional narrowing of the dynamical obstruction, not universal upper. Receiving wave number≈√c_i still lies deep inside the broad exponent window θ<1/6, β>3/2; no proof of comparable-scale localization or sublinear remaining sum. Same-radius and signed permutation cancellations from earlier identities remain intact. No global regularity claim. 
