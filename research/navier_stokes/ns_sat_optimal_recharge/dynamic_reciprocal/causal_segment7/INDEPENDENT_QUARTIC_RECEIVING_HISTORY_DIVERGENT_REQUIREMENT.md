# Addendum: divergent normalized signed quartic receiving-history requirement under record saturation

26 Dec 2026. **DOKAZANO** necessary condition for a hypothetical unbounded-record history with bounded K_rec, not impossibility of such history. Uses exact temporal commutator and inherited/new triad decomposition 8242d1e740f31d160bf2189093f96ed21fb5ae7f. Full J_E/A and ¾D3 protected. No new dissipative debit.

Let b_i be actual full-record stopping times with M(b_i)=M_0(32K_*)^i, K_rec(b_i)≤K_*≥1. Put U_i=U(b_i), c_i=M(b_i)/U_i, and frozen receiving band B_i={c_i/2≤λ≤4K_*c_i}. Nonincreasing U ensures c_{i+1}/c_i≥32K_*; the B_i are pairwise disjoint (upper/lower ratio 8K_*). PZ at b_i and upper tail second-moment Markov give ||u_{B_i}(b_i)||²≥U_i/(8K_*).

Set R_i=c_i/2, h_i=(νR_i)^−1 log√(32K_*U₀/U_i), d_i=b_i−h_i and w_i(s,k)=1_{B_i}(k)e^(−2νλ(b_i−s)). Actual heat survival at d_i ≤√(U_i/(32K*)), so the exact signed weighted transfer on [d_i,b_i] obeys
```
∫ S_{w_i}(u(s))ds ≥ 3U_i/(64K_*).
```
Choose earlier anchor a_i=d_i−τ_i,
```
τ_i=(νR_i)^−1 max(1,log[128 K_* C0 U₀^(3/2) R_i^(1/4)/(3ν U_i)]),
C0=(8π)^−3/4(2e)^−1/2.
```
Both h_i,τ_i→0 even if U_i→0, so a_i>0 eventually. Inherited complete triads from a_i propagate with factor e^(−ν(λ_k+λ_p+λ_q)(s−a_i)); their transfer is exactly S_{w_i}(v_i(s)), v_i=e^(−νL_op(s−a_i))u(a_i). Heat energy smoothing bounds its absolute integral over [d_i,b_i] by 3U_i/(128K_*). Therefore
```
G_i=(1/U_i) ∫_{d_i}^{b_i}[S_{w_i}(u(s))−S_{w_i}(v_i(s))]ds
 ≥3/(128K_*).
```
The difference is exactly true full nonlinear quartic history:
```
(c_F/(2U_i)) Re∫_{d_i}^{b_i}∫(w_i(s,k)−w_i(s,q))
     ∫_{a_i}^s e^(−ν(λ_k+λ_p+λ_q)(s−r)) Q_kpq(r) dr dp dk ds,
```
Q_kpq includes the three full projected nonlinear insertions. Equivalently use unsymmetrized receiver w_i(k) with c_F/U_i rather than the commutator difference; equality uses triad antisymmetry. No denominator division by a mode or phase, no resetting history, no sign assumption on the quartic source. For each actual time s, the unsymmetrized receiver weights of disjoint bands are nonnegative and total≤1 (heat factors≤1) before final energy normalization. The normalized G_i have distinct U_i and inherited anchors a_i; they are distinct signed observables, NOT portions of a previously proved finite absolute quartic action. A common triad may enter different receiver-leg observables, and intermediate N outputs are not separately owned. Therefore do not infer a shared dissipative debit from the sum.

Any arbitrarily large collection of late full record levels has
```
Σ_{i=i₀}^{J} G_i ≥ 3(J−i₀+1)/(128K_*) →∞.
```
This is a genuine necessary **divergent normalized signed quartic Duhamel receiving contribution** for a bounded-shape unbounded-record history, stronger than merely tracking positive instantaneous transfer. No established upper from the existing finite energy and weighted phase action; hence no contradiction yet, no universal regularity claim. This is the actual temporal regeneration requirement which a proposed saturated history must meet.
