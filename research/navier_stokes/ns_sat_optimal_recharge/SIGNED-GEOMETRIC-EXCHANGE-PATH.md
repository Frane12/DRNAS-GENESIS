# Signed geometric-pressure exchange path and record-block budgets
24 Dec 2026. **Exact consequence of previous CAUSAL-RAW-STOCK-BUDGET.md**, on smooth rapidly decaying unforced R³ prefixes with fixed regularization ε,δ>0 and ν>0. All previous 276 exact tests/closed sectors retained. This result separates actual component evolution from normalizer decline and from enstrophy already present in the stock. It is not a new Lyapunov proof of global regularity, or a claim that the directed exchanges are one-way.

## Nonnegative component stores; three exact exchange edges
Use the previous notation g=|ω|², ξ=ω/|ω| on g>ε, α=ξ·Sξ, s=(I−ξξᵀ)Sξ, planar tracefree T, K⁰ traceless pressure Hessian, p∥=ξ·K⁰ξ, p⊥=(I−ξξᵀ)K⁰ξ, Cω=ν(I−ξξᵀ)Δω/√g. Use the same χ(g), zero for g≤ε. Define four nonnegative stores
```
A=∫χ α²/2,       U=∫χ(5/12)|s|²,
V=∫χ g/12,       W=∫χ(5/12)[p∥+sqrt(|K⁰|²+δ²)].
```
Thus S_raw=A+U+V+W. Every store is individually bounded by S_raw≤C M(1+L), by the already proved endpoint estimate, no new assumptions. Define signed exchange edges
```
X=(5/3)∫χ α|s|²,   Y=(1/6)∫χ αg,   Q=(5/6)∫χ s·p⊥.
```
The exact local tensor identities and periodic/whole-space transport cancellation give
```
A′ = F_A + X − Y + V_A + C_A
U′ = −X − Q + V_U + C_U
V′ = Y + V_V + C_V
W′ = F_W + Q + V_W + C_W
```
Here every C_i is the exact moving-cutoff integral ∫χ′(g)D_tg r_i, not an optional error. The signed external (to these stores, not external forcing) sources are
```
F_A = ∫χ[−α³/2 + α|T|²/3 − α p∥]
F_W = (5/12)∫χ[ξ·D_tK⁰ξ + K⁰:D_tK⁰/sqrt(|K⁰|²+δ²)]
V_A = ∫χ α V_α, V_α=νξ·ΔSξ+2s·Cω
V_U = (5/6)∫χ s·[νΔSξ+(S−αI)Cω]
V_V = (ν/6)∫χ ω·Δω
V_W = (5/6)∫χ Cω·p⊥.
```
Every occurrence of X,Y,Q has an equal opposite occurrence. These are geometric-stock exchange rates, **not additional kinetic-energy transfers or physical dissipation**. In the actual periodic extreme witness, Q is negative (pressure stock feeds transversality), X is positive (transverse feeds axial), and Y is positive (axial feeds vorticity inventory) at the sampled .051525 checkpoint. No directional assumption is used in the theorem.

## Exact closed path cuts through all complete record blocks
For each store R_i≥0, R_i≤S_raw gives on complete record block I_n=[t_n,t_(n+1)], M(t_n)=2^n Z₀, including *all dips and recharges*,
```
|∫_{I_n} R_i′/M² dt| ≤ C_ε,δ,u₀,ν (n+1) 2^(-n).
```
The proof is the exact integration by parts of the preceding raw-stock theorem, applied to each nonnegative summand (and nonnegative sums), so no separate reserve is spent. Denote by ⟦f⟧_n the signed integral ∫_{I_n} f/M² dt, and e_i=V_i+C_i. Three nested cuts of the exchange path W–U–A–V now have **genuinely summable signed defects**:
```
|⟦F_W + Q + e_W⟧_n|                   ≤ C(n+1)2^(-n)
|⟦F_W − X + e_W+e_U⟧_n|                ≤ C(n+1)2^(-n)
|⟦F_W + F_A − Y + e_W+e_U+e_A⟧_n|      ≤ C(n+1)2^(-n)
|⟦Y + e_V⟧_n|                          ≤ C(n+1)2^(-n).
```
Exactly the same cut estimates hold with the actual causal record kernel w_t(s)=(M(s)^(-2)−M(t)^(-2))/4 in place of M^(-2), on each complete block (or last truncated block): integrate [w_t R_i]_a^b + ∫ R_i dμ, with dw_t=−dμ=−dL/(2M²). The boundary terms and measure terms are O((n+1)2^(-n)), uniformly in observation time t. Each equality before estimating is respectively (W)', (W+U)', (W+U+A)', V'. This identifies the signed pressure-to-vorticity path and its exact boundary/cutoff/diffusion ledger; it does not posit causal monotonicity or make separately positive quantities disappear. Arbitrary unions of complete record blocks obey the corresponding bound by summing these absolute *block totals*. Arbitrarily selecting only positive subintervals does not.

## Remove the redundant enstrophy component before interpreting a physical brake
V=Z/12−V_low with V_low=(1/12)∫(1−χ)g≥0. Exact:
```
V′=H/6−V_low′;       (A+U+W)′=S_raw′−H/6+V_low′.
```
On advancing records, the uncut inventory rate has the exact already redundant action ∫_{records} H/(6M²)dt=(1/12)(1/Z₀−1/M(t)), since Z′=M′ there. This is purely a record inventory identity, no dissipative debit; do not extend it to the cutoff derivative on arbitrary subsets. V_low≤M/12, so its complete signed block derivative is summable by the same integration by parts, with O(2^(-n)) bound. On the observed periodic fields whose χ=1 at all sample quadrature points, V′=H/6 for the filtered field. An increase of V is **enstrophy inventory growth itself**, not an independent pressure/geometric reservoir. Numerical diagnostics must report actual (A+U+W)′ and V′ separately. χ≠1 or a moving χ threshold requires the boundary terms, never omit them.

## Relative relevance to the proven energetic record cost
For actual complete doubling block with c_n=ν∫_{I_n}Z dt and advancing-record J_r increment, previous rigorous inequality gives
```
c_n ΔJ_r,n ≥ ν(log 2)²/4.
```
Consequently each signed weighted store or path-cut defect B_n above obeys
```
|B_n|/ΔJ_r,n ≤ C' c_n (n+1)2^(-n).
```
This tends to zero if infinitely many records occur (indeed c_n≤E₀) and the signed defects are absolutely summable in block index. Thus the closed pressure/geometry storage derivative itself cannot be the dominant divergent contribution needed to finance hypothetical unlimited records. A successful closure must control the *remaining actual source* in the joint P′/D′ record identity, rather than relabel a bounded endpoint derivative as a macroscopic physical brake. The generic active HF signed source has **not** been identified with these path-cut combinations, so no upper bound for total J_r is claimed.
