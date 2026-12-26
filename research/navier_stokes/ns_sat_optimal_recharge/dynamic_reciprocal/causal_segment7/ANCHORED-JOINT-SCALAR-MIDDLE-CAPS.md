# Joint scalar middle-band caps and genuine final clamp allocation
This coordinates the previously proved adaptive source-radius, adaptive pair-radius and adaptive receiving-frequency sectors. Exact geometry of remaining band and a further small receiver allocation; no inferred recovery or full production bound.

Use fixed original reference units, a=A2/M², d=sqrt[(Z+a)/(ZA2)], d_eff=max(Q^-3/2,d) when ZA2>0 (zero fluid/source otherwise). Let s_j=r_j/R0, δ≥1/2, L_* and K_* fixed constants, Rc=R_j^c. The anchored source allocation radius after all adaptive extensions is exactly
L_ad=min(Rc,L_* s_j^δ d_eff),
because L_next=min(Rc,L_*s_j^δ Q^-3/2). The old adaptive high receiving threshold is exactly
K_ad=max(2Λ_j,K_* s_j^-δ/d_eff),
since its base threshold K_j=K_*s_j^-δ Q^3/2≥2Λ_j. Here choose the newest proven fixed low scalar receiver Λ_j=Λ0 s_j^-1/2, or keep the actual previously credited high threshold with its original low-receiver floor; the exact overlaps of the endpoint low receiver were already specified in its proof. The pair radius from 452dc792 is R_pair=max(R_prev,min(R0,c_pair d)), with actual previous radius/margins R_prev comparable Q^-3/2. All constants fixed. Only shells r_j>R_pair remain (pair-radius assignment taken first) and only source if L_ad<Rc.

## New receiver clamp without overlap
One may lower the high receiver floor from 2Λ_j to Λ_j. Set
K_new=max(Λ_j,K_*s_j^-δ/d_eff).
On the small extra band K_new≤|k|<K_ad (when nonempty) within original scalar receiver masks, same derivative-tail proof as ANCHORED-ULTRAHIGH-ADAPTIVE-SCALAR-RECEIVER-CLOSURE.md applies. In detail the band is nonempty only if K_*s^-δ/d_eff<2Λ_j; K_new is at least that candidate. There are two cases:
* d_eff=Q^-3/2, then the candidate equals K_j≥2Λ_j, so band empty.
* d_eff=d>Q^-3/2, then K_new≥K_*s^-δ/d and absolute full high-input pressure pairing ≤C K_new^-2 Z A2≤C s^(2δ)(Z+a), by the already proved adaptive high receiving estimate.
Sum before time; same clocks. Subtract previous SOURCE allocations on the same restricted receiver, and any already credited high receiver overlap if the old floor was chosen before the latest endpoint low receiver. Keep pair-radius complement, exclude all previously closed low receiver (new band starts at Λ_j). No time differentiation of any adaptive threshold, no double count. This genuine extra clamp band only removes an artificial factor-two gap in the receiver floor.

## Actual joint surviving caps
After that allocation, nonempty remaining scalar middle on a shell requires simultaneously:
r_j>R_pair; L_ad<Rc; Λ_j<|k|<K_new within original retained scalar receiver masks; K_new>Λ_j.
In particular the caps are inactive on the latter two coordinates and then
L_ad=L_* s_j^δ d_eff, K_new=K_*s_j^-δ/d_eff,
L_ad K_new=L_* K_* EXACTLY.
And r_j>R_pair implies r_j>R_prev comparable Q^-3/2 and d<r_j/c_pair (if cap R0 reached the shell would be gone). Thus d_eff≤C r_j (fixed units). The available receiving logarithmic width is exactly
log(K_new/Λ_j)=log(K_*/Λ0)+(δ−1/2)log(1/s_j)−log d_eff
≤ C+(3/2)(δ+1/2) log Q,
using d_eff≥Q^-3/2 and log(1/s_j)≤C+(3/2)log Q. This is a geometric count/width, NOT a production estimate; no integrability of Q log Q or stronger product is inferred.

The surviving source kernel is Kμ_Rc−Kμ_Lad=∂³(G*ψ_Lad−G*ψ_Rc). Its support is |z|≤Rc, and it remains smooth and generally nonzero at |z|<L_ad. It is not a sharp exclusion of all source distances below L_ad. Actual source mask χ_s is still the old source-increment mask and is x,z dependent. No Fourier multiplier of masked stress is assumed. The product identity above connects kernel smoothing scale and RECEIVER upper threshold, not an asserted pressure-source frequency localization.

## Quantitative limitation of current estimates
At a fixed surviving exterior shell s>0, adverse scalar-clock profile Z∼Q, a∼Q, A2∼Q³, E bounded, d_eff∼Q^-3/2 yields L_ad∼Q^-3/2, K_new∼Q^3/2. The remaining receiver interval contains frequencies of order Q and has width comparable log Q; the smooth source cap does not remove all comparable frequency pressure. The exact exchange bound of ANCHORED-ADAPTIVE-RECOVERY-ADVERSE-OCCUPANCY.md still has possible scalar envelope Q^(9/4)(1+log Q). Adverse clock ∫Q finite, e.g. Q=(1−t)^−2/3 (scalar relaxation, NOT a fluid solution), does not imply integrability of that envelope. The newly bounded clamp does not resolve this, nor does the exact width. A new signed/phase-coherent pressure correlation estimate or actual coupled storage with retained coercivity is needed to improve it; no such assumption is inserted. For any self-adjoint scalar receiver T, exact homogeneous algebra P(T,g)=−3⟨h,Tg⟩−⟨g,[Dh(u),T]u⟩ retains the diagonal pressure. Constant scalar T=mI has P=3m(Y'+D3), not zero; it cannot be claimed bounded by using Y' and also keeping the same D3 reserve. The full scalar pressure middle remains open, as do unmatched variable-center/nonhomogeneous or geometric/mixed terms.