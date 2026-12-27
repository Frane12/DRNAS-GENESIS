# K-only clip: all gradient pairs containing a low input are paid

Scope: extends K-CLIP-CROSS-HESSIAN.md, replacing (not adding to) its earlier T_ll and Q_l accounting. Full, unprojected, unforced smooth R³ dynamics on any compact interval before possible breakdown. No universal J or high residual bound claimed.

Use that note's notation, including a=α_+, r=|ω|, G=∇ω, W4=∫r²a⁴, Kδ=max(K,δ), χ=1_{K>δ}, χ C_K dτ≤δ^-2 M^-4 dt, and K_τ negative stock loss C_K W4/6, angle loss ν C_K∫r²a|∇a|². The fixed positive clip δ avoids division by zero and pays small-stock advancing records by 4δ²τ_budget.

## Exact decomposition and integration by parts
At each time split G=G_l+G_h and ∇S analogously by spherical Fourier cutoff Λ. With T=∫(6a²S:GGᵀ−4a³|G|²), T_h denotes this expression with both G replaced by G_h (S remains full). T_low=T−T_h=12B1−8B2−T_ll, where
B1=∫a² S_ij (G_l)_ik ∂kω_j;
B2=∫a³ (G_l)_ik ∂kω_i;
T_ll is the expression with both G replaced by G_l.
Use FULL ω in the spatial integration by parts:
B1=−∫ω_j[2a∂ka S_ij(G_l)_ik+a² ∂kS_ij(G_l)_ik+a² S_ij Δω_l,i],
B2=−∫ω_i[3a²∂ka(G_l)_ik+a³Δω_l,i].
This restores the factor r required by the actual weighted angle loss; no estimate of unweighted ∇a is used. On r>0, |r∇a|≤r|∇S|+2|S||G|. Products ω a^m (m=2,3) extend locally Lipschitz across ω=0 (degree one in ω, bounded angular derivative on bounded S). Weak chain rule, vanishing derivatives a.e. on the zero set and ordinary spatial cutoffs justify IBP under smooth Sobolev decay. At α=0 use the usual positive-part chain rule a.e.

## Exact loss allocation
Set g0²=E0 Λ⁷/(7π²), g2²=E0 Λ⁹/(9π²), so ||G_l||∞≤g0, ||Δω_l||∞≤g2, by Fourier Cauchy. Also ||S||₂=√Z, ||∇S||₂=√(D/2). The absolute upper bound on −νT_low/6 consists of:
- angle terms ≤8νg0∫ra|∇a||S| ≤ (ν/2)∫r²a|∇a|²+32νg0²∫a|S|²;
- ∂S term ≤√2νg0√(D W4);
- Δω_l terms ≤(10/3)νg2√(Z W4);
- T_ll ≤(5/3)νg0²∫|S|³ after its ν/6 multiplier.
Previously proved 2ν|Q_l|≤2√2νg0√(D W4), so combine rather than separately charge stock:
3√2νg0√(D W4)≤W4/16+72ν²g0²D,
(10/3)νg2√(Z W4)≤W4/16+(400/9)ν²g2² Z.
These exact Young inequalities follow from (x/4−6√2y)²≥0 and (x/4−20y/3)²≥0. Angle inequality is 1/2(x−8y)²≥0. Retain W4/6−W4/8=W4/24, and half of the weighted angle loss. Record coercivity is now j/48 when the clip is active, with j=F_+² (on advancing records).
The entire low-containing gradient debit is capped by
δ^-2 ∫ M^-4[(101/3)ν g0²∫|S|³+72ν²g0²D+(400/9)ν²g2²Z]dt.
All three terms are finite uniformly by the earlier weighted D clock, Sobolev interpolation and energy identity. No overcount of Q_l/T_ll.
In fact Λ=Λ0(M/Z0)^(2/7) (pointwise-in-time input cutoff) leaves the same bounds because Λ⁷ M^-4≤Λ0⁷Z0^-2 A_w and Λ⁹ M^-4≤Λ0⁹Z0^-4. No time derivative of the projector is used. With Aγ=M^-γ Z^(γ−2), γ∈(1,2), the gap-adaptive choice min(Λ0(M/Z0)^(2/7)(M/Z)^((2−γ)/7),Λ0(M/Z0)^(4/9)) likewise ensures Λ⁷ M^-4≤Λ0⁷Z0^-2 Aγ and Λ⁹ M^-4≤Λ0⁹Z0^-4. Aγ clock follows from AγH=(M^-γ Z^(γ−1))'/(γ−1)+γ M^-γ−1 Z^(γ−1)M'/(γ−1) and the standard signed stretching Young estimate, as M'≥0.

## Status
After subtracting the low-containing pieces above, remaining gradient terms are T_h=∫(6a²S:G_hG_hᵀ−4a³|G_h|²) and Q_h=∫a²(∂jω_h)_i(∂jS_h)_ik ω_k. Together with I_open from the preceding pressure/turn split, the exact remaining signed rate is χ C_K[I_open/2−νT_h/6−2νQ_h]. All low-containing GRADIENT pairs are removed; the coefficient S is not split and the high residual is not bounded. This is a genuine partial closure of the existing K-only route, not a proof of global regularity, not an additive use of X+6K (the retained loss has already been allocated). Independently checked by a separate analytic reviewer.

## HANDOVER29 archive comparison (numerics only; independent replay)
Run 51148077814, all 5 jobs completed. 64³/half-step/96³ exact matched common initial frequencies (maximum coefficient discrepancy 2.43e−16); 151 common local diagnostic times. SHA/CRC of artifacts checked. 64³→96³:
Z(3) 44.74747275→44.78439; J+ .024001789013→.0239824009; max tail 3.04465%→.39709%; first doubling t=2.8338996→2.8329043. 64³ has three positive H waves, 96³ four, extra wave 1.113794–1.177827 with peak H=.21124 and J+ contribution 3.46e−8 (0.000144% of total), no record. Last wave open, H(3)=16.46959 at 96³. Projection-vs-frozen W3' gap maximum 1758.17→547.55; opposite signs 58→40 timestamps, and 30→15 within native H-positive. Projected negatives during H>0 remain 30 on each mesh. Global compensation 98.8391→98.8312%; positive remainder 44.9004→44.9742. R* at doubling projected .21979729→.22257456 and frozen .26780848→.23560453. K endpoint .05298537→.05345415; weighted stock pressure .319259→.324157 even while global raw pressure negative. Global budgets stable, not all local signs/episodes. No continuum proof. The full audit archive was independently rerun.
