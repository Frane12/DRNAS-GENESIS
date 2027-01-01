# Material vorticity-growth curvature, not only stretching rate
2027-01-01. Same local full-3DNS field from bf32d630 and 349b5f57; smooth unforced NS, ν>0. ¾D₃ untouched. GLOBAL REGULARITY OPEN.

Let Y=D_t(|ω|²/2)=ω·Sω+νω·∆ω. Exact differentiation using D_tω=Sω+ν∆ω and D_t S=−S²−O²−H+ν∆S (O²ω=0) gives
 D_t(ω·Sω)=|Sω|²−ω·Hω+ν[2∆ω·Sω+ω·∆Sω].
The commutator [D_t,∆]ω=−(∆u·∇)ω−2∑_k(∂_k u·∇)∂_kω is required. Hence
 D_t∆ω=∆(Sω)+ν∆²ω−(∆u·∇)ω−2∑_k(∂_k u·∇)∂_kω.
Combining the entire material derivative before taking signs:
 D_t Y = |Sω|²−ω·Hω
 +ν[4∆ω·Sω+2ω·∆Sω+2∑_k ω·(∂_k S)(∂_kω)
       −ω·(∆u·∇)ω−2∑_k ω·(∂_k u·∇)∂_kω]
 +ν²[|∆ω|²+ω·∆²ω].
This retains genuine signed spatial transport commutators and full pressure; no extra force or independent energy budget. Local curvature is not the scalar Eulerian time derivative (the material trajectory matters).

Exact control. Use same four-mode trigonometric full periodic field at x=(0,π/2,0), ν=1/100. At this point ω=(2,0,1), Sω=(0,−1,1), ∆ω=(−4,1,−2), ∆u=(−3,2,0), ∆²ω=(8,−3,4), ∆S=[[0,1,1/2],[1,2,0],[1/2,0,−2]]. Direct integer trigonometric differentiation (phases are multiples of π/2) gives ∑ω·∂_kS∂_kω=2, ω·(∆u·∇)ω=3, ∑ω·(∂_ku·∇)∂_kω=0. Exact |Sω|²−ω·Hω=−5/3, coefficient of ν=−11, coefficient of ν²=41. Thus
 Y=9/10, D_tY=−5/3−11ν+41ν²=−53177/30000≈−1.7725666667.
Therefore the actual growth rate itself is already declining, not merely effective stretching a (D_t a=−313/750 from 349b5f57). Distinguish instant vs time: strict sign persists for short material interval by smoothness; no guarantee Y crosses zero later. Local finite-energy R³ cutoff from bf32d630 preserves local jets and Hessian up to O(L^-2), hence strict signs on a legal full-R³ initial field for sufficiently large L.

Next test: following full material history, evaluate Y and D_tY with all terms, track whether the changing pressure/transport restores positive acceleration before Y reaches zero. The same three eigenframe handoffs reassign where stretching acts; this direct undivided curvature is gap-free even at eigenvalue collisions. Integrating Y or D_tY over zones requires actual evolving boundary flux; to infer a global turnaround, retain signed spatial weights, recruitment, and all returns. No monotonicity assumed. ¾D₃ untouched.
