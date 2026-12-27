# CORE explicit 2D3C stretching cancellation for packet log remainder

Supplement to independently reviewed deep renewal proof 69d00f46467fca4e22038107c357681f5bb6823e, raw-pressure refinement 39fd432f6639d83331095898e504758e2b9baf1b and earlier off/on proof 2110e20c9dd1eff76315a59137566f8481653fe0.

For the periodic actual 2D3C preparatory Euler solution u=(v_1(x,y),v_2(x,y),w(x,y,t)), let A_h=∇_{x,y}v, trace A_h=0, g=∇_{x,y}w and J=[[0,1],[-1,0]]. Then exact full vorticity and stretching:
```
ω=(Jg, ω_z),
q=Sω=(ω·∇)u=(A_h Jg, (Jg)·g)=(A_h Jg,0).
j=ω·q/Z=(Jg)·A_h Jg/Z=−g·A_h^T g/Z,
```
where equality Sω=(ω·∇)u follows antisymmetric part of full ∇u annihilates ω; last matrix identity J^T A_h J=−A_h^T is exact for every trace-free real 2x2 matrix. This yields
```
|j| ≤ ||A_h||op |g|²/Z ≤ C ρ,
```
uniformly with packet shrinking, since A_h is the fixed smooth horizontal flow. The full ∇u and S themselves may grow like r^-1 due vertical scalar gradient. We do NOT estimate |j| using bounded full S. This cancellation is essential in each actual logarithmic remainder ∫(b−L_j)j=O(1). Outside gradient packets g=0, j=0 exactly. Similarly actual pressure Hess has no vertical columns, and |−ω·Hess p ω|/Z ≤ ||Hess_xy p||op |g|²/Z with fixed smooth horizontal pressure, so same density remainder bound applies. On genuine localized full-space NS we do not assume 2D3C cancellation; the previously proved finite-time actual high-moment/Hölder stability transfers strict signs after selecting a fixed finite periodic reference, with actual full pressure and all velocity gradients.

The finite parameter hierarchy and exact model output gaps are unchanged. No general bounded-S assumption, no global regularity, no claim of infinite renewal on one fixed datum.
