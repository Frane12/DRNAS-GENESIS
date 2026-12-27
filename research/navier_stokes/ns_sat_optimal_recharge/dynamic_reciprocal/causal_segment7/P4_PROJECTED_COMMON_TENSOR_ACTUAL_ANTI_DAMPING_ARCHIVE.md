# P4 — actual projected common tensor, certified local anti-damping

27 Dec 2026. **DOKAZANO only on actual finite periodic trajectory.** [Successful full Fourier audit 52104514501](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/52104514501). Artifact17973114713 SHA256 b299a7773b654e87a498e044791e6882b389a1c4d9cea5269103bc5354d636c9. Entire original first segment [0,.01], 100 rational microintervals, same inherited H¹/H²/H³ error and exact affine reconstruction as previous centered stretching audit. No reset, no extra dissipation reserve. Full polynomial identity checks for tensor orientation, div F=H_pω+2νΣ, div QF=div F, Q²F=QF, div G=−ω, div W_q=−q and ||G||²=U passed. Explicit t0 tensor projections verified orthogonal to G, residual to H, and signed direct force decomposition.

At t0 exact values:

- p=8/137; V=279761/70144; ||H||²=431867/405504.
- ||F⊥||²=3535867477003571/419026608000000; ⟨F⊥,H⟩=75345851/202752000.
- γ=75345851/215933500>0; γV=21078830621611/15146439424000.
- p−γ=−8594913587/29582889500<0; (p−γ)V=−2404521620012707/2075062201088000.
- ||F_r||²=96227790875290942621711/11581680903496704000000.
- −⟨v,div F⊥⟩=42084427/21043200=γV+6909471077803/11359829568000. In decimal previews direct force≈1.999906, γV≈1.391669, residual≈.608237. Thus the aligned channel dominates the original p-variance damping and reverses its sign here. It is not a genuine dissipative channel. This is a true finite periodic NS initial field and signed exact identity.

Over the actual first 100 intervals: V>0 all100; ||H||²>0 89, ||F⊥||²>0 34; HF, γ and γV positive19; p−γ and (p−γ)V negative17; ||F_r||² positive31. Remaining signs are undecided (γ not assigned on 11 intervals whose H lower enclosure includes zero), no opposite sign inferred. The first interval [0,.0001] is certified throughout, not a sampled tangent: γ∈[.34787058,.35027384], γV∈[1.38734885,1.39724052], p−γ∈[−.29189477,−.28937534], Fr²∈[8.29926739,8.31567135] (rounded decimal previews, rational intervals stored within artifact). Strong positive aligned forcing occurs despite the earlier negative variance-square channel.

The inverse-gradient and pressure gradient norm bounds here use the normalized periodic Fourier lattice min nonzero frequency 1, **not an R³ estimate**. No assertion about all histories or persistence under arbitrary data. A universal instantaneous p−γ>0 feedback sign is not defensible; an independent signed cumulative joint bound remains necessary. GLOBAL REGULARITY — OPEN.
