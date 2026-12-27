# Independent centered activation transfer — original G_b retained

27 Dec 2026. **DOKAZANO**: exact AC and BV activation transfer in the centered H^-1 joint account. **OTVORENO**: uniform cumulative bound of the remaining signed activation/source, and universal nonnegative storage. No new J_E/A or reserved ¾D3.

Use prior centered H^-1 audit INDEPENDENT_CENTERED_MEAN_CANCELLATION_HMINUS1_ALLOCATION_AUDIT.md. Actual log-energy clock s, χ locally AC, b=1+f≥1 locally BV (AC special case), f≥0. On χ>b define ξ=1−b/χ, L_b=log(χ/b), G_b=χ−b−b log(χ/b); define each as zero otherwise, including χ≤0. Thus none divides by χ off mask, and all are locally BV; G_b is the C¹ masked function on b>0. Let Ctilde=C/(νZ), δ=Ctilde−χ−K (continuous and locally AC on smooth prefixes), and h the previous all-mask variance storage. The centered joint inequality has derivative part (h/c0)_s−ξδ_s. Exact product derivative storage S_0=h/c0−ξδ incurs signed residual −δ dξ, including jumps, on its RHS.

## 1. Continuous part

On the active sector in AC time,

    χ ξ_s=b L_b,s,
    −δ ξ_s=b L_b,s+(K−Ctilde)ξ_s,
    b L_b,s=(bL_b)_s−b_s L_b.

Off the mask these hold a.e. with zero derivatives, using the AC level-set chain rule at contact. For the continuous part of locally BV b the same holds as Stieltjes identities,

    χ dξ^c = b dL_b^c = d(bL_b)^c− L_b db^c.

One justification for the continuous BV contact is the BV level-set chain rule: the continuous derivative of a BV scalar is zero on a fixed level set (for its precise value representative). Apply this to χ−b at level zero and use the exact derivative expressions on either side; alternatively use the C¹ identity G_b=χ ξ−bL_b and its continuous chain, dG_b^c=ξ dχ−L_b db^c, which directly implies the displayed relation without needing a separate derivative at contact.

Hence moving the derivative d(bL_b) from the RHS to the left gives true new storage

    S_new= h/c0−ξδ−bL_b
         = h/c0+G_b+ξ(K−Ctilde)

by exact pointwise G_b=χξ−bL_b. On its continuous derivative the remaining signed activation term is

    (K−Ctilde)dξ^c−L_b db^c,

not the former entire −δ dξ^c. The entire χ dξ^c portion has transferred to the original G_b and the actual moving-boundary term; nothing is counted twice.

## 2. Exact BV jump bookkeeping

At a threshold jump b_-→b_+, χ,K,Ctilde are continuous (actually evaluated at same material history time). Mask quantities can jump; their exact difference is used rather than the a.e. derivative. At fixed χ, the G_b derivative in b equals −L_b (continuous through the activation edge). Consequently

    ΔG_b=−∫_(b_-)^(b_+) L(χ,v) dv,
    χ Δξ = Δ(bL_b)+ΔG_b
         = Δ(bL_b)−∫_(b_-)^(b_+) L(χ,v) dv,

where L(χ,v)=log(χ/v) if χ>v else zero. Thus after moving the storage Δ(bL_b), the true residual jump from −δ Δξ is

    (K−Ctilde)Δξ+ΔG_b.

This is precisely the jump in S_new (h continuous). No removal of these atoms is justified. The change is additive and exact for arbitrary downward/upward threshold changes and crossings. A merely measurable envelope f can be used for earlier partition of the excess, but not for these BV differentiations without regularity.

## 3. Scope

On sectors where K≥Ctilde, S_new≥h/c0≥0 since G_b≥0 and ξ≥0. In particular high-K conditions previously verified through |Ctilde|≤sqrt(C_u)(rK)^(1/4) suffice, but no universal bound or positivity of S_new across exits is proved. Remaining signed activation (K−Ctilde)dξ has its own actual alpha coupling; no division by χ−b allowed near contact. The drift −L_b db (and exact jump integral) is controlled by earlier threshold-variation hypotheses only with appropriate actual weights. The exact transfer does not prove a uniform signed feedback deficit, nor cover all frequency/energy alternatives.

**GLOBAL REGULARITY — OPEN.**
