# COMMON-MASK66 — exact missing-mode decomposition, preregistered replay
14.12.2026. Parent WINDOW65 verified. Same smooth V and physical assumptions as GAP63; on T³ finite Galerkin subspace for replay. Let c=15/16, b=b0+r with orthogonal solenoidal Fourier subspaces, b0=P_common b, w0=(V-c)b0, wr=(V-c)r. N=-P_Leray[(v·∇)v], Nc=-P[(b0·∇)r+(r·∇)b0].
Energy cancellation <b,N(b)>=0 makes Jb=<w0+wr,N(b0)+Nc+N(r)> exactly. Therefore
Jb(b)-Jb(b0)=L1+L2+L3,
L1=<wr,N(b0)>+<w0,Nc>,
L2=<wr,Nc>+<w0,N(r)>,
L3=<wr,N(r)>.
These are respectively homogeneous of degree 1,2,3 in r, with b0 fixed. No sign assumed. If removed modes |k|>=2K, then wr=0, L3=0. Integration by parts with div b0=div r=0 yields
L1=<r,(b0·∇)w0-(∇b0)^T w0>,
L2=∫r^T S(w0)r.
Consequently |L1|≤||r||₂||P_removed P_Leray[(b0·∇)w0-(∇b0)^T w0]||₂ and |L2|≤||S(w0)||∞,op ||r||₂². All terms have power units, identical spatial-volume convention; in T³ use means. If r=0 all vanish. Replacing r by -r reverses linear and cubic but not quadratic term; no universal sign of direct effect follows from the observed Jlh<0. Sharp finite cutoff can set whole channels to zero. This is an exact algebraic reduction and local bound, not a proof of uniform H_K or convergence.
## Frozen replay
Use archive 16545436123, hash bf51f89b014e320c423e9264eff5f1b9de6e3f84d9f525f280a554a5ce9a2bb1, eight times 8.8–9.5, N128 fine. Compare actual full fine Jb,f, same fine data projected on strict max|k_i|<32, and original N96fine rows from independently CRC/hash-checked WINDOW65 artifact 16793588944. Exactly separate total difference=(fine-full − fine-common)+(fine-common − coarse). For K8/16 omitted modes lie at |k|>=32>=2K, hence simpler two-term identity; K32 needs all three terms. Calculate linear/quadratic caps, compare independent advection cross and full rotational form, reproduce full Jb/f. Report absolute channel contributions and signs; do not infer convergence from two grids. No new integration or H12 duplication. If common-field discrepancy persists, targeted higher resolution with paired time refinement only after reviewing archived initial fields and resource envelope.
