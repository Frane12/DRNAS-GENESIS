# Independent audit: kinetic-weight harmonic cap and mixed viscosity slice
Convention from original AMPLITUDE-WEIGHTED-CRITICAL-VISCOUS-TELESCOPE: E=||u||₂²/2, Z=||∇u||₂²=||ω||₂², E'=-ν Z. Smooth unforced solenoidal R³ flow on its existing smooth lifespan. Fixed annular R/4≤ρ≤R, unit-Jacobian pair coordinates (X=mean, y=separation); W>0; h_e(u)=e(r)u, e=r²/(r+W); K=I/4+3nnᵀ. A_k=|U|²+|V|² is NOT earlier A=B/ρ². B=δh_e·Kd≥0 from chord mean and Kantorovich, c_*=2-7/sqrt(13). C=K_j A_k; f=BC/(B+C), f_B=C²/(B+C)², f_C=B²/(B+C)², all on B+C>0 (f(0,0)=0). Exact f_B B≤f≤C. This is a new share, not total high-B closure.

## Geometry constant
Fixed y, ∥A_k∥_{3/2}≤2 C6 sqrt(2E)sqrt(Z), from ∥u∥₃²≤∥u∥₂∥u∥₆. Increment ∥d∥₂≤ρ sqrt Z by chord fundamental theorem and ∥d∥₆≤2 C6 sqrt Z, so ∥d∥₃≤sqrt(2 C6)sqrt(ρ)sqrt(Z). Hölder product ≤4 C6^(3/2) sqrt(E)sqrt(ρ) Z. Integrate ρ^-4 over annulus with 4πρ²dρ: ∫_{R/4}^Rρ^-3/2dρ=2R^-1/2, hence
∫χ ρ^-3 f_B B |d|/ρ ≤32π C6^(3/2) sqrt(E) K_j R_j^-1/2 Z.
Same estimate holds with full annulus indicator, not division by χ. For |χ'|≤Cχ/R and ρ≤R, cutoff transport term is bounded by same weight times Cχ. Existing 3b radial term and signed B_ang relation |B_ang|≤(72/c_*)B|d|/ρ and scalar excess |δh_e·d|≤12B/c_* retain their original numerical coefficients. Sum K_j R_j^-1/2 =K_*R0^-1/2/[1-2^{-(α-1/2)}] for K_j=K_*(R_j/R0)^α, α>1/2. Integral then ≤constant sqrt(E0) E0/ν. Endpoint stock ∫χρ^-3 f≤16π E K_j log4 because ∫_X A_k=4E; moving exterior scalar selector ζ_j costs same endpoint bound times Var ζ_j, summable α>0. Fixed W and K_j no time derivatives; moving W only via actual existing transfer, and moving K_j requires explicit f_C A_k K'_j.

This absolute bound applies on arbitrary prior masks, including g'_old(B)≤1 of the older fixed amplitude clip, for f_B-weighted geometry even when B is unlimited. It does NOT control the complementary (1-f_B)g'_old geometry, nor other h components not in h_e. It does not imply a telescope for f_B g'_old DB: exact material derivative of new f is f_B DB+f_C DC, not that masked product.

## Full material and common translation diffusion
D=∂t+U·∇_x+V·∇_y; at fixed separation ∇_X=∇_x+∇_y. For fixed K_j,
DC= -2K_j ∇_X·(p_U U+p_V V)+νΔ_X C -2ν K_j (|∇U|²+|∇V|²).
Thus integration in X with pure radial/time weight w=χρ^-3 gives pressure remainder 2K_j∫w(p_U U+p_V V)·∇_X f_C, not zero. Spatially dependent masks add their gradients if one integrates by parts. Angular/radial transport and moving cutoff terms still use full f. Hessian D²_{B,C}f= -2(C,-B)⊗(C,-B)/(B+C)^3, so joint raw viscosity of cap is
νΔ_X f −ν f_B Σ G_i −2νK_j f_C (|∇U|²+|∇V|²)
+2ν |C∇_X B−B∇_X C|²/(B+C)^3.
The last term is POSITIVE; the complementary stock B−f has exactly opposite Hessian curvature and opposite C-gradient/pressure pieces. ∇_X f_C=2B(C∇_X B−B∇_X C)/(B+C)^3. This shared vector does not itself justify bounding integrated pressure or the positive curvature: their signs and companion terms matter. The kinetic loss share is finite via ν∫Z, not new D3. On the common zero set B=C=0 use continuous extension/a.e. chain or regularized finite-shell identity before passing limits. No inequality assumes uniformly bounded gradients. A separate raw full cap telescope requires all actual f_C sources; it cannot be inserted into previously completed-square net ledger without restoring exact differences.

## High amplitude adverse mixed slice (use only original exclusive masks)
Set M=|U|+|V|≥8W. Chord ∫_0^1 |V+s d|ds≥ (|U|²+|V|²)/(2M)≥M/4 by reverse triangle; e(r)≥r−W, a=∫e≥M/8. Hence B≥c_* M|d|²/32. Since f_B B≤K_j A_k≤K_j M²,
f_B |d|²/M ≤32 K_j/c_*.
P_h=(Dh_U+Dh_V)/2 has eigenvalues in [a0,3a0], a0=(e_U+e_V)/2≥3M/8; S_h=sym KP_h≥3 c_* M I/32. Proof same Kantorovich: write P_h=a0(2I+E), ||E||≤1, |d||Kd|/(dᵀKd)≤7/sqrt13.
e'=1-W²/(r+W)²≤1, r e''≤8/27, r²|e'''|≤3/8. For scalar radial e, D²e=e'' nnᵀ+(e'/r)P, P=I−nnᵀ, ∥D²e∥≤1/r. D³e=e''' n³+(e''/r−e'/r²)sym(n⊗P), norm ≤(3/8+3)/r². D²h norm ≤3+8/27<5 (two e' vector terms and r D²e bound, or weaker component triangle), so ||Dh_U−Dh_V||≤5|d|; D³h norm ≤(3/8+3+3)/r<32/r. Bounds hold on r>0 and Lipschitz Dh extends across zero for W>0.

Original translation gradients a_i=∂_i U, v_i=∂_i V, m_i=(a_i+v_i)/2, B_i=a_i−v_i; C_h=Dh_U−Dh_V, l_i=K C_h m_i. L_i=1/2 l_iᵀ S_h^-1 l_i ≤4225 |d|² |m_i|²/(3 c_* M), hence
f_B L_i ≤135200 K_j |m_i|²/(3 c_*²).
Gamma_i=[D²h_U[a_i,a_i]−D²h_V[v_i,v_i]]·Kd.
If |d|≥M/4, f_B|d|≤128 K_j/c_*, so f_B|Gamma_i|≤2080 K_j (|a_i|²+|v_i|²)/c_*.
If |d|≤M/4, both endpoint norms ≥3M/8 and every chord point within |d|/2 of one endpoint, so radius≥M/4, difference Hessians ≤128|d|/M. Expand:
Gamma_i = [(H_U−H_V)[m_i,m_i]+(H_U+H_V)[m_i,B_i]+(H_U−H_V)[B_i,B_i]/4]·Kd.
Pure terms obey f_B|Gamma_pure|≤13312K_j(|m_i|²+|B_i|²/4)/c_*=6656 K_j(|a_i|²+|v_i|²)/c_*. Retain signed cross (H_U+H_V)[m_i,B_i]·Kd without independent absorption.
Integrate summed endpoint gradient² times χρ^-3: ≤8π log4 Z. All listed mixed slices finite in ν∫Z with ∑K_j<∞; no Q_ext or D3 spending. Apply only the exclusive residual masks from prior favorable-cone and amplitude sectors to avoid claiming old results twice. Low M and complementary f_B weight and signed small-chord cross, pressure-projection and newly coupled cap correlations remain to be audited/controlled. This independent audit verifies the stated inequalities and the precise limits; no uniform full critical source bound or global regularity claim.
