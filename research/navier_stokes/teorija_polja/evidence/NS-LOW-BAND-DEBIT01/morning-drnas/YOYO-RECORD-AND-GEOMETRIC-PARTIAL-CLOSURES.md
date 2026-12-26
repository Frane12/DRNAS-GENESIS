# YOYO morning analytical closures — consolidated recovery record
23 Dec, smooth unforced 3D R³ NS before possible singular time. Reconstructed after cloud workspace reset from independently reviewed derivations. Original overnight Git PR519 intact. The notes below are partial closures and exact negative controls; no universal regularity claim. No new DNS or duplicate reserve use.

## Definitions and existing clocks
E=||u||₂²/2, Z=||ω||₂²/2, D=||∇ω||₂², H=Z'=P−νD, M(t)=sup_{s≤t}Z(s), Z₀>0, ρ=log(M/Z₀), dρ=M'/M dt, dτ=Zdt, F=H/Z². On advancing records M=Z, H=M'>0 a.e. r=|ω|, ξ=ω/r, S=sym∇u, Ω=skew∇u, α=ξ·Sξ, a=α₊. Original W3=∫r²a³; K=(W3/2)^(1/3)M^-4/3. F≤2K on records by Hölder. J_rec=∫_{adv} F² Zdt=∫F dρ. Preserve prior ledger and all existing record/reserve allocations. Weighted clock A=M^-4/3 Z^-2/3: from preceding PR519 ∫AD≤C_D and ∫Zdt≤E₀/(2ν). In particular A≥M^-2.

## Material pressure and corrected tensor
Poisson −Δp=tr(∇u)^2=|S|²−r²/2. For full H_p=∇²p:
(D_t H_p)_ij=∂ij D_tp−(∂i u_k)∂kj p−(∂j u_k)∂ki p−(∂ij u_k)∂k p.
−Δ(D_tp−νΔp)=−2 tr[(∇u)^3]−4 S:H_p−2ν∑tr[(∂j∇u)^2]−Δu·∇p.
Define T=∇²(−Δ)^−1p (opposite B convention B=−T), R that order-zero multiplier.
D_tT=R(D_t p)+[u·∇,R]p=R p_t+u·∇T, ΔT=−H_p.
For p=3/2,2 and interpolation σ=3−3/p, weighted clocks ∫M^-σ(||p_t||p+||D_tp||p+||D_tT||p+||[u·∇,R]p||p)dt finite. Proof: Riesz and p_t=R_iR_j(u_t^iu^j+u^iu_t^j); u L6 ≤C√Z and u L∞≤C Z^1/4 D^1/4; prior weighted acceleration & pressure-gradient clocks ∫A(||u_t||₂²+||∇p||₂²) finite, use ∫AD and ∫Z, Cauchy. Also ||∇T||₂≤C||∇p||₂. The high output T_h=(1−χ(k/Λ(t)))T with fixed smooth cutoff profile has same rate clocks; ∂t cutoff bound ≤C(M'/M)||T||p, integrable after normalization since ||T||p≤C M^(σ/2). This is high OUTPUT, not arbitrary source-restricted p_R.
J=S+T_h/ν, b=ξJξ, c=b₊, K*=(∫r²c³/2)^(1/3)M^-4/3.
L=D_t−νΔ. LJ=−S²−Ω²−H_low+(D_tT_h)/ν.
v=Πξ Sξ, Lξ=v+2ν∑∂j(log r)∂jξ+ν|∇ξ|²ξ.
Lb=ξ·LJξ+2(Lξ)·Jξ−4ν∑∂jξ·(∂jJ)ξ−2ν∑∂jξ·J∂jξ.
Complete exact W_b′ integrand = 2αr²c³−2ν|∇ω|²c³+3r²c² Lb−6νr²c|∇c|²−6ν c²∇r²·∇c. For α, use J=S. Positive powers vanish on c=0. e=K*−K, on advancing positive norms:
de/dρ=−(4/3)e+(M/H) M^-4/3/(3·2^(1/3)) [W_b^-2/3 W_b′−W_α^-2/3 W_α′].
No assumed record duration; integrate dt chain at boundaries, no division by H on inactive times.
Minkowski, ||ω||6≲D^1/2, ||T_h||9/2≲ Z^5/6 D^1/6 yield |e|≤Cν^-1 M^-4/3 Z^5/6 D^1/2≤Cν^-1(AD)^1/2 Z^1/2. Therefore ∫|e|dt finite, but not a record bound. With H≤Cν^-3Z³, also ∫ M^-3 e²dρ finite, insufficient unweighted.

## Two exact record-measure negative-error debits (no fresh reserve)
Only destructive loss matters: d=(a−c)₊≤min(a,|T_h|/ν). m=M/Z₀, N_U=M^-4/3 (∫_U r²d³/2)^(1/3). Smooth cutoff/Riesz Sobolev ||T_h||3≤Cχ ||u||6²≤Cχ Z.
A1={r≤r₀ m^s}, 0≤s<1/2: N_A1≤C m^(-(1−2s)/3) on records.
A2={r>r₀m^s,a≤a₀m^q}, 0≤q<1: N_A2≤(a₀/Z₀)m^(-(1−q)).
Integrate dρ=d log m: ∫N_A1≤3C/(1−2s), ∫N_A2≤a₀/[Z₀(1−q)]. Uniform count/time/resolution. No region-movement derivative imposed: instantaneous partitions of norm loss.
For η∈(0,1), extreme destructive C={r>r₀m^s,a>a₀m^q,d>ηa}. Else d≤ηa or in A1/A2. Thus (1−η)K≤K*+N_A1+N_A2+N_C by Minkowski and
(1−η) J_rec/2 ≤∫K* dρ+C_rec+∫N_C dρ .
The normalization loss 4K*/3 contains positive coefficient 2(1−η)/3 of J_rec modulo exact finite debits and extreme N_C. No bound on corrected signed source or N_C; normalization must be counted only once, not import original W4 or reserved j/128. 
Low output potential difference ||T_l||∞≤CΛ³E₀ ⇒ e_l≤Cν^-1 E₀ Λ³/M on records, ∫e_l dρ finite for Λ=Λ₀m^h with h<1/3. This is separate from previous low Hessian dt bound.

## Exact corrected joint heat and sectors
The W_b heat Q=−2νc³|∇ω|²−12νr c²∇r·∇c−6νr²c|∇c|².
x=c^(3/2)∇r, y=r√c∇c:
Q/ν=−2|x+3y|²+12|y|²−2c³r²|∇ξ|²
=−6|x+y|²+4|x|²−2c³r²|∇ξ|².
Q can be positive only if x·y<−(|x|²+3|y|²+c³r²|∇ξ|²)/6, and 3−√6<|x|/|y|<3+√6. So +12ν term is not independent physical source. Q₊≤4νc³|∇r|². With common clipped physical t coefficient Cδ^-2 M^-4 fixed clipping δ>0, sector c³≤C M² yields finite Q₊ debit by ∫M^-2D≤C_D, no original reserve.
Alternative disjoint sector r²c≤C M² and c|Πξ Jξ|²≤C M²: ∇c=ξ∇Jξ+2∇ξ·Jξ, r|∇ξ|≤|∇ω|; r²c|∇c|²≤2CM²|∇J|²+8CM²|∇ω|². ∫A||∇J||₂² finite via pressure-gradient clock. Joint Q₊ bounded on this sector using 12ν term, no claim at unclipped coefficient singular K_b→0.

Kinematic source of W_b incl stretch: 2αr²c³−3α²r²c². On c>0,c≤5α/4 (α>0) and ν|∇log r|²≤c/25, kinematic term ≤−(8/25)r²c⁴, Q₊≤(4/25)r²c⁴. Exact sum ≤−(4/25)r²c⁴, even at arbitrarily large c. This uses only corrected stock's own kinematic loss (half); pressure/turn source still signed untreated. Cannot count that loss twice.

## New joint orientation cancellation (full viscous component, not pressure material source)
Per spatial j set x=c^(3/2)∂j r, y=r√c ξ·(∂jJ)ξ, z=r√c(∂jξ)·Jξ. Then r√c∂j c=y+2z. Include actual geometric term from Lb, +12xz in Q/ν. Exact algebra
−2x²−12x(y+z)−6(y+2z)²=−2[x+3(y+z)]²−6[z−y]²+18y².
Remaining direction terms of full viscosity (per j divided ν):
4r²c³|∂jξ|²−6r²c²∂jξ·J∂jξ−12r²c²∂jξ·(∂jJ)ξ.
If tangent J ≥(2/3+ε)c I (on ξ⊥, ε>0), remaining orientation term ≤−6ε r²c³|∂ξ|²; Young on mixed gives full viscosity ≤ν(18+6/ε)r²c|∇J|². On r²c≤CM², weighted debit finite by existing A clocks with no constraint on c|ΠJξ|² and no reserve. tr J=−p_h/ν, tangent threshold forces −p_h/ν≥(7/3+2ε)c, so restrictive physical pressure-sign sector. No assumption of universal coverage. No use of both reductions on same expression.
Outside these sectors, exact signed joint viscosity and nonviscous pressure/turning source remain open. No old W4, angle, rotational, X/Ydir or record reserve spent by these bounds. Optional X-funded sector only with explicit ledger debit: Q₊≤ν(c³/r²)|∇r²|²; c³/r²≤(κδ²/(4Cχ)) M^(4−35/16)/√V pays at most κν/4 M^-35/16 X, half prior magnitude reserve; not used here.

## NEMESIS record negative control (prior independent analytic audit)
Periodic 2.5D u=(sin x cos y, −cos x sin y, w), w=bχ(x,y)sin Ny, χ compact interior |x|,|y|<π/4 even y. p=(cos2x+cos2y)/4, T_h=diag(−cos2x/4,−cos2y/4,0) for smooth highpass passing mode2. ω=(w_y,−w_x,2sin x sin y). ωSω=cos x cos y (w_y²−w_x²)>0 integrated for large N, and ξT_hξ≤0 everywhere, strictly negative wherever ω horizontal nonzero. Outside w perturb, α=0. Multiply velocity by amplitude A→∞: correction scales A², α scales A, c/A→0 dominated by a/A; K*/K→0, F/K stays positive on true initial growing H>0. Compact smooth curl-localize mean-zero periodic field on ℝ³ after fixing A, highpass kernel integrable tails and CZ local cancellation, interior pressures converge; fixed thickness boundary O(R²) negligible relative volume R³. Hence no universal pointwise coercivity K*≥cF; not counterexample to trajectory-dependent cumulative bound. Separate positive T packet scaling gives |e|/F unbounded with fixed energy, but positive correction alone doesn't test destructive loss.
Local corrected heat positive witness: divergence-free core u=(-x−y/2,−y+x/2+d x²/2,2z), ω=(0,0,1+dx), α=2 on ball. Disjoint planar curl packet at Re1 with positive T33 and ∂1T33/T33≈3/R, choose d≈−9/R, amplify packet dominating own pressure; then ∇log r≈−3∇log c and full Q positive locally. Add separate compact positive-P seed; planar separable packet P=0 exactly. Fixed-energy scaling creates H>0. The independent stronger GLOBAL signed witness is saved in separate note.

## Provenance and remaining target
All boxed identities and above partial closures passed independent analytic checks; no new numerical run, no assertion full R_open closure. Earlier original mobile CSV/ZIP release and PR519 remain separate. The advance is reduction of exact debit sectors and exclusion of instantaneous universal signs. Need new *same initial field, cumulative* trajectory argument; no infinitely many distinct initial data test is a proof or counterexample of that.
