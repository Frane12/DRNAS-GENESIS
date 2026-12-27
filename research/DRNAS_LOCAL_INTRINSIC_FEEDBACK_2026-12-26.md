# DRNAS — local manifestation of intrinsic nonlinear feedback
26 December 2026. **Exact local physical-space identity and exact point panel on the original P4 initial field.** No new trajectory, no universal pointwise brake or proof of regularity. Frane's proposed naming emphasizes the feedback at a point; this note keeps the genuinely nonlocal pressure flux and the full global accounting. 
Let L=−Δ,w=Lu,C=[L,u·∇]u=L(u·∇u)−u·∇Lu. Full incompressible NS
 w_t+u·∇w+C=−∇(Lp)+νΔw.
Because div w=0, exact local equation
 (∂t+u·∇)(|w|²/2)=g−div((Lp)w)+νΔ(|w|²/2)−ν|∇w|², g=−w·C.
This is pressure flux not local sign-definite pressure work. Global periodic/R³ integrations give ∫g=G_A and physical viscosity νB. Local enstrophy stock ω satisfies
 (∂t+u·∇)(|ω|²/2)=p_ω+νΔ(|ω|²/2)−ν|∇ω|², p_ω=ωᵀSω.
Hence actual signed local source density j_o(x,t)=g(x,t)−ell(t)p_ω(x,t) integrates **exactly** to S_o=G_A−ell P=⟨N,R⟩. This representation uses only u, derivatives, commutator and the actual global ell. It is not a pointwise version of the global relative ratio, ell is not a local free function, and pressure is spatially nonlocal. For true local stock difference |w|²/2−ell|ω|²/2 include the additional real time term −ell′|ω|²/2, transport and flux, and signed viscosity −ν(|∇w|²−ell|∇ω|²); no new physical dissipation. Do not equate source j_o with stock time derivative by deleting flux or ell′.
 
## Exact actual initial P4 field check (no new simulation)
Reused **original exact axial initial Fourier field** from original_axial_highorder_h1_exact.py at commit1834abcc71abe19823da1f2dd6bbda91f42134ff, same 16-denominator input as certified initial Gram run51954091053. Whole local calculation integer complex Fourier convolution; no generated cutoff, normalized 2π-periodic box.
- Exact ∫g=12288/4096=3=G_A, ∫p_ω=2048/4096=1/2=P, ell=303/91 as prior actual Gram.
- ∫j_o=497664/372736=243/182>0, equals previous exact Γ/(2G) with Γ=243/8,G=91/8.
- ∫pressure flux and ∫transport terms exactly zero, but they are NOT pointwise zero. Polynomial identity local nonlinear budget and separate local viscous identity both exactly checked coefficient-by-coefficient.
- At all 64 exact points (x,y,z)∈{0,π/2,π,3π/2}³: **38 positive, 20 negative, 6 zero** j_o values. Pressure flux nonzero at 50 of64 points. These are exact point evaluations, NOT volume fractions or continuous sign regions. At (0,π/2,π), g=−1,pω=0,j_o=−1, pressure flux=+1/2. All quantities exact. The global positive source and local negative regions coexist at the same actual time and field. Continuity implies local open neighborhoods of strict sign but not quantified volume. 
Companion script reproduces integer convolution and point panel. No physical evolution performed; no P4 signed time certificate extended, no extrapolation to R³ or inevitable local/global brake. This is a faithful example of local manifestation of nonmonotone intrinsic coupling, not proof of self-regulation as a theorem. No D3 debit. 
