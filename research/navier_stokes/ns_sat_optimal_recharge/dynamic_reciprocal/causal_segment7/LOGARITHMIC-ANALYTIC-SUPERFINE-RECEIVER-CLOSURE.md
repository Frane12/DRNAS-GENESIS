# Critical receiving band: logarithmic superfine boundary via past-record analytic smoothing
25 Dec 2026. A stronger actual bound on full homogeneous scalar P,C,V high receiver than the Q^(1+ε) family. This is a separate analyticity proof on the existing smooth trajectory; not a limit ε→0 of the H^m estimates. No assumed global analyticity radius, no D3 allocation. The lower critical receiver and actual unweighted R_rem remain OPEN.

## 1. Why the ε result is not uniform
In SUPERFINE-RECORD-SCALAR-RECEIVING-VISCOUS-CLOSURE.md one chooses fixed m≥2+4/ε. Constants depend on m, the full initial ||∇^m u0||₂ and finite-order product/heat estimates. They need not be bounded as ε→0; no endpoint Q bound inferred. To obtain a logarithmic improvement, prove a separate past-only exponential Fourier tail.

## 2. Analytic norm via local H¹ mild problem
Use Z=||∇u||₂², M(t)=max_{past}Z, Q=M/Z0, smooth sufficiently regular finite-energy initial datum as in previous master. On an already existing smooth interval starting t0 let Z(t0)≤M. Write λ(s)=α√(νs) for fixed α>0, X_s(u)=|| |D| e^{λ(s)|D|}u(s)||₂. Define scalar weighted Fourier majorants componentwise f^♯=F^-1[e^{λ|k|}|fhat(k)|]. Subadditivity |k|≤|p|+|k−p| and |k|^{1/2}≤|p|^{1/2}+|k−p|^{1/2} give by positive Fourier convolution and Parseval
 || |D|^{1/2} e^{λ|D|}(f_i g_j)||₂
 ≤C( || |D|^{1/2} f_i^♯||₃ ||g_j^♯||₆ + ||f_i^♯||₆ || |D|^{1/2}g_j^♯||₃ )
 ≤C || |D| e^{λ|D|} f_i||₂ || |D| e^{λ|D|}g_j||₂.
The last is homogeneous Sobolev H¹→L6 and H^.5→L3 on |D|^.5 majorant. This derives the needed product inequality directly; no analyticity of h is assumed. By Fourier truncation and density argument the bilinear inequality also holds for finite analytic norm noncompact spectra.
For exact projected mild equation u=e^{νsΔ}u(t0)−∫e^{ν(s−r)Δ} P div(u⊗u)(r) dr,
 λ(s)−λ(r)≤α√(ν(s−r)), and
 sup_k |k|^{3/2} exp((λ(s)−λ(r))|k|−ν(s−r)|k|²)≤Cα (ν(s−r))^-3/4.
Here H¹ target plus div costs total derivative 2; product H^.5 leaves heat 1.5. Initial term X_s≤Cα√M by heat factor e^{α√νs|k|−νs|k|²}. Thus on interval τ,
 ||u||_{X}≤Cα√M+Cαν^-3/4 τ^1/4 ||u||_X².
For τ=c_α ν³/M² (c_α fixed sufficiently small), the bilinear mild map is a contraction on radius 2Cα√M, using the corresponding difference estimate from bilinearity. This constructs a local mild solution with weighted H¹ norm on [0,τ]; uniqueness in the ordinary local H¹ mild class identifies it with the original already smooth solution on their common existence interval. This local proof requires only the actual past starting H¹ bound, not a future uniform norm or a pre-existing analytic datum. Frequency weights may be handled by smooth truncated Picard iteration then norm limits. 
At any existing t with t≥τ(M(t)), choose t0=t−τ(M(t)). The past record M(t) controls starting H¹; original trajectory exists on whole interval. We obtain
 || |D| e^{cλ|D|/Q(t)} u(t)||₂≤Cα√M(t)
with cλ=α√c_α ν²/Z0>0 fixed. No use of time beyond t. At t<τ(M(t)), t≤τ(Z0) is in the initial local H¹ Picard interval (chosen small); Q(t) is uniformly bounded there by that construction. Handle this fixed initial smooth portion with the previous finite-order H^m bound (initial datum as assumed in prior proof) rather than asserting uniform analyticity at t=0. Thus no reset or assumed analytic initial datum.

## 3. Actual full scalar high receiver at logarithmic threshold
Same weighted product proof at t gives for B=u·∇u=div(u⊗u), g=−P_long B:
 || |D|^(−1/2)e^{cλ|D|/Q}B||₂+|| |D|^(−1/2)e^{cλ|D|/Q}g||₂≤C M.
No pressure mode omitted, actual full Poisson projection contractive in Fourier. Fix K_a(Q)=K0 Q(1+log Q), with constant K0≥1 chosen so p=cλ K0/2≥6 in original units. Let T_hi be any actual aggregate homogeneous scalar receiver restricted to |k|≥K_a (same original scalar masks and coefficient); previous uniform symbol ≤C log(2+|k|). 
Split e^{-cλ|k|/Q} into two equal factors. On high support one factor ≤C Q^{-p}; the other controls polynomial powers and log:
 sup_{k≥K_a} |k|^β log(2+|k|)e^{-cλ|k|/(2Q)}≤Cβ Q^(max(β,0))(1+L)
for β=−1,0,1/2,1. Hence
 ||T_hi u||₂≤C Q^(1/2−p)(1+L),
 ||ΔT_hi u||₂≤C Q^(3/2−p)(1+L),
 ||T_hi B||₂+||T_hi g||₂≤C Q^(3/2−p)(1+L).
As before ||Dh||∞≤CQ, ||h||₂≤CQ, ||B||₂+||g||₂≤CQ^1.5, ||Q_h||₂≤CQ^2.5 by prior past-record G0,G1. Pairing exact full P(T,g), C(T), V(T) now bounded by C(1+L)(Q^(3−p)+Q^(5/2−p)), uniformly pointwise in smooth prefix. Initial local interval handled finite-order as above. Thus actual FULL scalar high receiver pressure, transport, viscosity, and endpoint have uniform absolute cumulative bounds at K≥K_a, with fixed coefficient K0. This is stronger than Q^(1+ε) for fixed ε asymptotically and even covers prior high endpoint band Q(1+L)^(3/2) for sufficiently large Q (adjust bounded initial Q constants). It is NOT a Q-only threshold or constants uniform as ν→0.
The new record cutoff if differentiated has log derivative (1+1/(1+L)) dL; interface bound via same high tail and ∫_0∞ (1+L)e^{-cL}dL, opposite complement exact. Use aggregate and old full known pressure subtractions exactly as in prior radial/Leray ledger. No claim per strong/weak masked source for this full pressure tail. Viscosity matching must be done on original pre-square terms, not by using old retained square a second time.

## 4. Remaining obligation
New high receiver threshold is a proved absolute source bound with NO extra D3 debit. Scalar radial/viscosity matching and previous low receiver telescope remain disjoint. Lower critical same-history projected interactions with |k|<K_a, and lower terminal stock / matching mixed viscosity and unmatched geometric terms are not closed by this tail. No claim of global regularity, no imposed turnover or universal angular reaction. Existing single ¾D3 reserve untouched.
