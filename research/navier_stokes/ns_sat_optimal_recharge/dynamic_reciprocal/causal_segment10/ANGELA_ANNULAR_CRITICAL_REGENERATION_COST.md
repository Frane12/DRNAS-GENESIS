# Angela's annular critical regeneration cost — exact finite-prefix audit
28 Dec 2026. **PROVED uniform lower cost per actual completed enstrophy doubling. Conditional capacity only: no independently finite critical dissipation budget is asserted. GLOBAL REGULARITY — OPEN.** 3/4 D3 remains untouched; no new debit of the previously allocated quarter.

## 1. Exact annular event and weighted Duhamel estimate
Let u be one smooth finite-energy unforced solenoidal R³ NS solution, ν>0, L=−Δ, N=−Π((u·∇)u). On I=[a,b] choose the genuine Fourier projection Q_K onto K≤|k|≤2K. Let e=Q_Ku(b), E=||e||₂²>0, y=Q_K exp(−νL(b−a))u(a), O=Re<y,e>. Assume O≤θE, θ<1 (this is a signed upper bound, not an absolute old energy estimate). Test Duhamel against e, with φ(t)=exp(−νL(b−t))e:
(1−θ)E≤E−O=∫_I Re<N,φ>dt.
Because φ is solenoidal, <N,φ>=−<u·∇u,φ> exactly. No donor cutoff or residual pressure; all transport interactions retained.
Use D3=ν∫ |u|(|∇u|²+|∇|u||²)dx and D_I=∫_I D3 dt. Set g=|u|^(1/2)u; |∇g|²=|u||∇u|²+(5/4)|u||∇|u||², hence ||∇g||₂²≤(5/4)ν^−1 D3. Sobolev yields ∫_I ||u||₉³ dt≤C D_I/ν. The quotient |u·∇u|²/|u| is defined as zero at u=0, bounded by |u||∇u|². Weighted Cauchy–Schwarz in space-time:
|∫_I <N,φ>|≤(D_I/ν)^(1/2) (∫_I ||u||₉ ||φ||_(9/4)² dt)^(1/2).
Bernstein ||φ||_(9/4)²≤C K^(1/3)||φ||₂² and heat ∫_I ||φ||₂³dt≤E^(3/2)/(3νK²). Hölder (3,3/2) gives the second squared factor ≤C (D_I/ν)^(1/3) K^(1/3) (E^(3/2)/(3νK²))^(2/3)=C D_I^(1/3) E/(ν K).
Consequently
(1−θ)E≤C ν^−1 K^−1/2 E^1/2 D_I^(2/3),
D_I^(4/3)≥C^−2 (1−θ)² ν² KE,
D_I≥C^−3/2 (1−θ)^(3/2) ν^(3/2)(KE)^(3/4).
All estimates have the dimensions of the physical quantities. This applies to actual annuli, not an arbitrary effective frequency or an auxiliary Gram vector.

## 2. Selecting one full annular event on EVERY actual complete record, without singularity
Use the existing endpoint H² record barrier from RECORD_DOUBLING_CAUSAL_FRESH_BAND_NECESSITY.md (7f2194a), A(b)≤Abar(2M)≤C_A M³ for M≥Z0>0, increasing data-only C_A to absorb A0. Take a,b consecutive first passages of M=2^j Z0 and 2M, U_a=U(a), Z(a)=M, Z(b)=2M. No monotonicity between them. Define K_- = sqrt(M/(16U_a)), K_+ = sqrt(4Abar(2M)/M)≤C_K M. Endpoint mass in |k|∈[2K_-,K_+] has enstrophy at least 3M/2: below 2K_- the cost ≤M/4 by U(b)≤U_a, above K_+ the cost ≤M/4 by A(b). This ensures nonempty interval, without a lower bound for U.
For every K∈[K_-,K_+] let e_K,y_K,E_K,O_K be the exact quantities above. Define the auxiliary INTEGRALS B=∫ K E_K dK, C_old=∫ K||y_K||² dK (only used for selection, not physical dissipation). For a frequency radius r, the overlap weight W(r)=∫_[K_-,K_+] K 1_{K≤r≤2K} dK equals 3r²/8 on [2K_-,K_+], and 0≤W(r)≤3r²/8 everywhere. By Plancherel, Fubini, old heat contraction in H¹:
B≥(3/8)(3M/2)=9M/16, C_old≤3M/8. Weighted CS yields ∫ K O_K dK≤sqrt(B C_old)≤sqrt(2/3) B. Choose fixed θ=9/10. Then ∫ K(θE_K−O_K)dK≥(θ−sqrt(2/3))B≥3M/80, using sqrt(2/3)<5/6.
Let G={K: O_K≤θE_K}, excluding E_K=0 when selecting. The complement has nonpositive integrand, so with B_G=∫_G K E_K dK, 3M/80≤θ B_G+sqrt(B_G C_old). If B_G≤M/1000, the right side is at most M(9/10000+sqrt(3/8000))<3M/80, a contradiction. Thus B_G>M/1000. Since |G|≤K_+≤C_K M, some K in G has KE_K>1/(1000 C_K); the conservative fixed c0=1/(2000 C_K) suffices. K≥sqrt(M/(16 U_a)), so selected annuli are genuinely growing with records. This is a whole factor-two annulus, no truncation of the annulus needed. Shell overlap in the artificial integration over K is ONLY a selection proof; choose ONE shell per disjoint time stage, do not charge all overlapping shells.
Hence each completed stage of a single actual arbitrary finite smooth prefix pays D_I≥d0=C^−3/2 (1−θ)^(3/2) ν^(3/2)c0^(3/4)>0, uniformly in number of stages and record amplitude. No singularity assumption is used.

### Independent discrete annulus cross-check
Use fixed nonoverlapping factor-two shells on all positive frequencies and the full endpoint Z(b)=2M. In a bad shell O_K>θE_K, weighted CS gives ||∇y_K||²≥θ² E_K²/W_K with W_K=||L^(-1/2)e_K||². On λ∈[K²,4K²] the Kantorovich bound (E-weighted arithmetic times inverse arithmetic mean) gives Z_K W_K/E_K²≤25/16. Indeed for any λ∈[a,4a], λ+4a²/λ≤5a, hence the product of its mean and mean inverse is at most 25/16 by AM-GM. Thus ∑_bad Z_K≤25M/(16θ²). For θ=.95, good shells carry at least ηM, η=2−25/(16θ²)>0. Remove high shells with K≥Kmax=C M so A(b)/Kmax²≤ηM/2. Then ∑_good K E_K K≥ηM/8, since Z_K≤4K²E_K; ∑_{K<Kmax}K≤2Kmax. Hence some full good dyadic shell has KE≥η/(16C). This independently confirms selection without overlapping frequency windows; the continuous averaging proof additionally supplies an explicit growing lower cutoff.

## 3. Exact budget boundary
Any n complete consecutive stages therefore satisfy n d0≤∫_0^(end) D3. For the quarter account the *identity* gives n d0/4≤∫ D3/4, but this is not a finite available budget. Protecting 3/4 D3 on the LHS, or using the remaining 1/4 to absorb a term in the master inequality, does not independently bound its time integral. No fraction is spent again; these are necessary lower bounds on actual physical dissipation.
Indeed assuming uniform ∫D3 finite already gives ∫||u||₉³dt<∞. Directly, the enstrophy estimate |<u·∇u,Lu>|≤||u||₉ ||∇u||_(18/7)||Lu||₂≤C||u||₉ Z^(1/3) A^(2/3), and Young yields Z′≤Cν^−2 ||u||₉³ Z. Gronwall would itself give the H¹ continuation bound. Thus treating ∫D3 as already data-paid would be circular unless independently established.
A weaker new sufficient target is the monotone record-weighted budget ∫ D3/(1+log(M(t)/Z0)) dt. On each complete stage it is at least d0/[1+(j+1)log2], and the sum over arbitrarily many complete stages diverges. A data-only upper bound at this weight would immediately exclude unlimited complete records, without needing unweighted D3 finiteness. This is not established by the ordinary energy law U′=−2νZ or the previous normalized donor clocks. The independently checked existing weaker paid weight is 1/M: D3≤2ν||u||∞Z≤Cν Z^(7/4)(A/Z²)^(1/4), so ∫D3/M(t)≤Cν(∫Z)^(3/4)(∫A/Z²)^(1/4) on complete prefixes. Its geometric record weights do not contradict the constant cost. The archived JOINT-HELICAL-VISCOUS-STORAGE-MASTER-LEDGER.md §D and independent signed half-margin audit require a uniform signed residual bound before deriving ∫D3 via Gronwall; that premise is still open. It must be proved without using protected reserve or recharging an allocated term. The new estimate locates a real critical price and establishes annulus coverage; it does not assert such an upper budget or close the original unrelated signed middle ledger.

## 4. Audit gates
1. Actual annular velocity: YES, Q_Ku(b) and actual heat old field, no effective-frequency proxy.
2. Uniform signed old pairing: YES by selection, θ=.9. This does not claim ||y||²≤θE for every shell.
3. Actual critical mass KE≥c0: YES from full record endpoint and H² barrier; C_K data-only.
4. Pressure: YES, exactly vanishes in this test against the solenoidal heat field.
5. Existing finite account: OPEN. No repeated charge; the protected reserve remains as it was.
One actual NS fluid, one history. No numerical claim, no new run, no assertion of global regularity.