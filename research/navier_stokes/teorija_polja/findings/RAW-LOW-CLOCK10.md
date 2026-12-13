# RAW-LOW-CLOCK10 — energy-integrable adaptive low-triad clock
13.12.2026. Targeted continuation of RAW-TRIAD-ABSORPTION09, RAW-RESERVE09, RAW-LOWSTRAIN10 and #416. Exact estimates on smooth unforced solenoidal R³ prefixes with sufficient trilinear integrability; separate periodic Fourier–Galerkin tests. General R³ regularity OPEN. No bibliographic novelty claim.

## 1. Full projected operator and low work
Physical L², unitary Fourier, Λ=|∇|, N(u)=−P_Leray[(u·∇)u], E=||u||²/2, D=||∇u||², E′=−νD. For k>0 set m(r)=r³/(r²+k²), H=<u,mu>/2, L_m=−k∂_k H=∫ k²r³/(r²+k²)² |û|² dξ, B_H=<Λu,mΛu>/2. On H=h>0, L_m>0. For 0<Q≤k/2, v=P_{r≤Q}u and P_{≤Q}=<mv,N(v)>. Exactly the work of triads with all three radii ≤Q, not the derivative of a moving sharp projection. P_H=P_{≤Q}+P_mid+P_top, with P_mid=P_{≤k/2}−P_{≤Q}, P_top=P_H−P_{≤k/2}. All signed.

For p+q=l let a=|p|, b=|q|, c=|l|. Pair the ordered work via realness, p·û(p)=0 and orthogonality of Leray; absolute majorant is half the unitary convolution integral of |m(c)−m(b)| min(b,c)|v̂(p)||v̂(q)||v̂(l)|. Since m′(r)≤3r²/k² and |c−b|≤a, its coefficient without 1/2 is ≤(3/k²)a min(b,c)max(b,c)². With sorted radii r1≤r2≤r3≤2r2, the product is ≤r1 r2 r3²≤√2 r1(r2 r3)^(3/2). Split according to the position of the smallest radius and apply Cauchy in the two larger variables. With L_Q=(2π)^(-3/2)∫r|v̂| and M3,Q=||Λ^(3/2)v||²,
|P_{≤Q}|≤9√2 L_Q M3,Q/(2k²).
For r≤Q, M3,Q/k²≤(1+Q²/k²)² L_m. Ball Cauchy gives L_Q≤Q^(3/2)√D/(√6π). Therefore
|P_{≤Q}|/L_m≤C0 Q^(3/2)√D, C0=225/(32√3π)=1.2921770986448253.
Independent alternative absolute bound: m′ increases on [0,Q], so |P_{≤Q}|≤m′(Q)A_Q D_Q/2≤3Q^(7/2)√E D/(2√3π k²), A_Q=(2π)^(-3/2)∫|v̂|, D_Q=||∇v||². These bounds estimate the same work; do not sum.

## 2. Adaptive cutoff and actual energy law
Fix reference Q0>0 (inverse length), D0>0 (units of D). Choose Q(t)=min(k(t)/2,Q0(1+D(t)/D0)^(1/3)). On any finite quantile prefix [s,t] of length T with H=h, A=∫D=(E(s)−E(t))/ν≤E(s)/ν. Time Cauchy yields
∫ |P_{≤Q(r)}|/L_m dr ≤ C0 Q0^(3/2) √[A(T+A/D0)].
Uniform on prefixes of a finite horizon, independent of maximum k and D. No derivative of the moving sharp Q is taken. D has L³/T², Q^(3/2)√D has 1/T; time integral dimensionless. For fixed Q, use C0 Q^(3/2)√(TA). No R³ Fourier-ball coefficient applied to normalized T³ data.

Under ABSORPTION09's proven sufficient small-quantile premise, P_top≤ν B_H,z≤ν B_H. The actual quantile equation (log k)′=(P_H−2νB_H)/L_m implies
(log k)′≤C0 Q^(3/2)√D+(P_mid−νB_H)/L_m.
For log(kE) subtract νD/E. Only the signed intermediate sector max radius in (Q,k/2] and remaining viscosity require a nonintegrable-growth test. A uniform bound of ∫[(P_mid−νB_H)/L_m]_+ suffices for upper bounded k. If k grows without bound on such a quantile branch, this last integral must diverge. No claim that it is finite. If H at k=0≤h no positive quantile root and the moving-root equation is not used. No new proof of full S_K or R³ general regularity. Do not charge viscosity again from the distinct RAW contrast.

## 3. Stronger composition with concurrent LOWSTRAIN10
Read RAW-LOWSTRAIN10 and BRIDGE-TRIAD-PRIMITIVE10 at main 37b49cd0cd7521c9db7831c2b250776a7b28bcaa. Apply LOWSTRAIN10's sorted-triad role sum at Q≤k/2: for a≤b≤c≤2b, m(c)/m(b)≤(c/b)^3, the low-advector coefficient divided by √(m(b)m(c))≤3a and the combined two other coefficients≤(9√2/4)a. Their sum≤κa, κ=25/4. Pairing 1/2 cancels the 2 in H-tail Cauchy; role transforms preserve measure, ties split symmetrically. Then
|P_{≤Q}|≤κ ∫_0^Q S(r)dH_r≤κ L_Q H_Q,
where S is cumulative Fourier strain and H_Q is the low quantile mass. Since H_Q/L_m≤(1+Q²/k²)/2, the same adaptive low clock holds with
C1=125/(32√6π)=.5076151049698413,
a 60.7162899341% smaller sufficient constant than C0. Substitute C1 throughout §2. No additional viscosity; PRIMITIVE10's distinct quartic source is not controlled by this estimate.

## 4. Executed full nonlinear periodic verification
Seven Fourier–Galerkin RK4 trajectories on T³=[0,2π]³ with spatial mean E0=1, zero mean, strict component 3|mode_i|<n dealiasing. Evolution N=P(u×curl u), independent projected advection at each diagnostic. Initial common N16 random real fields r²≤25 weighted exp(−r²/18), Leray and normalize; iso seed61042 and sign reversal, independent seeds61043 helical and 61044 anisotropic. n=24/32/40; T=.08; dt=.004/.002; ν=.006/.04/.002; h=.04 in periodic units, Q0=3, D0 per-run initial D. Chosen test values, not the physical R³ small-h threshold. 35 sampled times plus 42 replays of initial/final fields at k=8,12,16, no repeat time integration. At each field three Q choices and six RAW linear-filter donor/cut pairs (sharp/smooth, K=2,4,8): 231 low work checks and 462 quadratic RAW checks, 154 active contrast Z>0. All pass at absolute 2e−12 tolerance using discrete L_Q and Cauchy count. Max independent advection/rotation L² defect 1.44053e−15; max low work formula defect 2.77556e−17; RAW balance defect 1.66533e−16; total nonlinear energy work 4.16334e−17; divergence norm 1.27965e−16; quantile root H error 5.89806e−16. Original cap max actual/cap .0004677714. Composition replays all 231 low diagnostics with sharper normalized estimate (max ratio .00119075159227), plus 168 direct cumulative-strain sums on all 14 saved initial/final fields (max ratio .00311902080375); all pass, no new DNS. Measured physical work is not reduced by changing a sufficient bound.

|n|dt|ν|seed/sign|P_adaptive(T)|P_mid(T)|max edge Q fraction|
|---:|---:|---:|---|---:|---:|---:|
|24|.004|.006|61042/+|.000553716530|.040985464911|.041709861397|
|32|.004|.006|61042/+|.000552941030|.043014624225|.005804387936|
|32|.002|.006|61042/+|.000552941029|.043014624618|.005804388411|
|40|.004|.006|61042/+|.000552926374|.043077085666|.000617002508|
|32|.004|.006|61042/−|.000154115709|.045404032548|.005665410341|
|32|.004|.04|61043/+|.000090702211|.004221537710|.000082431010|
|32|.004|.002|61044/+|.000862946743|.030744613376|.004296453053|

Edge Q is fraction ||Δu||² on max_i |mode_i|≥n/4, NOT the adaptive cut. Matched 32→40 endpoint relative differences (finer denominator): adaptive work .00265072%, mid work .14499923%, k .00135950%. Matched dt halving on 32 gives relative differences 1.16415e−9, 9.14738e−9, 3.84118e−10. Finest 40³ passes sampled .001 edge screen, not an a priori continuum enclosure. Largest trapezoid energy residual 1.81201e−7 (fine dt matched 2.37410e−8). At 40³ k(0)=31.58038755, k(T)=32.02302903, E(T)=.989544968787. Sampled signed trapezoid integrals P_adaptive/L_m=.000384631282 and P_mid/L_m=.021463714642, ≈55.8× larger middle contribution; five samples, not interval certification. Sign reversal flips initial adaptive P (±.00019771), both later positive; no universal sign. k≈25–32 can exceed resolved radial range; 28/42 lower-cut replays have nonzero top work, max |P_top|=.41413078. Related trajectories/replays, not independent trials. No continuum transfer or independent native CORE proof.

## 5. Reproduction and checkpoint
Local DRNAS_RAW_LOW_CLOCK10_reprodukcija.zip (3,446,108 bytes, 24 files, CRC PASS) contains full code, initial/final Fourier fields, all 7 trajectories, replay, summary, composition and SHA256SUMS. SHA256 74959af8a6e7a469597c6e01cb639aedaa8f69249403fb021f1ca7d8bf189308. Python NumPy/SciPy: OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python check.py; python replay.py; python summarize.py; python compose.py. check.py 3af5f39bbb05adbbdd43cc3af62f56e9062215845f72283b5c0d8da1d3b1e2a3, replay.py 1069be9ae97a13ed6e32bcfe023acb0d36d5c32b7248c78b15eb458d9f7dcfed, summarize.py 618be610512acf4fd16f50e208d3696f243dcd59eda5ebdd7081c9bf2ac683b2, summary.json ef681759ea76e9181c290ca23d6ff5be336231e603ab3107c64f465e85189114, compose.py 07abb7163d298a10c22acce863a44e5071ae2b909d5e5b9df7cfe53f6f2734f8, composition.json 5b42c0cb084a6ddec68661b3c17ac26a8b9095fb6295046246d56558187e1927. Local cumulative PDF 478 pages, previous 475 text-identical and three sample renders pixel-identical; three new pages visually inspected. SHA256 7a6d46c87ba1b4890b0e226cceebad39f6d03598c7ef3c28f185e704d0105354; supplement 3056f02b3d97e013cbd09d8ac2642d12a91d43112136b24481b65f39e920cb2a. Local partial successor, not full synchronization of parallel PDFs. Binary package/PDF not uploaded by this text commit.
Initial main c5b156fe53a1eca0cb46f2f180bc3fe417f488ae; RAW-RESERVE09 replay run 49171847115 completed SUCCESS. Parallel main advanced to 37b49cd0cd7521c9db7831c2b250776a7b28bcaa with LOWSTRAIN10 and PRIMITIVE10 read before integration; current pre-write 37b49cd0cd7521c9db7831c2b250776a7b28bcaa. No active runs at last check. Prior full 256³ grids not available locally, high-tail failure unchanged. New diagnostic on new seeds, not duplicate integrations. Native CORE dispatch not available; no schedules or proof-ledger changes. EXIT genealogy/older archive completeness not audited. Choices of Q0,D0,h,test seeds/grids/tolerances autonomous. No external peer review.
Next: bound signed intermediate work P_mid with adaptive Q tied to D, retaining actual viscosity and time memory; avoid replacing quartic source by an unproved integrable functional. General R³ OPEN.
