# REFINE: prostorna i kvadraturna kontrola 64³/80³ te neovisni potpisani receiver replay

2027-01-01. Nastavak d5cac57c2bed2ea95cee89a4d22fdaf51287e9f3 i ff9053b1c85e2b882d200a9b645f06a030f6da2a. GLOBAL REGULARITY OPEN; ¾D₃ netaknuto. **PASS egzaktna razdioba finite-Galerkin i neovisni kratki signed replay; prostorna pogreška pada; kasna kontinuumska kontrola i prirodna skala još REFINE.**

## 1. Isti stvarni puni 3D pokus, bez promjene polja

Neforsirani periodički Fourier–Galerkin NS, ν=.02, ista točna sedam konjugiranih modova, Z0_mean=151 u domeni (2π)³. Sve tri osi, puni Poisson i Leray, stvarni prvi doseg 2Z0. N=64 dt=.001, observation Q96, h-only passive kao prethodni N48 h-only, sa svim četverovektorskim G i punim matričnim Φ dijagnostikama. N=80 dt=.001, isti početni modovi i puni u, spremamo stvarne native Fourier presjeke na .08,.12,.14, prvom stvarnom hitu i .16; iz memorijskih razloga višu evaluaciju radimo lean G/h (sve tri vektorske komponente + P skalar, puni tlak i sve tri viskozne osi; ne recertificiramo svih 9 Φ komponenti na N80). Prvi pokušaj N80 punog matrix wrappera istodobno s N64 prešao je memorijski limit; zamijenjen je lean stvarnim 3DNS replayem bez izmjene evolucije. Q108, zatim ISTI N80 native hit s Q128. Isto tako ISTO N48 dt=.0005 native polje s Q96, za izoliranu kvadraturnu kontrolu naspram ranijeg Q64. Q>4K za točnu q=tr A² kvadraturu. 
U svim pokusima λ_diag=128→512 na prvom pravom dosegu; λ_natural=(2R)^2/ν³ s fizičkim integralima; opservabla se samo normira, evolucija u ostaje ista. Vrijednosti u tablici Z su prostorni prosjeci; prirodne veličine računaju fizički integral. 

| N | dt | prvi diskretni hit | Z_mean pri hitu | Z_mean(.16) |
|---|---:|---:|---:|---:|
| 32 | .0005 | .1420 | 303.015990 | 344.296683 |
| 48 | .0005 | .1415 | 302.282791 | 345.438729 |
| 64 | .001 | .1420 | 303.395678 | 345.608593 |
| 80 | .001 | .1420 | 303.398540 | 345.628513 |

N64→N80 odstupanje Z(.16) 0.019920 (=0.00576%), na istom dt; hit samo diskretni prvi, ne kontinuirani intervalni certifikat.
 
## 2. Različite numeričke greške: projekcijski ostatak E i spektralna greška opservable

Za ℛ_G=DG[−A²−H+∇e]−νΣ_i D²G[∂_iA,∂_iA], poravnati Galerkin e_i=(G/|G|)·DG[∇e], e=u_t+(u·∇)u+∇p−νΔu. Ne miješamo e s razlikom spektralnog lanca gt+u·∇G−νΔG−ℛ_G. Dva su različita mehanizma. Svi brojevi sup su uzorkovani prostorni vrhovi (ne kontinuumski interval certifikat).

| N/Q | vrijeme | sup aps(e_i) | sup fizičke pozitivne poravnate reakcije | sup spektralnog G closure |
|---|---:|---:|---:|---:|
| 48/64 | .08 | .000761 | .181849 | oko 7e−6 |
| 48/96 | .08 | .000763445 | .181258321 | 6.16e−9 |
| 64/96 | .08 | .0000586861 | .181292429 | 6.87e−9 |
| 80/108 | .08 | .00000990276 | .181494139 | 1.40e−9 |
| 48/64 | .12 | .052352 | .296227 | .009767 |
| 48/96 | .12 | .053576345 | .299672044 | .000297525 |
| 64/96 | .12 | .019801222 | .305399999 | .000540777 |
| 80/108 | .12 | .008674627 | .307664148 | .000200670 |
| 48/64 | .1415 | .126952252 | .438259 | .054102286 |
| 48/96 | .1415 | .129053446 | .441531433 | .003517618 |
| 64/96 | .142 | .074089617 | .470281680 | .008309299 |
| 80/108 | .142 | .043375318 | .477631418 | .004901859 |
| 80/128 | .142 | .043348339 | .476425413 | .001047994 |

Stupac sup aps(e_i) refers to absolute aligned scalar projection, not total velocity norm. Raw exact G chain closure stays ≤8.07e−15 in high evaluations, and N64 full Φ matrix closure ≤1.90e−16. On same N48 at .12 Q64→Q96 drops observation error about 32.8× without pretending fluid residual decreased. On same N80 hit Q108→Q128 drops observation error about 4.68×, aligned physical sup changes about .2525%, residue .062% relative change. N80 hit e_i about 9.10% of sampled physical positive sup; at .08 about 0.00546%. Earlier strong physical source is much larger than e, late residual still not negligible. Do not equate ratios of maxima with pointwise ratios at same receiver.
 
Exact low/mixed versus high INPUT split follows previous definition. Full q_mix+q_hh Hessian independently reconstructed; N80 G split fast version computes high Hessian axes independently and mixed chain correction as full minus high (independent polarization previously validated in d5cac57; do not treat difference as new independent viscous test). N80 t=.08 positive aligned high sup .04605474; .12 .12110059; .142 Q128 .19922396, paid low/mixed .29767903 (these maxima are separate). After the jump on Q108 high .01042939 versus paid .00546076, and t=.16 high .01532381 versus paid .00760959. No conclusion that their sum is one receiver. Signed positive recent regeneration persists in the actual finite model, but high modes continue to sharpen.

## 3. Refined recent response through scalar passive replay of the actual field

N64/96 h-only full record: A_h^obs=.020245337243846064, W_h trapezoid sample .04=.026225928346172087, e indicator integral=.00143117115. N48/64 A_h=.019174630108748755, W_h=.024374273643187946 (sample .02), e indicator integral=.00266459627. A_h increases 5.58%; differing time quadrature prevents strict convergence claim for W_h. N64 h-observation projection max .000263792 vs N48 .000545217; negative passive minimum −.0000139248 instead of −.000152803, positivity improved but not exact in spectral Galerkin. Full physical hmax at N64 hit .02154241239; exact normalized jump ratio .02600209279 equals analytic formula, <.0403526083.
Same recipient decomposition (recent restart at fixed t=.08):
N48 +.0191746301 = +.0060127542 old +.0131618759 recent (68.64%).
N64 +.0202453372 = +.0062946844 old +.0139506528 recent (68.91%).
Old source remains real. N64 independent positive receiver maxima .00684203950 and .01501645520; their sum .02185849 > same recipient total. Exact numerical age partition closure ≤3.47e−18. Diagnostic time window, not natural τ.

## 4. Independent forced Duhamel control (actual signed physical source vs both defects)

Start from *actual* N48 native t=.08 snapshot (same .0005 solved u). Evolve the same full unforced NS to t=.10, independently for dt=.001 and .0005. Q64, exact retained passive de-alias product; observation normalization λ128 held fixed. To avoid a derivative at h=0 use h_δ=√(|G|²+δ²)−δ, δ=10^-4, not a physical modification. s=√(|G|²+δ²):
a_phys=G·ℛ_G^phys/s−νΣ_i(||∂_iG||²/s−(G·∂_iG)²/s³),
a_e=G·DG[∇e]/s.
All three directions, full H, all components of G, nonnegative alignment loss subtracted. Retained projected h_δ has exact semi-discrete rate P_obs(h_t)−L_obs(t) P_obs h; separate observation defect defined as that rate MINUS P_obs(a_phys+a_e). **This is not called a physical source.** Independent forward scalar solves propagate (i) passive h initial, (ii) physical signed source from zero, (iii) velocity Galerkin e source from zero, (iv) observation-projection defect from zero, using identical velocity RK4 stages and linear interpolation of analytically calculated endpoint sources. Source fields are computed from full 3DNS, never fitted to future observed response; observation defect is a deliberately explicit consistency correction. At end check P_obs h−passive versus sum of three forced responses at same receiver.
 
| dt | actual signed at maximizing receiver | physical source response | e response | observation defect response | same-receiver remaining error | max field closure over window |
|---|---:|---:|---:|---:|---:|---:|
| .001 | .00412163153372 | .00415312610394 | −.00003321788300 | +.00000161731253 | 1.0600e−7 | 1.7942e−6 |
| .0005 | .00412163022756 | .00415317207095 | −.00003318923206 | +.00000162087975 | 2.6509e−8 | 4.7371e−7 |
 
At endpoint half dt full spatial closure 3.6011e−7, coarse 1.4483e−6. Fourfold improvement as expected from the linear-in-time forcing interpolation. At same receiver the actual physical response is larger than total, Galerkin response is negative (~0.805% of total), observation correction tiny positive (~0.039%). **The observed positive response in this particular early window is not produced by positive numerical projection:** both defects separately propagated for the same receiving location under the actual transport. This is a finite projected-field test with projection corrections explicitly carried, not continuum proof or assertion about all late times. Separate positive spatial maxima in half dt are [physical .00415317207, e .0000668322, observation .0000956148]; adding them would be wrong at the actual receiver.
 
## 5. Natural concentration: tighter finite-polynomial bound, NO continuum resolution

For A of native K, r²=|A|² is exact degree 2K; Q>4K captures its Fourier coefficients apart from floating roundoff. Ball average multiplier 3 j1(kℓ)/(kℓ) with analytic small-argument series. Zero-pad only the scalar ball polynomial to Q_ball=2Q (not velocity resolution). Let b(x)=mean_{B_ℓ(x)}r². At a global max x*, ∇b(x*)=0. By nearest lattice point and Taylor,
max b≤max_grid b + (1/2)(Σ |k|² |bhat(k)|)·3(π/Q_ball)² .
Also ordinary Lipschitz bound as prior; use min. Multiply by 4πℓ³/(3R) yields gamma enclosure for the **fixed finite Fourier polynomial** ignoring interval floating-point certification. This is a genuine tighter bound than previous first-order Lipschitz, not arbitrary sampling.
 
| field at pre-hit | refined sampled gamma lower | Fourier Hessian upper |
|---|---:|---:|
| N48 Q96/ball192 | 1.1788023e−25 | 1.5394004e−25 |
| N80 Q108/ball216 | 1.2553771e−25 | 1.7104038e−25 |
| same N80 Q128/ball256 | 1.2562439e−25 | 1.5801838e−25 |
 
Earlier N48 Q64 upper 6.4968e−25. Tightening is for the same trigonometric field. Enclosures overlap and not a continuum certificate. ℓ0=5.3396580e−9, λ0≈7.0146e14, even Q128 ℓ/grid≈1.088e−7. Direct uniform grid Δx≤ℓ0 would require ≥2π/ℓ0≈1.18e9 per axis. This is a theoretical worst-case natural scale, not a measured physical vortex radius; brute forcing uniform grid is not a realistic global proof strategy. Continue via precise local concentration estimates and signed bounds. 
N64 natural peak h=2.24068e−40 and X³ max h≈8.68, close scale to N48 ≈7.73 but still resolution dependent, far above theoretical lower constant ~5.75e−5 (K=1 on this field). Not a contradiction.

## 6. Remaining numerical target and reproducibility

Regularized hδ spectral closure at N80/Q128 pre-hit δ=1e−4 ≈.12954, δ=.001 ≈.01303, while signed vector G closure is .001048. Same h normalization is much less spectrally smooth near zeros than G, even though δ-smoothing helps. For early forced replay this observation defect was separately accounted and small at chosen receiver; at late hit we must not ignore its magnitude or claim scalar h spectral certificate. Best next target is exact signed VECTOR G Duhamel in the recent window on high native grid (or certified regularization limit), not subtracting independent maxima; preserve pressure and all axes. 
Physical source at .08 and early .1 control is robust; late physical source, projection residual and concentration still require convergence; no global claim. Reserve ¾D₃ netaknuta.

```
python signed_recent.py --N 64 --Q 96 --dt .001 --sample .04 --T .16 --h-only --out n64h.json
python lean_refine.py --mode solve --N 48 --dt .0005 --nodes 0 .08 .12 .14 .16 --out n48snap.npz
python lean_refine.py --mode solve --N 80 --dt .001 --nodes 0 .08 .12 .14 .16 --out n80snap.npz
python lean_refine.py --mode evaluate --snapshot n48snap.npz --Q 96 --only-times .08 .12 .1415 .16 --fast-split --out n48q96.json
python lean_refine.py --mode evaluate --snapshot n80snap.npz --Q 108 --only-times .08 .12 .142 .16 --fast-split --out n80q108.json
python lean_refine.py --mode evaluate --snapshot n80snap.npz --Q 128 --only-times .142 --fast-split --out n80q128hit.json
python forced_window.py --snapshot n48snap.npz --Q 64 --dt .001 --t1 .1 --out forced_dt.json
python forced_window.py --snapshot n48snap.npz --Q 64 --dt .0005 --t1 .1 --out forced_half.json
```
Native snapshot files reconstructable from source, not pushed as large binary; observed SHA256 n48snap.npz=1caf111f31f739574a2d12377f4a183ac41461945190b54a316410902328b6eb; n80snap.npz=a106e808e6188bea6c1c0286989cd1fe7e13c9f5fa41c4fd686e1dd5697bbc10. Numerical outputs are compressed JSON, exactly the recorded observations. signed_recent.py and summarize.py unchanged from d5cac57 signed_recent_control. 
