# FIELD — normalizirano napajanje, spektar i dinamika obrata

11.12.2026. Nastavak [FIELD-PRESSURE-STRETCH-EVOLUTION](FIELD-PRESSURE-STRETCH-EVOLUTION.md). Egzaktni identiteti glatkih nestlačivih NS polja jedinične gustoće bez sile na T³ ili dovoljno opadajućih na R³; numerika na T³, ne dokaz regularnosti.

G=∫|ω|²=2Z, I=∫ω·Sω, P=∫|∇ω|², Q=∫|Δω|². A_s=∫|Sω|², B_p=−∫ω·Hess p ω, V=∫(2Δω·Sω+ω·ΔS ω). G'=2(I−νP), I'=A_s+B_p+νV. Deriviranjem jednadžbe vrtložnosti po x_j: D_t∂jω=∂j(Sω)−(∂j u·∇)ω+νΔ∂jω. P'=2R−2νQ, R=∑j∫∂jω·[∂j(Sω)−(∂j u·∇)ω]. Ekvivalentno R=−∫Δω·Sω−∑i,j,l∫(∂jω_i)(∂j u_l)(∂lω_i). Definiraj q=I/G, κ=P/G (kvadrat efektivne vrtložne valne frekvencije), b=q−νκ. Tada G'=2bG, q'=(A_s+B_p+νV)/G−2bq, κ'=2R/G−2νQ/G−2bκ i b'=(A_s+B_p+νV−2νR+2ν²Q)/G−2b². Na b=0 smjer transverzalnog prijelaza određuje predznak brojnika. Jednadžba nije zatvorena Riccatijeva ograda. q,b [T^-1], κ [L^-2], b' [T^-2].

Za G>0 i κ>0, χ=q/(νκ), dτ=νκ dt, d log G/dτ=2(χ−1), ∫[b]_+dt=∫[χ−1]_+dτ. χ i τ invarijantni su pri NS skaliranju na R³ s fiksnom ν. Potrebna je apriorna ograda ovog integrala do potencijalnog vremena gubitka regularnosti, ne samo opažanje obrata. Po Parsevalu Q/G−κ²≥0 je varijanca |k|² s težinama |ωhat|²/G. κ'=2(R/G−qκ)−2ν(Q/G−κ²). Viskozna selekcija slabi srednju frekvenciju vrtložnosti pri danom nelinearnom doprinosu. A_s/G=Var_ω(α)+q²+E_ω|β|², α=ξ·Sξ, β=Sξ−αξ, ξ=ω/|ω|, E_ω težina |ω|²/G. Član −2q² sam nije dovoljan za ogradu.

## Numerička provjera

rate.py: pun nelinearni periodički Fourier-Galerkin RK4, kutija [0,2π)^3, strogi 2/3 cut, inicijalni profili seed0 i seed17 iz prethodnog rada; globalna dijagnostika svakih .05. Neovisna usporedba trenutnog deriviranja diskretnih G,I,P iz RHS s kontinuumskim identitetom na proširenoj mreži M=3N/2, puni tlačni Hessian iz −Δp=tr A² (bez rezanja viših modova tlaka). M>4*max zadržane komponente k, pa su globalni integrali četvrtog reda nealiasirani; produkti unutar neprojiciranog kontinuumskog polja mogu generirati više modove, zato kontinuumski i Galerkin I' nisu strogo isti. Heuristički stop kad više od 1% P leži u modovima max|k_j|≥.8 N/3; nije certifikat konvergencije. Obrati linearno interpolirani između uzoraka .05; znamenke ne predstavljaju certificiranu točnost vremena.

| N | dt | ν | seed | zadnji t | prijelaz −→+ | prijelaz +→− | max abs b' defekt | rep P na kraju | ∫[b]+dt |
|---|---|---|---|---|---|---|---|---|---|
|24|.0125|.03|0|.5|.336131|—|1.62e−7|1.33e−6|.00181149|
|32|.0125|.03|0|2.3|.336131|1.957388|8.56e−4|.010157 (stop)|.05201427|
|40|.00625|.03|0|2.3|.336131|1.957381|8.11e−5|.0020565|.05201435|
|32|.0125|.1|0|2.5|—|—|1.96e−8|1.15e−6|0|
|32|.0125|.03|17|.8|.208986|neutvrđen|.004634|.013155 (stop)|.03414233|
|40|.0125|.045|17|1.5|—|—|.0002921|.0027377|0|
|40|.0125|.035|17|1.2|.270808|.722686|.0012857|.0079335|.01208665|
|32|.00625|.035|17|.8|.270808|.722654|.00296185|.0092401|.01208534|

Prvi obrat N40 seed0 ν=.03: q=.18038150=νκ, κ=6.01271681, q'≈−.00323243, (νκ)'≈.06610362, b'_continuum≈−.06933902, b'_Galerkin≈−.06937294, rep P .00116771. Doprinosi A_s/G=.21442398, B_p/G=−.07879892, νV/G=−.13885749, −2νR/G=−.27316549, 2ν²Q/G=.20706187, −2b²≈0 (interpolacija malog kvadratnog člana −2.97e−6). Drugi obrat N40 seed17 ν=.035: q=.32876129, κ=9.39317975, q'≈+.05751129, (νκ)'≈+.34646641, b'_continuum≈−.28906051, b'_Galerkin≈−.28915035, rep P .00089330. Doprinosi .50644173, −.00637753, −.44255291, −.79460098, +.44813457, −2b²≈0. q' i (νκ)' računati na interpoliranom b=0; zbog zasebne interpolacije kvadratnog člana zbrojevi se razlikuju malo od b'_continuum. U prvom slučaju ~95.3% negativne promjene b dolazi od povećanja relativne disipacije. U drugom slučaju q još raste, ali sporije od disipacije. N40 seed0 apsolutni defekt log(G/G0)−2∫b=.00010717 na kraju, seed17 ν=.035 .00050243 na kraju; vremenska trapezna kvadratura dijagnostike .05. Nije pogreška cijelog NS rješenja.

Zaključak: rast relativne disipacije može izazvati obrat čak dok napajanje raste. Dva slučaja ne daju opću garanciju ni trajnost smirivanja. Sljedeća meta je dokaz ili protuprimjer ograde pozitivnog viška χ u viskoznom vremenu τ, uz kontrolu R/G−qκ, spektralne varijance i geometrijske nehomogenosti rastezanja. Neovisna recenzija i R³ simulacija nisu izvršene. Core nije mijenjan.

Reprodukcijski arhiv DRNAS_FIELD_RATE_TURN_2026-12-11.zip, SHA256 e717e0c55ba6029879e358006250e977d753990864dfd2f786494dc38626e363, CRC PASS, Python skripta + osam JSON tragova + README; isporučen u razgovoru, nije binarno prenesen u repo. Primjer: OPENBLAS_NUM_THREADS=1 python rate.py --N 40 --T 2.3 --dt .00625 --nu .03 --seed 0 --out s0_n40_nu03.json ; OPENBLAS_NUM_THREADS=1 python rate.py --N 40 --T 1.2 --dt .0125 --nu .035 --seed 17 --out s17_n40_nu035.json.
