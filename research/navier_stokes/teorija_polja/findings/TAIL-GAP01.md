# TAIL-GAP01 — razdvajanje regularnosti i završnog defekta energije

14.12.2026. | EGZAKTNO pod navedenim pretpostavkama; UVJETNO za nastavak. R³ OPEN. Integracijski HEAD 11174cb622a637b4dfb98ca7dbb7a14a8f7989dd. Izvori [RAW-REVISION08](RAW-REVISION08.md), [issue 416](https://github.com/Frane12/DRNAS-GENESIS/issues/416), [TAIL-POOL09](../../../fluid-theory/source/TAIL-POOL09/FINDING.md), [LIFETIME13](../../../fluid-theory/source/LIFETIME13/FINDING.md), [REMOTE-COMMUTATOR14](../../../fluid-theory/source/REMOTE-COMMUTATOR14/FINDING.md), [VORTEX-DECAY09](VORTEX-DECAY09.md), [VORTEX-DECAY10](VORTEX-DECAY10.md). Ne tvrdimo bibliografsku novost.

## 1. Završni rep = globalni energetski defekt

Neka je u glatko solenoidalno neforsirano NS rješenje na R³ za 0≤t<T<∞, ν>0, E=||u||₂²/2≤E0, Y=||curl u||₂², X=||grad curl u||₂²; fizički integrali, unitarni Fourier. E'=-νY, E_* = lim E(t). F_K(t)=||Π_{≥K}u(t)||₂²/2, F_K*=sup_{0≤t<T} F_K(t), L_K=Π_{<K}. Za fiksni K, Fourierova konvolucija i Cauchy daju |Nhat(k)|≤(2π)^(-3/2) 2E0 |k|, gdje N=-Π div(u⊗u); Leray je kontrakcija, produkt je L¹. Zato

    ||∂t L_K u||₂ ≤ (2π)^(-3/2) 2E0 sqrt(4π K^5/5) + ν K² sqrt(2E0).

Konstanta je neovisna o t, ne o K. Vrijedi za glatke prefikse bez pretpostavke uniformne H¹ ograde. Po Cauchyju L_K u ima jaki L² limes. Slabi L² trag u_T postoji: uniformna L² ograda i konzistentni jaki limesi svih niskih projekcija određuju jedinstveni slabi limes (gustoća kompaktno frekvencijski podržanih L² testova). Niska energija konvergira na ||L_K u_T||₂²/2. Zato F_K(t)→E_*−||L_K u_T||₂²/2 pri t→T za svaki K.

Definiraj Δ=E_*−||u_T||₂²/2≥0. Donja ograda lim_{K→∞}F_K*≥Δ slijedi iz prethodnog limesa. Za ε>0 odaberi K0 s ||L_{K0}u_T||₂²/2≥||u_T||₂²/2−ε, a t0 dovoljno kasno da E(t)≤E_*+ε i ||L_{K0}u(t)||₂²/2≥||L_{K0}u_T||₂²/2−ε za t≥t0. Za sve K≥K0 rep u kasnom intervalu je ≤Δ+3ε. Na kompaktnom prefiksu [0,t0] repovi uniformno iščezavaju iz jake L² kontinuitete i kompaktnosti slike intervala. Slijedi

    lim_{K→∞} F_K* = Δ.

Δ=0 ekvivalentno je jakom L² završnom tragu (slaba konvergencija plus norme). Nije ekvivalentno regularnosti. Nema potrebe pretpostaviti prostornu zbijenost za ovaj globalni zaključak. Na T³ analogno vrijedi s diskretnim zbrojem i dosljednim prostornim prosjecima. Dimenzije F,E,Δ=L⁵/t², K=L⁻¹, niskofrekvencijski RHS L^(5/2)/t².

## 2. Druga, veća kritična konstanta RAW08

Fiksiraj ρ=1/16, d=31/32, τ=1/(νK²), λ=d/τ. B=F_{K/2}, W=clip((|k|²/K²−1)/3,0,1), Z=<u,Wu>/2−ρ B, Pρ=Z'+λZ. S_K je izvorni RAW08 normalizirani supremum pozitivnog potpisanog eksponencijalnog integrala po pozitivnim izletima Z>0 duljine ≤τ, podijeljen s B*=F_{K/2}*. Za B*=0 S_K=0. Razdiobom izleta od zadnje nule ili 0 unatrag u prozore τ dobiva se točna RAW08 procjena

    F_{2K}* ≤ ρ F_{K/2}* + Z_+(0) + F_{K/2}* S_K/(1−e^(−d)).

Ako Δ>0, oba supremuma repa teže istom pozitivnom Δ, a Z_+(0)→0 već iz L² početnog podatka. Podijeli s B*, uzmi donji limes:

    liminf S_K ≥ (1−ρ)(1−e^(−d)) = 0.5816651360783535.

Vrijedi i uz ograničenje na dijadičke skale. Kontrapozicija: ako liminf S_K < 0.5816651360783535, završni trag je jak L² i nema globalnog energetskog defekta; lokalna mjera tada je |u_T|²/2 dx, bez atoma. Strogo ne poistovjetiti s RAW08 dovoljnim kriterijem regularnosti limsup S_K < (1/4−ρ)(1−e^(−d)) = 0.1163330272156707. Omjer konstanti je egzaktno 5. Veći prag kontrolira slabiji zaključak, liminf umjesto limsup. Nije nova univerzalna ograda S_K. Fizička brzina i energija mogu ostati konačne dok H¹ raste. Primjer samo niza glatkih solenoidalnih polja na T³: u_j=u_base + k_j^(−1/2) sin(k_j z)e1 s u_base fiksnog nižeg moda i k_j→∞. Jak L² limes, divergentan Y. Niz NIJE NS putanja; pokazuje zašto sama topologija L² ne daje H¹ kontrolu.

## 3. Kraći most prema DECAY09: spektar i momenti

Za E,Y>0 stavi R=2EX/Y²≥1 (Cauchy). Za vjerojatnosnu energijsku mjeru dμ=|û|²dk/(2E), x=|k|² ima μ-sredinu Y/(2E) i drugi moment X/(2E). Po Cauchyju na repu,
Eμ[x 1_{x≥K²}]≥(Eμ[x]−K²)_+, pa

    F_K/E ≥ (1−2EK²/Y)_+² / R.

Nema pretpostavke o obliku spektra, fazi, tlaku ili monotonosti Y. Za Y=0 u∈L²(R³) ⇒ u=0. Na T³ odvoji konstantni mod ako je potreban. Ako Y(t_j)→∞, E_*>0 i R(t_j)≤R0, fiksiraj K i uzmi limes po t_j, zatim K→∞. Dobiva se Δ≥E_*/R0>0, a time nužna velika RAW08 akcija na svim dovoljno visokim skalama u smislu donjeg limesa. Ako je Φ0=F(X/Y²)^(3/5), F=∫|ω|^(6/5), dualna Soboljevljeva ograda sqrt(2E)≤C_S F^(5/6) daje R≤C_S² Φ0^(5/3). Zato za Φ0≤M na nizu s Y→∞ i E_*>0 vrijedi Δ≥E_*/(C_S² M^(5/3)). Ovo je kraći spektralni dokaz globalnog defekta, ne zamjena DECAY09 dokaza prostornog atoma. Ako je E_*=0, zaključak o pozitivnom defektu ne slijedi. S druge strane, Δ=0 uz E_*>0 i Y→∞ zahtijeva R→∞. DECAY10 zasebno daje lokalne uvjetne pritisne/difuzijske obveze; nisu automatski ekvivalentne spektralnom S_K. Za opću regularnost preostaje ili kritični uniformni rep ili druga apriorna kontrola istog rješenja (uključujući divergentan R). Ne koristiti konačnu E kao zabranu sloma.

## 4. Provjere i reprodukcija

Lokalno izvršen tail_gap01.py: 20.000 egzaktnih Fraction regresija spektralne Cauchy ograde, apstraktne diskretne memorije i omjera konstanti. Četiri ZIP-a preuzeta iz originalnih Actions artefakata i neovisno SHA256/CRC provjerena; tri NS09 (16807637549,16806119076,16806649988) daju 9 punih polja i 45 fiksnih rezova K=2,4,8,16,32. Puni projektirani rotacijski i advektivni RHS, prostorni prosjeci T³, bez nove evolucije. Max defekt operatora 2.1527266789019928e−15, ukupnog nelinearnog rada 1.6653345369377348e−16, RAW08 sharp-B bilance 2.220446049250313e−16. 18 nenultih donjih ograda, svih 45 prolazi; R=5.2977239401–6.9599854997. Diskretna Fourierova konvolucijska ograda za N_low prolazi (najveći stvarni/bound .00484160819); vrlo gruba, ne kandidat za uniformno zatvaranje visokih skala. N96 dt i N128 pri istom dt su zasebni uzorci, ne dokaz prostorne/vremenske konvergencije ni R³. Lokalni source SHA256 ae13a5aabfb883244b6d10ad53e1746920d5b9095f89c6866ff859fa568ece0f; JSON d0b4fbdf2e1ed250a09262ab543e9523c4963cfd6a1bd3984091c9c2ae4d63c3. Apstraktna memorija nije NS evolucija.

SHELL-COHERENCE02 CI [49396092685](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49396092685) SUCCESS, job 152032973836; ZIP 16812165348 SHA256 78b4b90724e501dc25f121dc8c1b71551c8af18a90c6a7bdb7632745cd275ceb CRC PASS, 12500 kontrola, 9 stanja. R_affine/V_rad=.9883151508–.9999213248. Simpson rezidual endpoint L za N128 2.69108342 (tri uzorka), nije kontinuumski integral; ne ponavljati tu trajektoriju samo da bi se smanjio ovaj dijagnostički rezidual. Pokrenuti jeftin neovisan CI replay ove nove spektralne ograde, bez novih DNS. Izravno provjeriti sljedeći log, ne smatrati registraciju izvršenjem.

## 5. Globalna sinteza i provenance

Pregledana stara RAW08, TAIL-POOL09, LIFETIME13, REMOTE-COMMUTATOR14, EXIT63_PENDING, DECAY08–10, novi COHERENCE02, 30 posljednjih runova, 30 otvorenih PR-ova, workflow imenik (179), native NS-SAT/MathPhy konfiguracije. Posljednja dva ciklusa nisu neovisno reproducirala kompletne EXIT certifikate (2.03/2.22, noviji 2.48, EXIT68 otvoren) niti FT31-I. Stari 2.6 dokumenti locirani u Library, naslovni izvodi uspoređeni, ne kompletna ponovna recenzija. 6.13R final lokalni parent hash potvrđen. Paralelni DECAY10 očuvan; nije neovisno recenziran u cijelosti. Literatura: [Leslie–Shvydkoy, Energy Measure](https://arxiv.org/abs/1705.04420), [S. Shvydkoy, Energy Concentration and Drain](https://arxiv.org/abs/1205.1544), poznati uvjetni rezultati, ne tvrdnja da energetska klasa sama isključuje atome. Prioritet: izravno ograničiti potpisanu akciju za jednu proizvoljnu putanju, ne tražiti pozitivnu trenutačnu varijancu; razdvojiti prag za gubitak L² od kritične regularnosti. Native SAT/MATH/NHC NOT_RUN; H12, FT31-I, EXIT_R3, GLOBAL_R3 OPEN. Bez force-pusha ili proof admissiona.


## 6. Završni CI audit i PDF 6.14R
[Run 49405382600](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49405382600), job 152066042082 SUCCESS. Izlazni [artefakt 16814268662](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49405382600/artifacts/16814268662), 7690 bytes, SHA256 8bc4c6cff6a5f34699aea204eeb4aac38e20f30591aa464b8d5be5a0f38b42ed neovisno ponovno izračunan; CRC PASS. JSON SHA256 d0b4fbdf2e1ed250a09262ab543e9523c4963cfd6a1bd3984091c9c2ae4d63c3, byte-identical lokalnom. Potvrđena reprodukcija u drugom izvršnom okruženju, ne neovisna stručna recenzija dokaza. Lokalno stvoren 6.14R (1281 stranica, 458 knjižnih oznaka), 4 nove stranice vizualno provjerene; 3 uzorka parent stranica pixel-identical. [Manifest](../TAIL_GAP01_PDF_MANIFEST.json), binarni prijenos nije izvršen. Nema novih DNS, proof admissiona ili native modula. R³ OPEN.
