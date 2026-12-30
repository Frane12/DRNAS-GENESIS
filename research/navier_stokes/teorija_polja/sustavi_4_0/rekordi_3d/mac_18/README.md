# DRNAS Fluid 1.8.0 · opažljivost, lokalna prognoza i dva rekorda na MAC mreži

[Obnova dotoka po klasama](returns/README.md) povezuje oba udvostručenja s 2D i 3D kontrolama, egzaktnim kontraprimjerima NEMESIS i neovisnom usporedbom MAC polja do 128³.

[Mobilni pokusi 64³ uz Δt i Δt/2](mobile64_dt/README.md) prate prijenose između modova na jednakim pragovima, uvjetnu donju ogradu cijene i protuprimjer za univerzalan predznak.

Neforsirani periodički 3DNS, puni nelinearni transport i projekcija tlaka. Referentni proračuni na računalu koriste Androidovu C++ jezgru kroz JNI, FP32 polja, SSPRK3 i dvostruku preciznost za dio dijagnostike. Novi čitači su odvojeni od jezgre. Nema dodatnog člana sile ni alokacije ¾D₃. Opća regularnost i mogućnost sloma ostaju otvorene.

**Najvažniji nalaz.** Na mreži 32³ oba člana faznog para kreću s Y ≈ −0,02285. Kvartične kontrakcije Q₄ ≈ +13,778 i −3,752 razlikuju ih. Na jednakom horizontu T = 0,004 lokalna ograda za promjenu pune Z daje razdvojene procjene suprotnih predznaka. [Izvod, pretpostavke i RK4 provjera](LOKALNA_OGRADA.md) te [rezultati](phase_bound.json). Račun ograde je u FP64 bez certificirane intervalske aritmetike. To ne pokazuje da je Q₄ dovoljan opis proizvoljnog stanja. Mrežna verzija para nema sve egzaktne jednakosti kontinuiranog primjera.

## Dva udvostručenja na istoj putanji

Smicanje 3D prema [referentnom pokusu](../README.md), ν = 0,004 zaokružen na FP32. Z je puna enstrofija kao prostorna sredina, μ = h_mreže/η je indikator razlučivosti. Vremena prelazaka t₁ i t₂ u tablici dobivena su linearnom interpolacijom Z. Prijenose, cijene i derivacije računamo na stvarnim prvim prihvaćenim stanjima preko praga. Njihova su vremena u actual_records u [reference.json](reference.json).

| CPU | koraka | t₁ | t₂ | Z(4)/Z₀ | ρ za (1,8] | μ pri drugom |
|---|---:|---:|---:|---:|---:|---:|
| 32³ | 90 | 2,096364 | 3,822019 | 4,238946 | 39,7300 % | 4,422 |
| 64³ | 189 | 2,078032 | 3,765479 | 4,316946 | 39,2961 % | 2,208 |
| 64³, korak / 2 | 377 | 2,078052 | 3,765478 | 4,316951 | 39,3551 % | 2,208 |
| 96³ | 297 | 2,074676 | 3,754145 | 4,334114 | 39,2947 % | 1,472 |

Na 96³ par ±(1,2,0) prima energiju na prvom dosegu (F ≈ +0,03613) i predaje na drugom (F ≈ −0,03744). Za drugi doseg ρ pada s 39,295 % na 5,063 % kad se isključi ljuska (1,2]. Na (4,8] ostaje 1,048 %. Saldo zajedničke ograde za (1,8] iznosi +0,20595. Zaseban W za [4,8) iznosi −0,002084. Ne zbrajamo ih. Ovi podaci sami ne određuju kumulativnu cijenu kroz sljedeći par.

### Što se mijenja na drugom dosegu

Pratimo [diferencijal X² i ρ](../../joint_x_rho/README.md). U toplinskom operatoru i Z koristimo MAC svojstvene vrijednosti. Fizičke ljuske i D_Λ koriste |k|. Na 96³ iznos δ = A_R/(νZ_m) ≈ 111,91 nije u sporom režimu. Pojas je fiksan. Nema primjene praga od 20 %. Puni integral s volumenom (2π)³ daje X² ≈ 4817,71 i (X²)′ ≈ +692,51. Vrijednosti za prostornu sredinu odvojene su u norms.mean.

Za (1,8] na toj snimci J′ ≈ +0,208423, ρ′ ≈ +0,111757. Razlaganje J′ na ulazne modove s rezom |k| ≤ 4 daje LL +0,329403, LH + HL −0,007073, HH +0,000368, viskoznost −0,004494 i referentne kvadrate −0,109780. Mješoviti član je dobiven polarizacijom. Zbroj je provjeren izravnim kvadratima optimalnih reziduala te centralnom razlikom cijene duž pune tangente. Najveća apsolutna razlika za J′ u svih šest ispitanih pojaseva i svim serijama s dva praga manja je od 5·10⁻¹². To je provjera diferencijalne formule na jednoj točki. Predznak se može promijeniti.

### Razlučivost i neovisne provjere

- Na drugom rekordu za 32³ uključena su upozorenja razlučivosti i razlike deformacije. Na 64³ uključeno je μ > 2. Na 96³ obje su maske nula. Neovisna usporedba i dalje zahtijeva oprez.
- [64³ prema 96³](grid64.json) na zajedničkoj kocki |k_i| ≤ 31 daje relativni H² razmak 0,068668 na drugim prihvaćenim dosezima. Za svaki smjer brzine uklonjen je fazni pomak lica. Težina kvadrata norme je (1+|k|²)². Nazivnik je norma drugog polja na zajedničkom rezu. Rep 96³ izvan reza ima relativnu H² normu 0,009285 prema cijelom polju 96³. Uz odvojene linearne interpolacije brzine u procijenjenim vremenima prelazaka razmak je 0,067523. Različita vremena i različite prostorne mreže utječu na usporedbu.
- [64³ prema 64³ s pola koraka](time64.json) na drugom dosegu daje 0,000422 ili uz interpolaciju 0,000202. Raniji uvjet 10⁻⁶ ostaje nezadovoljen. Tu su i usporedbe [32³ prema 64³](grid32.json), [CPU prema softverskom Vulkanu](vulkan.json) i [prekinutog pa nastavljenog računa](resume.json).
- verify_transit.py iz spremljenih snimki ponovno računa tok, projekciju, tlakovnu reakciju, Q₄, Z″ i modalne izvode, W i J. Četiri rekonstrukcije po seriji oko dva praga daju relativna L² odstupanja brzine po jednom koraku ispod 3,7·10⁻⁸. Provjera jednog koraka ne procjenjuje globalnu pogrešku. Oznaka NUMERICAL_ONLY ostaje i kad sve provjere prođu.

## Reprodukcija

Python 3.10+ i NumPy 2.0+. U samples su dva izdvojena skupa numeričkih podataka za lokalnu ogradu. Sadrže točna početna FP32 polja iz pokusa, zapis feedback i pripadne metapodatke. Sljedeća naredba iz ove mape ponavlja procjenu bez telefona.

~~~bash
python3 local_bound.py samples/mac_32_2_0_7.zip samples/mac_32_2_0_8.zip
~~~

Za ostale skripte potrebni su **puni** ZIP-ovi iz DRNAS Fluid 1.8.0. [Postavke pokusa i formati](PRIJELAZI.md). U imenima mac_N_d_b_s.zip brojevi su mreža, djelitelj koraka, način (0 CPU, 3 Vulkan) i scena (6 smicanje, 7 i 8 fazni par). Sažeci sadrže otiske izvornih punih ZIP-ova, vremena, stvarne presjeke i provjere. Primjeri nakon spremanja ZIP-ova pod tim imenima slijede u nastavku.

~~~bash
python3 verify_transit.py mac_96_1_0_6.zip
python3 compare_transit.py mac_64_1_0_6.zip mac_96_1_0_6.zip
python3 local_bound.py mac_32_1_0_6.zip mac_64_1_0_6.zip mac_64_2_0_6.zip
~~~

Za nastavak su najkorisniji puni ZIP-ovi s neovisnog uređaja za 64³ s pola koraka, 64³ i 96³. Potrebna je usporedba pokusa s istom postavkom preko različitih uređaja te 64³ prema 96³ na istom uređaju.
