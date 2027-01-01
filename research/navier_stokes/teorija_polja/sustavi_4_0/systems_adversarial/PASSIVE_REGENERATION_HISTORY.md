# FIZIKA FIRST — stvarna nova vrtložnost naspram pasivne povijesti

Base `17bb541335ce84d8a40a2502bebdb5147345e71d`. Puna neforsirana 3DNS, isti fluid, sve tri komponente, bez mijenjanja brzine. ¾D₃ netaknuto. Globalna regularnost OPEN. Ovo je numerički prvi korak prema `HANDOVER_THEOREM.md` i `JOINT_REGENERATION_SPECTRAL_PRICE.md`.

## Egzaktan analitički spoj (na glatkom prefiksu ℝ³ ili T³)

Neka je D=∂t+u·∇, L=D−νΔ, w=ω, s=Sw, H=∇²p, U(t,a) stvarni skalarni propagator advekcije-difuzije istog u, primijenjen po komponentama. Duhamel daje

    v(t)=U(t,a)w(a), F(t)=w(t)−v(t)=∫_a^t U(t,r)s(r)dr.

v ne mora biti solenoidalni zasebni vorticity fluid i ne utječe na u. To je pasivni zapis stare vektorske konfiguracije, nije drugi NS tok. F je cijeli aktivni odgovor istezanja, prenesen kroz stvarni u. U finite Galerkin postoje dodatni projekcijski ostaci. Izoliramo ih analitički; numerički F je stvarna razlika diskretnih polja i ne pretpostavljamo da je kontinuumski propagator identičan Galerkinovu.

Sada jači povijesni most: LS=−S²−Ω²−H, Lw=Sw, Ωw=0. Leibniz daje

    Ls = (LS)w+S Lw−2νΣ_i(∂_iS)(∂_iw)
       = −Hw−2νΣ_i(∂_iS)(∂_iw).

Stoga, uporabom U(t,r)U(r,τ)=U(t,τ) i Fubinija na glatkom prefiksu,

    F(t) = (t−a)U(t,a)s(a)
         −∫_a^t (t−r)U(t,r)H(r)w(r)dr
         −2ν∫_a^t(t−r)U(t,r)Σ_i(∂_iS(r))(∂_iw(r))dr.           (A)

Tri stvarno potpisana vektorska izvora: preneseni početni zalet istezanja, cijela kasnija tlačna reakcija i deformacijsko-viskozni miješani gradijenti. Viskozna advekcija-difuzija je već u U; ne dodajemo novu zalihu. Ako na glatkom trigonometrijskom Galerkin rješenju definiramo stvarni ostatak ρ=Lu+∇p i r=curlρ, u Ls ulaze sym∇ρ·w+S r; u F ulazi i ∫Ur. Za kontinuumski U uz takav glatki u formula (A) dobiva ta dva poznata dodatna kanala. Ako se sam U diskretno reže, komutatori i razlike diskretne propagacije ostaju dodatni numerički defekti. Ovdje računamo samo ukupni F, ne tvrdimo da je (A) već numerički razdvojena po trima izvorima.

Za istu materijalnu oznaku χ, bez promjene pripadnosti tijekom računa:

    G(w)=G(v)+G(F)+C(v,F),
    G(h)=1/2∫χ h⊗h,
    C(v,F)=1/2∫χ(v⊗F+F⊗v).

C je potpisani miješani tenzor, ne novi izvor. Globalno Z=Z_v+Z_F+∫v·F, isti identitet lokalno. U svakom smjeru e, |eᵀCe|≤2√(eᵀG(v)e·eᵀG(F)e). C može biti negativan dok Z_F i stvarni Z rastu. Trošak stvarno nove konfiguracije u HANDOVER_THEOREM ograničen je ||F||_1≤√2∫Z; materijalni nuklearni račun i glatki 24-komponentni račun iz prethodnog izvoda su donji pokazatelji istoga ||F||_1, nikad se ne zbrajaju. Na geometrijski rastućim rekordima R_j i M_j reda R_j²/ν³ i dalje nema isključene sumabilnosti. (A) daje preciznu metu za novi vremenski potpisani račun, ne znak svake reakcije.

## Numerika

K5 opt09 ista početna konfiguracija, ν=10⁻⁴, periodička kutija 2π³, native `advance.cpp` pozvan u svakom RK stupnju. Dodatni pasivni zapisi rješavaju ∂tv=−P_K div(u⊗v)+νΔv po komponentama. Tijekom prvog intervala nosi se v0 iz t=0. Na prvom spremljenom čvoru s Z≥2Z0 (t=.275) inicijalizira se zasebni v1 iz stvarne w te se obje povijesti dalje pasivno razvijaju simultano. To nije reset brzine, čestica ili prvog zapisa. U prvom razdoblju v1 ne postoji. Koraci, CFL i RK4 ostaju određeni brzinom. N80/N112 uspoređuju se s referentnim run.json iz main 0.43.0. Duhamelovi prostorni i vremenski diskretni defekti, normiranje uzorčanim maksimumom i kvadratura mogu se razlikovati od kontinuuma; cijene su numeričke provjere, ne dokaz analitičke kontrakcije.

Pozitivni materijalni udjeli C,N,O_cube iz istih početnih 4096 Sobolovih čestica. C,N pokrivaju početnu potporu tih zona, O_cube nije cijela vanjština. Svi lokalni potpisani 3×3 tenzori; dodatni 24×24 Gram za glatke sektore κ4,8: low multiplier exp(−k_i²/κ²), high=1−low. 8 sektora zbraja se u identitet, ali nije ortogonalno; križni blokovi obavezni. Gornja ograda konstanti B1=27, B2=√125 koristi TV≤1 za low i ≤2 za high; cilj nije umjetno optimizirati tu konstantu na konkretnim podacima. Diskretna normiranja M koriste mrežni max |w| pri početku/završetku, ne dokazni supremum. Cijena glatkog Grama ne zbraja se s običnim Gramom ili drugim κ.

Važna veza s korisnikovim `DRNAS_Obnova_i_preuzimanje(1).pdf`: u faznom pokusu 90° lokalna viskozna difuzijska razmjena nosi oko 86% neto prirasta u označenoj zoni (ukupan viskozni doprinos negativan). Zato je važno pratiti v i F, a ne svaki prirast označiti kao novu proizvodnju. Ovdje je početni K5 odvojen od tog faznog pokusa, ne tvrdimo da su isti uvjeti. Sljedeća kontrola može primijeniti isti zapis na faze 0°,75°,90° i zone oko z=π, uključujući stvarni križni tenzor i (A).

Za M_v,M_F>0 u zoni definiramo korelaciju c=C_trace/(2√(M_vM_F)). Ona nije kut jedne čestice nego kut dvaju vektorskih funkcija u ponderiranom L², −1≤c≤1. Aktivni prirast prema pasivnom stanju je M_F+2c√(M_vM_F); negativan je ako c<−(1/2)√(M_F/M_v), iako M_F>0. Točna tenzorska inačica čuva sve smjerove: C negativno definitan znači negativni miješani doprinos za bilo koji fiksni nenulti kosi vektor. To ne znači da je G(w)−G(v) negativno definitan jer G(F)≥0. Ta dva pitanja ne zamjenjujemo.

## Neovisna kontrola native stanja

`test_native_invariance.py` uspoređuje originalni `advance` i prošireni `passive_advance` s oba pasivna vektora u tri intervala na 32³ i 48³. Svih 6 kontrola: identična stvarna polja (prve četiri spremljene komponente), čestice, RK ledger i broj koraka do prikazane nule. Na 80³/112³ dodatno uspoređujemo arhivirane referentne E,Z, ledger i korake pri svakom uzorku. U repu podaci su REFINE; ovo nije certifikat kontinuuma.

## Rezultati — 63 puna stanja kroz tri mreže

N64/N80/N112, 21 čvor t=0,.025,…,.5. Drugi rekord dosegnut samo na 112³; 64³ i 80³ završavaju blizu, ali ispod njega. Referentni E,Z i broj koraka na svih 21 uzoraka N80 i N112 podudaraju se egzaktno s pohranjenim `run.json` iz 0.43.0; maksimalna razlika ledgera 2.89e−14. Prvi prag je između .25 i .275; v1 se inicijalizira na čvoru .275, ne interpoliranom vremenu. U 112³ drugi prag je između .475 i .5. Tlak i stvarni NS operator nisu modificirani.

| N | Z/Z0 završno | Z_v prvi | Z_F prvi | C_trace prvi | Z_v recent završno | Z_F recent završno | C_trace recent završno |
|---|---:|---:|---:|---:|---:|---:|---:|
|64³|3.867274|4.887614|4.332828|+1.082742|10.274512|13.786528|−5.140172|
|80³|3.945798|4.887613|4.336702|+1.083646|10.277764|13.987533|−4.960244|
|112³|4.008082|4.887613|4.338003|+1.083893|10.277811|14.157010|−4.825040|

Prvi globalni prirast s pozitivnom križnom reakcijom prelazi na drugi s negativnom križnom reakcijom. Drugu obnovu negativna interferencija ne zaustavlja: na 112³ novi dio globalno više je nego dovoljan da nadoknadi −4.825040. To je konkretan samokočni član, ne univerzalna zabrana regeneracije. Pasivna enstrofija od t0 do .5 na 112³ 4.892560→4.880645. Viskozna cijena nije nestala, ali kod ν=1e−4 u ovom intervalu pasivni zapis zadržava znatnu pohranu. Njegov vektor se ipak preslaguje.

**Materijalni račun 112³ (normaliziran prema volumenu kutije; O_cube samo unutar početne kocke):**

| interval/oznaka | M_v | M_F | tr C | M stvarno | korelacija c |
|---|---:|---:|---:|---:|---:|
| prvi C | .771464 | .227205 | −.796245 | .202424 | −.950934 |
| prvi N | 1.313022 | 1.189347 | +.032871 | 2.535241 | +.013152 |
| prvi O_cube | 1.579158 | 2.871876 | +1.957725 | 6.408760 | +.459649 |
| drugi C | .201666 | .026862 | −.137772 | .090756 | — |
| drugi N | 2.520622 | 2.640807 | −2.012086 | 3.149343 | — |
| drugi O_cube | 6.351988 | 11.320763 | −2.865969 | 14.806783 | — |

Prva C korelacija −.948876/−.951712/−.950934 (64/80/112), stabilna. Na 112³ prvi C eig križnog tenzora (−.792347,−.002059,−.001839) i O_cube (+.046152,+.102821,+1.808752). N ima miješani znak. U drugom intervalu C eig (−.136902,−.000600,−.000270), N (−.729590,−.661661,−.620835), O_cube (−1.461558,−1.334082,−.070329). Na 64³/80³ isti znakovi. To je agregat po materijalnoj oznaci, ne tvrdi da svaka pojedina točka ima samokočenje u svakom smjeru. Najslabiji negativni O_cube smjer mijenja amplitudu među mrežama, REFINE amplitude. Nije izračunan puni globalni križni tenzor izvan početne kocke, globalni križni trag jest iz cijele kutije.

Nikad ne poistovjetiti pasivni zapis s fizički odvojenim vrtlogom. Negativan C označava potpis odgovora novog istezanja prema pasivnom stanju na istom fluidu. Prvi C ima skoro maksimalno destruktivno miješanje, a stvarna M_C ostaje znatno ispod pasivne. Druga cjelina može unatoč tome rasti. Kad se pasivni zapis inicijalizira na prvom rekordu, isti stari materijal u svim zonama daje ovaj negativan efekt.

**Cijena po disjunktnim intervalima na 112³:** empirijski globalni nuklearni račun .109193+.136276=.245470; materijalni račun C,N,O_cube .133339+.136591=.269930. Suma numeričkih ||F||₁=1.680657, zajednička obična energetska ograda 7.369112. Glatki 24×24 Gram donji pokazatelj (gruba B1 B2) zbroj .000453210 na κ4 i .000428261 na κ8. Nijedna cijena se ne pribraja drugoj. Sve su evaluirane s uzorčanim maksimumom, stoga numeričke provjere, ne intervalno certificirani dokaz ograničenja. Zbroj cijene iz stare povijesti 0→.5 nije dodatni događaj. Nema nesumabilnog manjka iz dva rekorda.

Zatvaranje skalarnog G ≤3.56e−15, lokalnog tenzora ≤3.07e−14, povratka glatkih sektora na lokalni tenzor ≤1.78e−14 na sva tri pokusa. Rubni spektralni udio na .5 64³ 7.82%, 80³ 5.32%, 112³ 2.30%. REFINE prostorne amplitude i dokazni limes; PASS za konzistentne predznake i native neovisnu kontrolu. OPEN globalna regularnost.

Reprodukcija: DRNAS_REPO=/path/to/DRNAS-GENESIS python run_passive.py N80 --N 80 --threads 3; analogno za 64 i 112. C++ linker koristi isti FFTW3 C ABI i advance.cpp. U ovom pokusu dt=.01, CFL .55; 112³ referentni cap .008 nije aktivno promijenio korake, potvrđeno egzaktno iz svih 21 čvorova. `analyze_passive.py N64/results.json N80/results.json N112/results.json`; `plot_passive.py`. Sirovi zapisi u `passive_64.json.gz`, `passive_80.json.gz`, `passive_112.json.gz`; svaki zapis sadrži sve lokalne 3×3 i 24×24 Gram matrice, ne kompletna 3D polja. Referentni run.json i test invariance uz kod. ¾D₃ netaknuto.
