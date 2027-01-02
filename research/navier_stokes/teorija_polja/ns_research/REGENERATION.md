# Potpisana regeneracija i povrat zone B

**CORE 0.46.0 · DRNAS NS 2.4** · [Analitički izvod](REGENERATION_PROOF.md) · [Podaci](replays/0.46.0/) · [Interaktivni grafovi za preuzimanje](replays/0.46.0/regeneration.html) · [Matrice i skupine](replays/0.46.0/work.json)

Na K5 opt09 povrat potpisanog doprinosa B nosi skupina koja je u t = 0,400 imala m ≤ 0. Njezin dobitak nadjačava gubitak početno povoljne skupine. U tom dobitku presudan je predznak člana −dev Ω² u bilanci za cijelu skupinu. Tlak zbirno koči. Izravna tlačna promjena lokalnog oblika ipak pomaže pri dijelu zabilježenih prijelaza.

Ovo je nalaz na istim materijalnim oznakama periodičkog K5 pri ν = 10⁻⁴. **Prostorna konvergencija REFINE. Globalna regularnost OPEN. ¾D₃ netaknuto.**

## Tko se vraća

CORE nastavlja iz drugog stvarnog rekorda [0.45.0](CONCENTRATION.md) uz iste Fourierove koeficijente i položaje svih 7 168 oznaka. Prefiks i nastavak pripadaju istom toku u svakoj kontroli. A ima 1 024, B 2 048, C 4 096 oznaka. U B jednom zamrznemo skupine po znaku m = −√6 tr S³. Za bilo koju skupinu D pratimo η_D = ∫_D m / ∫|S|³ sa zajedničkim nazivnikom. Ne premještamo oznake za maksimumom.

| Mreža, dt/2 | Δη_B od 0,400 do 0,475 | Početno m > 0 | Početno m ≤ 0 |
|---|---:|---:|---:|
| 64³ | +0,008123 | −0,032328 | +0,040451 |
| 96³ | +0,010825 | −0,028489 | +0,039314 |
| 160³ | +0,007630 | −0,033715 | +0,041346 |

Na 96³ η_B raste 0,22262847 → 0,23345370. U početno nepovoljnoj skupini zbir ostaje negativan, −0,05193640 → −0,01262234. Od 829 oznaka njih 268 završava pozitivno i daje +0,04169946, preostalih 561 daje −0,00238540. U suprotnom smjeru 209 od 1 219 početno pozitivnih završava nepozitivno. Krajnji znak služi opisu već izmjerene putanje.

**Kako je to povezano s FC?** Na 96³ promjena Q = FC iznosi +0,03037829. Simetrična razdioba produkta daje +0,01608024 iz χC i +0,01429805 iz η. Potonji dio čine A −0,00004326, B +0,01376953, C −0,00043635 i razlika čestične kvadrature +0,00100814. Unutar B promjene su −0,03623737 i +0,05000690. Uzorkovanje je važnije od pojedinačnih malih A i C. Zbog toga ne dodjeljujemo preostalu razliku određenoj zoni.

## Zajednička potpisana bilanca

Na 96³ s dt/2 = 0,0025 ponovljeno je očitanje na svakom prihvaćenom koraku između 0,400 i 0,500. Na zajedničkim čvorovima do 0,475 polja i položaji podudaraju se egzaktno s pohranjenima. U 0,500 najveće odstupanje položaja je 1,78 × 10⁻¹⁵. Tablica koristi trapezne integrale izvora η′ do 0,475 i devijatorski rastav.

| Izvor | Početno m > 0 | Početno m ≤ 0 | Cijela B |
|---|---:|---:|---:|
| Deformacija | +2,361458 | +0,310404 | +2,671862 |
| Rotacija | −1,646310 | +0,064973 | −1,581337 |
| Tlak | −0,740875 | −0,334570 | −1,075445 |
| Viskoznost | +0,000219 | −0,000078 | +0,000141 |
| Fizički zbroj | −0,025507 | +0,040729 | +0,015222 |
| Razlika projekcije i interpolacije | −0,002977 | −0,001411 | −0,004388 |
| Integrirani projicirani izvod | −0,028483 | +0,039318 | +0,010835 |
| Izmjereno iz krajeva | −0,028489 | +0,039314 | +0,010825 |

Transport je u gibanju oznaka. Ostaje razlika vremenske kvadrature od 9,45 × 10⁻⁶ za B. Rjeđi uzorci na toj putanji daju +0,011217.

**NEMESIS je promijenio vrijeme podjele, identifikatore, interpolaciju, mrežu i korak.** Za skupinu m ≤ 0 parcijalni zbroj deformacije, tlaka i viskoznosti iznosi −0,024244, a rotacijski doprinos +0,064973. Isti obrat predznaka javlja se u svih 29 izvedenih provjera. To su tri početka (0,375, 0,400 i 0,425) i zajednička podjela po oznakama iz 96³ dt na šest putanja, tri gušće prostorne kvadrature uz red interpolacije 12 i dva gušća vremenska zapisa na 96³. Provjere dijele podatke. Nisu neovisne replike.

U tih +0,064973 rotacija doprinosi brojniku +0,073625, a promjeni nazivnika −0,008652. Druga podjela istog iznosa daje promjenu oblika +0,000680 i relativnih težina +0,064293. **Predznak rotacijskog doprinosa obliku ostaje REFINE** jer je na 160³ oko −0,00057. Na užem podskupu 268 povoljnih završetaka parcijalni zbroj već je pozitivan (+0,013069). Tvrdnja da je rotacija nužna za svaku pojedinačnu promjenu predznaka ne slijedi iz pozitivne bilance skupine.

Tlačni integral u B dijeli se na oblik −0,801976 i težinu −0,273468. Tlačni doprinos η′_B slabi s −14,8417 na −13,7364. U početno nepovoljnoj skupini pojačava se s −4,1415 na −4,7519. U povoljnoj slabi s −10,7002 na −8,9845. Prema tome popuštanje ukupnog kočenja ne objašnjava dobitak druge skupine.

Zabilježen je 351 prijelaz prema pozitivnom znaku na 341 različitoj oznaci. Tlak pridonosi obliku pozitivno na oba susjedna čvora u 111 slučajeva, negativno u 234, a u 6 znak nije određen na taj način. Od 292 prijelaza naniže odgovarajući brojevi su 18, 271 i 3. Rjeđim uzorkovanjem vidi se ukupno 60 prijelaza manje. To nisu certificirane nultočke u kontinuiranom vremenu. Lokalni predznak ne dokazuje da je tlak uzrokovao idući rekord.

## GENESIS i kumulativni Fy

[Izvod](REGENERATION_PROOF.md) prvo zbraja sve potpisane izvore R = (FC)′. Zatim integrira R između trenutaka kada je preostala energija bila u omjeru δ. Tek tada uzima pozitivni dio. Na hipotetskom singularnom vremenu, uz J(S) = ∫₀ˢ Fy dσ, dobivamo

    ν² J(S) ≤ r₀Q₀ + Wδ(S)/(1−δ),
    liminf Wδ(S)/[(1−δ)ν²S] ≥ Γ* > 524,82278113.

Neovisna gornja ograda do Γ₀ ≈ 518,89299649 na neograničenom podnizu bila bi dovoljna za isključenje sloma. Izveli smo i dovoljan uvjet na matricu vremenskih korelacija sila, s negativnim križnim članom kad tlak kompenzira ostatak. Nije dokazano da taj uvjet vrijedi na svakoj putanji. Za ogradu se ne koristi druga cijena log 2.

Na konačnim intervalima koristimo izmjereno E(t)−E(kraj). U tablici je J integral Q dμ bez ν⁻². R1 do R4 su uzastopna prva dostizanja 2, 4, 8 i 16 puta početnog Z. Za 96³ dt/2 svi brojevi su u jedinicama 10⁻⁶. Redak za cijelu putanju računa se samo jednom od t = 0. Početni član ovisi o izboru intervala.

| Dionica | J | Pozitivno po izvorima | Nakon zbroja | δ = 1/2 | δ = 1/4 | δ = 1/16 | Ponderirani L¹ vremenskog ostatka |
|---|---:|---:|---:|---:|---:|---:|---:|
| R1 | 143,395 | 1695,189 | 306,283 | 306,283 | 306,283 | 306,283 | 8,860 |
| R2 | 99,277 | 3324,717 | 123,741 | 123,003 | 121,294 | 118,244 | 0,276 |
| R3 | 226,975 | 3895,357 | 227,296 | 227,141 | 227,060 | 226,996 | 2,476 |
| R4 | 315,653 | 8252,388 | 491,553 | 491,553 | 491,553 | 491,553 | 12,771 |
| 0 do R4 | 785,300 | 67006,588 | 2919,524 | 2652,092 | 2451,845 | 2429,238 | 103,998 |

Zajednička ograda na cijeloj dionici uža je 27,58 puta od zasebnog rezanja. Ostaje 3,09 puta veća od integrala. Najveći pomak dolazi od poništavanja izvora. Dulji prozor pomaže na R2 i R3, dok R4 daje primjer bez strogog poboljšanja. Vremenski ostatak koristi izmjerene rubne vrijednosti Q, pa se ovim ne predviđa budućnost. Simpsonova vremenska kvadratura daje J od 143,375 i 98,975 na prve dvije dionice. Razlike prema tablici dolaze od druge kvadrature. Omjer ∫Q dμ / ∫dμ trapeznom vremenskom kvadraturom raste s 0,14594 na 0,34303 od R2 do R3.

**Koliko ostaje nakon kompenzacije tlaka?** Na gustom vremenskom zapisu 96³ dt/2 za dionicu 0,400–0,475, δ = 1/16 i prefiks do u₀/16, kvadratni zapis daje, u jedinicama 10⁻¹², tlak 9821,93, sve ostale fizičke izvore zajedno 10181,37 i križni član −19999,90. Nakon zbrajanja ostaje 3,40. Uključivanjem projekcije ostaje 2,23, s vremenskom korekcijom također 2,23 na toj preciznosti. Na običnim čvorovima fizički ostatak iznosi 7,92 na 64³, 3,88 na 96³ i 2,68 na 160³. To je kvadrat zajedničkog rada. Nije dodatna energija. Sljedeći analitički cilj je ograničiti zajedno razliku normi i manjak suprotnog usmjerenja tlaka i ostalih sila kroz sve povratke.

## Provjere i granice zaključka

| Status | Opseg |
|---|---|
| PASS | Provjere potpisa datoteka, bilanci, Betchova, H′, ortogonalnosti tlaka i 114 racionalnih ograda na linearnom interpolantu. Ukupno 233 zapisa uključuju ponovljena očitanja na istom stanju. |
| FAIL | Na ovom panelu padaju tvrdnje da povrat B traži dobitak početno povoljnih, da traži pozitivan ukupni tlak ili da tlak koči svaki opaženi prijelaz naviše. Pada i strogo opadanje srednjeg Q po rekordima na 64³ i 96³. |
| REFINE | Kasna dinamika, reakcija na promjenu reza, prostorna kvadratura i točan trenutak rekorda. |
| OPEN | Univerzalna ograda Fy, dugotrajna kompenzacija tlaka i prohodnost do cijelog ℝ³. |

Na 160³ treći rekord dolazi u 0,61118100 uz dt = 0,005, 0,61135429 uz dt/2 i 0,61135380 uz dt/4 iz drugog rekorda dt/2. Zadnja je provjera samo nastavka. Najveća relativna pogreška energije po koraku u nastavku iznosi 28,06%, 0,0285% i 0,00135%. Monotono E samo ne otkriva prvi problem. Uvedena granica 1% služi ranom upozorenju. Porast E prekida nastavak. Na trećem rekordu 160³ dt/2 fizički Q′ je +6,86239, projicirani −0,21488. Uz dt/4 su +6,86266 i −0,21487. Rep P iznad 80% reza u barem jednoj osi čini 42,36%. Na četvrtom rekordu 96³ i 64³ uz dt/2 čini 68,86% i 77,60%. Na R4 pri 96³ projekcijski član −1436,97 × 10⁻⁶ veći je po iznosu od cijelog J. Na 160³ nismo prihvatili četvrti rekord. Nema prijenosa torusnih prosjeka u nenormirane konstante s ℝ³.

## Ponoviti iz korijena repozitorija

Za provjeru arhive dovoljni su Python, NumPy i SciPy. Za nativne testove i punu reprodukciju na Linuxu trebaju g++, OpenMP, FFTW3 double i threaded runtime. Verzije Python paketa navedene su u [requirements.txt](../../../../runtime/requirements.txt).

```bash
export OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE
ns=research/navier_stokes/teorija_polja/ns_research
python3 -B drnas.py --ns-research regeneration-audit --seconds 360 --out provjera
python3 -B "$ns/test_regeneration.py" -v
python3 -B drnas.py --ns-research regeneration --seconds 3600 --out pokusi
```

Nov direktorij stvara početne evolucije. Uz postojeći izlaz profila concentration isti korijen koristi provjereni prefiks. Ponovna naredba s istim izlazom nastavlja uz provjere izvora i polja. Na drugom procesoru FFTW može mijenjati zadnje bitove. Odvojite novi pokus od zamrznute arhive. Za puni rad planirajte nekoliko GB za stanja i barem 16 GB RAM. CLI vraća putanje do audita, izvještaja, čvorova i matrica. Samostalni postupak za [provjeru podataka](replays/0.46.0/README.md) ne upisuje dokaznu memoriju.
