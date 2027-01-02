# DRNAS CORE 0.45.0 · kritična troosna koncentracija

[Izvodi za svih 5 + 7 stranica](CONCENTRATION_PROOF.md) · [Podaci i upute](replays/0.45.0/) · [Interaktivni grafovi](replays/0.45.0/geometry.html) · [CSV](replays/0.45.0/geometry.csv) · [Neovisna provjera](concentration_audit.py)

**K5 koncentrira disipaciju, gubi dio povoljne geometrije pa je djelomično obnavlja.** Na 96³ ponderirani prosjek F pada s 14,11 % na 4,40 %. Većinu pada objašnjava potpisani determinantni faktor η₊². U kasnom prozoru η′ ponovno postaje pozitivan. Na 160³ najviše potpisanog kubnog momenta nosi ista označena okolina B. Rep i razlika punog i projiciranog odziva još su veliki.

| Status | Domet |
|---|---|
| PASS | Referentni integrali i kinetički tenzor na 96³, bilance, provjera ponovno pokrenutog RK4, algebarske redukcije i racionalne međe uz navedene analitičke premise |
| REFINE | Kasna prostorna konvergencija K5, konačna čestična kvadratura, rangiranje novih faza, točno vrijeme početka obnove |
| FAIL | Univerzalna tvrdnja da početni rast C prisiljava pad F ili dominantno tlačno kočenje. Analitički protupokus ima C′ > 0, C″ > 0, χ = 1, η > 0 i η′ > 0. |
| OPEN | Neovisna gornja ograda dugoročnog prosjeka Fy za proizvoljan hipotetski slom, optimalnost konstanti i globalna regularnost |

## CORE · prva dva stvarna udvostručenja

Polje K5 opt09 ima E₀ = 0,5, Z₀ = 4,89255963065 i ν = 10⁻⁴. Periodička kutija ima stranicu 2π. Sve brojke iz pokusa koriste prostorne prosjeke. Kontrole imaju isti početni spektar i istih 7168 izvornih čestica. Jedna neforsirana evolucija po paru mreže i koraka vodi sve tri komponente, uključujući položaje u međukoracima RK4. Intervali završavaju prvim dosegom 2Z₀ pa 4Z₀. Integriramo s dμ = 2νZ dt. Nema pretpostavke o E*.

### Referentni zapis 96³, Δt = 0,005

| Veličina | 0 do 0,253525397 | 0,253525397 do 0,500977347 |
|---|---:|---:|
| ∫ C dμ | 0,00101608075 | 0,00225057903 |
| ∫ FC dμ | 0,00014337491 | 0,00009897474 |
| Ponderirani F | 0,14110583 | 0,04397745 |
| Ponderirani η₊² | 0,17100517 | 0,05504621 |
| Ponderirani χ | 0,80416538 | 0,80015731 |
| Efektivni χ | 0,82515533 | 0,79891884 |
| Izgubljena E | 0,00036406182 | 0,00068082121 |

Ovdje su Simpsonovi integrali iz proširene prostorne kvadrature na sva 23 čvora. Koristimo težinu C dμ. Efektivni χ ima dodatnu težinu η₊². Zato je prosjek F točno produkt prosjeka η₊² i efektivnog χ. Za ta dva faktora primijenimo Δ(ab) = (a₁+a₂)Δb/2 + (b₁+b₂)Δa/2. Od −9,713 postotnih bodova promjeni η₊² pripada −9,416, a promjeni efektivnog χ −0,297. To je račun geometrijske težine u nejednakosti. Energetski saldo koristi samo dμ.

Na izvornoj mreži prosjek χₐ iz gradijenta iznosa raste s 0,34025 na 0,42279. Prosjek χₐη₊² istodobno pada s 0,05631 na 0,02320. Uzrok pada ukupne težine vidi se i u ovoj strožoj varijanti. Na drugom intervalu 3,02385137·10⁻⁷ umanjeno za preostali kvadrat 2,95453574·10⁻⁷ daje ν²(log 2 + 0,00000910). Ostatak mjeri vremensku integraciju čvorova. Ista se cijena računa jednom.

### Koji se izvori ponovno otvaraju

Na svim kontrolama projicirani η′ negativan je u t = 0,40 i pozitivan u 0,45. Predznak F′ u 0,40 već ovisi o mreži. Odvojeno prikazujemo devijatorske dijelove izvora η′ na 160³ uz osnovni korak.

| t | −dev S² | −dev Ω² | −dev Hₚ | η′ projekcija | χ′ projekcija | F′ projekcija |
|---|---:|---:|---:|---:|---:|---:|
| 0,400 | +33,6533 | −19,0461 | −14,7211 | −0,1120 | +0,6638 | −0,0066 |
| 0,450 | +38,2849 | −24,1646 | −13,9395 | +0,1813 | +0,9903 | +0,1151 |
| 0,475 | +40,7256 | −26,7324 | −13,5751 | +0,4146 | +1,1421 | +0,2219 |
| 4Z₀ | +43,0637 | −28,9938 | −13,3526 | +0,7040 | +1,2711 | +0,3747 |

Između 0,40 i 0,45 kočenje devijatorskim tlakom slabi za 0,782. Zbroj devijatorske deformacije i rotacije pogoršava se za 0,487. Slabljenje kočenja nadmašuje tu promjenu. Viskoznost i ostatak projekcije ostaju u ukupnoj stopi. Izotropni tlak u 0,45 zasebno daje +6,749 u η′. Tu vrijednost poništava zbroj izotropnih dijelova druga dva izvora. Cijeli Hessian korišten je prije rastava. Ovaj rezultat opisuje opaženi povrat u K5. Iz njega ne slijedi univerzalni predznak djelovanja tlaka.

Na 160³ između t = 0,40 i 0,475 procjena −3√6 T_B/I raste s 0,22191 na 0,22931. Globalni η raste s 0,22055 na 0,22883. Ostatak čestične kvadrature za zbroj svih zona mijenja se s −0,00376 na −0,00256. Na drugom udvostručenju prirasti integrala |S|² po zonama A/B/C iznose −0,01577, +9,27142 i +0,36862. Najveći relativni nesklad zonskog zbroja s globalnim Z je 0,90 %. Lokalno se |S|² razlikuje od |ω|²/2. Podaci podupiru dominantan doprinos okoline B. Ne dokazuju jedinstvenu uzročnu putanju A → B → A.

## Puni RHS, Galerkinova projekcija i energija

U drugom intervalu na 96³ integrali potpisanih kovarijanci iznose +0,38365813 za deformaciju, −0,15857960 za rotaciju, −0,03151153 za tlak i +0,00055191 za viskozni izvor. Difuzija daje −0,00218436. Zbroj je +0,19193455. Projicirani integral je +0,14276508, a krajnja razlika log C je +0,14276757. **Razmak 0,04916946** ostaje i pri trapeznoj provjeri (0,04942). Na istom krajnjem polju povećanje kvadraturne mreže sa 125³ na 160³ mijenja punu stopu za samo 0,0000046.

| Mreža | t kod 4Z₀ | C na proširenoj mreži | Puni (log C)′ | Projicirani (log C)′ | Rep P |
|---|---:|---:|---:|---:|---:|
| 64³ | 0,50948792 | 3,23106 | +0,78545 | −0,11715 | 34,92 % |
| 96³ | 0,50097735 | 3,47058 | +0,70285 | +0,11578 | 25,60 % |
| 128³ | 0,49887950 | 3,57896 | +0,71715 | +0,36999 | 17,94 % |
| 144³ | 0,49854736 | 3,60302 | +0,72713 | +0,45628 | 15,60 % |
| 160³ | 0,49832958 | 3,62141 | +0,73729 | +0,53246 | 13,13 % |

Tablica koristi osnovni korak. Rep je dio P iz modova s barem jednom komponentom iznad 80 % reza. I uz pad repa kasna amplituda ostaje **REFINE**. Na svakoj mreži usporedba s korakom 0,0025 provjerava oba dosega. Zahtjev za četvrtinom koraka pokreću promjena predznaka projicirane stope, odstupanje te stope veće od 0,001(1+|fino|) ili odstupanje u t, C, F, χ ili η veće od 0,0001(1+|fino|). Nijedna kontrola nije aktivirala dodatno prepolovljavanje. Na 160³ t kod 4Z₀ iznosi 0,49832932 s manjim korakom. To su pravila rasporeda dodatnog izračuna. Ne služe kao potvrda prostorne konvergencije.

Kinetički dio drugog PDF-a na 96³ daje svojstvene vrijednosti ΔKᵤ od −0,01987495, +0,00564019 i +0,01355394. P₆ ide s −35,29029 na +1046,95021. Krajnji Y′/6 iznosi +1039,848 fizički i +1042,360 projicirano. Izlazna kvadratura daje D_m/D_E = 0,837765. Neovisna rekonstrukcija 51 koraka iz prvoga rekorda daje D_m/D_vis = 0,83777129. Trag kvadratne korekcije je −1,102054·10⁻⁸. Najveća pogreška završnog Fourierova koeficijenta iznosi 2,20·10⁻¹⁷, a najveća razlika elemenata izravnog i obnovljenog ν∫A iznosi 1,02·10⁻¹⁶.

## GENESIS · što ostaje od hipoteze o iscrpljivanju

Na ℝ³ iz smjera gradijenata, Betchovljeva identiteta i optimizacije potpisanog kvadrata slijede x ≥ 1728 K*⁻¹², liminf prosjeka Fy ≥ Γ* i ∫ FC dμ ≥ Γ*ν² log 2 po udvostručenju. [Izvod](CONCENTRATION_PROOF.md) daje eksplicitni razmak

    Γ* = 54 K*⁻⁴ ≥ Γ₀ (10000/9831)^(2/3) > 524,82278113 > Γ₀.

Jedna cijena udvostručenja tako prelazi 363,77 ν². Zasebna procjena potpisanog kubnog momenta kompatibilnih Fourierovih trijada daje faktor √3/2. Za hipotetski slom jača nužna ograda za prosjek samog y prelazi 635,77752211 i x > 2820187. Broj 635,78 odnosi se na neponderirani y. [Racionalna provjera](concentration_certificate.py) provjerava polinome i krajeve intervala uz analitičke premise. Nijedna periodička brojka u gornjim tablicama nije uspoređena s tim konstantama.

Za svaki povrat η od ispod u do iznad v potrebna je cijena barem (arcsin v−arcsin u)/3 u integralu L. L mjeri promjenu S normaliziranu s I uz uklanjanje zajedničke promjene amplitude i translacije. [Izvod](CONCENTRATION_PROOF.md) daje dovoljni uvjet b + 6√(Γ₀ d) ≤ Γ₀ za dva integrala aktivnosti na istom beskonačnom podnizu. Opću ogradu tih integrala tek treba dokazati.

**Protupokus širokoj procjeni.** Na 96³ u drugom udvostručenju vrijedi A = 0,00011647, B = 0,00024794 i D = 0,00663904 u inačici s E(t)−E(b). Kvadraturna procjena gornje ograde preko L iznosi 0,239732, oko 2422 puta više od J = 0,000098975. Izgubljena je važna kompenzacija. Potpisana parcijalna integracija rekonstruira 0,000098954. Uzimanjem pozitivnog dijela tek poslije zbroja izvora dobivamo procjenu 0,00012336. Ni jedna diskretna kvadratura ne dokazuje gornju ogradu na kontinuiranoj putanji.

Na mreži koristimo 5×5 Gramovu matricu za S, tri prostorne derivacije i U. Za koeficijente translacije v, G₀ᵢ = ∫a S:∂ᵢS/I, diskretna derivacija η po ∂ᵢS iznosi −3ηG₀ᵢ jer se kubna determinanta integrira bez aliasinga. Stoga je stopa koju kontrolira L jednaka η′[U]+3ηΣvᵢG₀ᵢ. U članu B koriste se projicirane χ′ i (log C)′. Zasebni potpisani član u A+B jest integral 2(E−E(b)) C χη₊ puta razlika projiciranog η′ i upravo navedene stope. Na drugom intervalu iznosi −7,86·10⁻⁷. Tako je razlika pune i konačne evolucije uključena jednom.

## NEMESIS · dvije razine protupokusa

1. Na ℝ³, 24 pravilno zakrenuta paketa u jednom početnom polju prisiljavaju H da bude skalaran. Za odgovarajuće parametre χ = 1, C′ i C″ zasebno su pozitivni, a η > 0 raste. Početni relativni tlak u (log C)′ može biti proizvoljno malen. Izvod koristi zajednički tlak i njegov vremenski izvod. [Kontrola](replays/0.45.0/counter.json) integrira asimptotske koeficijente i provjerava grupnu sumu. Ona ne simulira slom niti daje eksplicitni optimalni polumjer paketa.
2. Na 32³ sedam polja do t = 0,30 čuva početni E, Z, ν i energiju svakoga Fourierova moda. Za svaki zajednički čvor uzet je pozitivni dio minimuma C/C₀, χ/χ₀, η/η₀ s istim izvornim nazivnicima. Trapezni vremenski prosjek raste s 0,650063 za opt09 na 0,660453 za pokus 3, amplituda faze 0,27, sjeme 45303. Rep P doseže 20,55 % u tom pokusu. To je kandidat za finiju provjeru. [Svih sedam povijesti](replays/0.45.0/nemesis.json) uključuje i slabije protivnike.

## Pokretanje

Iz korijena repozitorija, na Linuxu s Python 3.12, NumPy, SciPy, SymPy, g++, OpenMP i FFTW u dvostrukoj preciznosti pokrenite

```sh
export OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE
python3 -B drnas.py --ns-research concentration-audit --seconds 360 --out provjera
python3 -B drnas.py --ns-research concentration --seconds 3600 --out pokusi
```

Prva naredba provjerava objavljene arhive. Druga pokreće [cijelu kampanju](../../../../runtime/core/integration/fluid3d/concentration/campaign.py), zatim provjeru i grafove. Rezultati se čuvaju u `pokusi/ns-research/concentration`. Za nastavak nakon isteka vremena ponovite istu naredbu uz isti izlaz. Predvidite barem 16 GiB RAM-a i 18 GiB slobodnog diska. Trajanje ovisi o procesoru i može prijeći vrijeme jednog pokretanja. Za pokretanje novog pokusa nakon izmjene izvora odaberite nov izlazni direktorij.

Čuvamo 224 stanja u deset kontrola, svaki redovni čvor s razmakom 0,025 i oba prva dosega. Na 64³ i 96³ puni izvodi imaju istu kadencu, na većim mrežama po sedam čvorova uključujući oba dosega te 0,325, 0,40, 0,45 i 0,475. Ukupno je 134 punih izračuna na tim putanjama. Kontrolna kvadratura 160³ nad spektrom 96³ zasebna je od evolucije 160³. Vremenski korak nije razmak izlaznih čvorova. [Opis arhive](replays/0.45.0/README.md) razlikuje pune i reducirane podatke, izvode trzaja, repove i izvorna polja.

Polazište je d6b9cf79. Uključeni su noviji rezultati 35f00cc7, fba502ab, 8b5c1b1e i 8b0a2819. Stari certifikati i ¾D₃ ostaju netaknuti. **Globalna regularnost OPEN.**
