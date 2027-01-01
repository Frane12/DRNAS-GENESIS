# Physics-First Discovery 2

**CORE 0.41.27 · DRNAS NS 1.3 · DRNAS_NS_DISCOVERY_2**

Za prognozu ostaje aktivan **R₀**. Kombinirana korekcija odabrana na početku izvornog polja poboljšala je dva od pet novih tipova polja. Na Beltramijevu polju podigla je relativnu pogrešku s 0,200 % na 62,934 %. Posebna korekcija iz prethodnog Z″ imala je manju pogrešku od R₀ u svih deset kratkih pokusa. Izbor nakon tih opažanja tražio bi novu, nedirnutu provjeru.

Ovo je istraživanje pune neforsirane 3DNS na periodičkim poljima, uz konačnu Fourierovu projekciju. Globalna regularnost svih podataka ostaje **OPEN**. ¾D₃ ostaje netaknuto.

## Reprodukcija

U korijenu repozitorija, Linux, Python 3.12, NumPy 2.3.5, SciPy 1.17.0 i SymPy 1.14.0. Svaki pokus piše u novu mapu. Za drugu i treću naredbu provjere koristite isti izvorni commit kao za mjerenje.

```sh
set -eu
ns=research/navier_stokes/teorija_polja/ns_research
mkdir pokus
python3 drnas.py --ns-research discovery --seconds 1800 --out pokus > pokus/run.json
campaign=$(python3 -c 'import json; print(json.load(open("pokus/run.json"))["campaign"])')
python3 "$ns/engine/stroj.py" audit-discovery "$campaign"
timeout 1200 python3 "$ns/benchmark_discovery.py" "$campaign" pokus/cartesian
python3 "$ns/discovery_registry.py" "$campaign" pokus/cartesian pokus/registry.json
python3 "$ns/engine/stroj.py" test
```

[CI](../../../../.github/workflows/drnas-ns-research.yml) sprema sirove rezultate i otisak commita. Profil `discovery` ima vlastiti rok za simulaciju i audit. U `campaign` su plan, zamrznuti model, Fourierove brzine na zadržanim modovima u NumPy arhivama, čvorovi u JSON-u, `results.json` i manifest. Svaki `result.json` pojedinog polja sadrži pogreške po mreži, pojaseve neodlučenosti, znakove i prvi promašaj. U nadređenoj mapi je `campaign-audit.json`. [Rezultati izdanja](replays/0.41.27/README.md) uključuju zasebnu usporedbu na izvornim koordinatama.

Profili `quick`, `autonomous` i `full` zadržavaju CAPTURE, konačne SAT upite i polinomske provjere. Formula za korekciju tamo predlaže polje na kojem se zamrznuti izrazi najviše razilaze. U punoj kampanji nakon para kontrola slijedi isti postupak za ν/2. Sedma putanja omogućuje još jedan pokušaj nakon upozorenja. Brzi profil ima samo jedan dodatni pokus. Takva kampanja sama ne može odobriti prijenos na sve obitelji.

## Izvod ubrzanja i provjera tlaka

Kutne zagrade su prostorni srednjaci. Neka su A = ∇u, Aᵢⱼ = ∂ⱼuᵢ, S = sym A, Ω = skew A, ω = curl u, F = Sω i Hₚ = ∇²p. Tlak zadovoljava −Δp = tr(A²). Za Galerkinov rez M i Lerayevu projekciju Π postavimo

    R = M Π(u × ω) + νΔu
    ρ = −(I−M)[−(u·∇)u − ∇p + νΔu]
    Z = ⟨|ω|²⟩/2,  P = ⟨ω·F⟩,  X = ⟨|∇ω|²⟩,  D = νX
    Z′ = P − D
    Z″ = 2⟨curl R · F⟩ + ⟨ω · sym(∇R)ω⟩ − 2ν⟨∇ω : ∇curl R⟩.

Ovo je [izravni račun](engine/physics_first.py) u čvoru. U postojećim redovima H = Z′/(2Z²) i Hτ = Z″/(2Z³) − 4H², pa je R₀ = Z(Hτ+4H²)/2. Za novi čvor uzima se izravno Z″/(2Z)².

Za [neovisni rastav](../../../../runtime/core/integration/fluid3d/core.py) materijalne su jednadžbe

    Dₜω = F + νΔω + curl ρ
    DₜS = −S² − Ω² − Hₚ + νΔS + sym ∇ρ.

Iz Ωω = 0 i nestlačivosti slijedi

    P′ = ⟨|F|² − ω·Hₚω⟩ + Cρ
         + ν[2⟨Δω·F⟩ + ⟨ω·ΔSω⟩]
    Cρ = 2⟨curl ρ · F⟩ + ⟨ω · sym(∇ρ)ω⟩.

Ključni komutator je Dₜ∂ᵢω = ∂ᵢDₜω − ∑ⱼ ∂ᵢuⱼ ∂ⱼω. U kontrakciji s ∂ᵢω preostaje simetrični dio gradijenta brzine. Integracija po dijelovima i ortogonalnost Δω i curl ρ daju

    Tᵢⱼ = ⟨Sᵢⱼ (∂ᵢω · ∂ⱼω)⟩
    X′ = −2⟨Δω·F⟩ − 2∑ᵢⱼ Tᵢⱼ − 2ν⟨|Δω|²⟩
    Z″ = ⟨|F|² − ω·Hₚω⟩ + Cρ
         + ν[4⟨Δω·F⟩ + ⟨ω·ΔSω⟩ + 2∑ᵢⱼ Tᵢⱼ]
         + 2ν²⟨|Δω|²⟩.

**Predznak transporta uz ν je pozitivan.** Sprema se svih devet članova. Na slučajnom polju sa sjemenom 17 na 12³ izostavljanje transporta mijenja Z″ za 0,085998 i 0,128997 pri ν = 0,08 i 0,12. Na jet, TG, mixed i slučajnom polju za obje ν najveća apsolutna pogreška punog rastava iznosi 1,42 × 10⁻¹⁴. Tlak se računa na proširenoj mreži s više od 5K čvorova po osi za rez K. Izotropni i devijatorski doprinosi zajedno daju −⟨ω·Hₚω⟩. Projekcijski ostatak ostaje zaseban.

Oznaka `nu_D` u podacima znači νX, jednako postojećem D. Miješani viskozni kanal −2ν∑ₖ(∂ₖS)∂ₖω ulazi u rad odziva F. Ne dodaje se ponovno u Z″. Čuvaju se sve tri svojstvene i kartezijske osi, njihov rad za četiri izvora i Gramova matrica s križnim članovima. Za r = |A| i λ = λmax(S) koristimo manjak oblika 2(λ−r/√6)²(λ+2r/√6) i manjak poravnanja (λ|ω|²−ω·Sω)/2. Njihovi srednjaci oduzeti od 2⟨r³⟩/(3√6) vraćaju P po Betchovljevu identitetu. Vrijednost na označenoj čestici prati se odvojeno od trenutnog maksimuma |ω|².

[Neovisni audit](engine/audit_discovery.py) rekonstruira advektivni RHS, svaki RK4 korak iz prethodne spremljene brzine i njegovu derivaciju R′ = −MΠ[(R·∇)u+(u·∇)R]+νΔR. Provjerava Z″ = ∑ |k|²(|R̂|² + Re ū̂·R̂′) i tenzor T. Na 471 čvoru kratkih putanja najveće odstupanje bilo je 2,84 × 10⁻¹⁴.

## Dva predznaka

[Egzaktne konvolucije](engine/exact.py) daju dvije racionalne provjere bez rezanja generiranih modova u početnom trenutku. Za f = (sin y, sin z, sin x − cos x sin y) početni tlak za f i −f jednak je po svakom Fourierovu koeficijentu.

| Polje | ν | Z′ | Z″ |
|---|---:|---:|---:|
| f | 0,08 | +0,05 | 0,7823 |
| f | 0,10 | 0 | 0,7575 |
| f | 0,12 | −0,05 | 0,7383 |
| −f | 0,10 | −0,50 | 1,2575 |

U numeričkim tablicama nula označava neodlučenost. Za svaku veličinu i isti trenutak uzima se raspon triju kontrola uz dodatak za zaokruživanje 64 εₘₐcₕ max(1,max|v|). Znak se navodi samo ako se sve kontrole slažu izvan tog pojasa. To je empirijska procjena. Za sljedeći čvor prognoza rasta je Z′ + h(2Z)²Ŷ. Za ubrzanje u krajnjem čvoru dodatno pretpostavljamo linearnu vremensku promjenu i koristimo (2Z)²(2Ŷ−R₀). Sam Y mjeri srednje ubrzanje tijekom koraka.

## Kako se bira korekcija

    Y = [Z′(t+h)−Z′(t)]/[h(2Z(t))²]
    δ = h√(2Z(t))
    K = (Y−R₀)/δ
    Ŷ = R₀ + δ K̂

[GENESIS i CORE](../../../../runtime/core/integration/fluid3d/discovery.py) koriste prvih 24 od 40 intervala polja f na 16³, ν = 0,1, h = 0,02. Rezovi su 12, 18 i 24. U oba uzastopna bloka izraz mora pobijediti nultu korekciju. Usporedba je u jedinicama Y. Kandidat i svi usporedni modeli zapisuju se prije izračuna prvog novog početnog polja. Nema ponovnog fitanja, promjene rangiranja ni učenja na testu.

Zasebna hipoteza iz Taylorova razvoja koristi samo lijevu povijest. Uz Aₙ = Z″(tₙ) i h₋ = tₙ−tₙ₋₁ dobiveno je K̂ = 0,4899613231 (Aₙ−Aₙ₋₁)/(h₋(2Zₙ)⁵ᐟ²). Na prvom čvoru tog podatka nema i dodaje se nula. To je jednokoračno mjerenje uz pristup stvarnom prethodnom stanju. Rezultati ga ne pretvaraju u prognozu cijele putanje.

[Plan](engine/configs/discovery.json) izdvaja cijele obitelji TG, mixed, Beltrami, višepojasnu i kosu. Uspoređuje se deset intervala h = 0,02 do T = 0,2. Osnova i finija mreža su 16³ i 24³, odnosno 16 × 24 × 16 i 22 × 36 × 22 u kosim koordinatama s frekvencijama √3, √2, √6. Kontrola dt/2 uzima svaki drugi čvor **prije** računanja Y. Osnovni horizont prognoze h zato ostaje isti. Sva standardna polja i dodatna jaka kosa kontrola imaju E₀ = 7/8.

| Polje i ν | R₀ % | Izabrani K % | K iz nagiba % |
|---|---:|---:|---:|
| TG 0,1 | 4,14075 | 9,78017 | 1,61791 |
| TG 0,05 | 2,03570 | 7,94622 | 0,82413 |
| mixed 0,1 | 5,44315 | 4,64979 | 2,68769 |
| Beltrami 0,1 | 0,20013 | 62,93375 | 0,06223 |
| višepojasno 0,1 | 1,88046 | 1,08321 | 0,65132 |
| ε = 0,002, ν = 10⁻⁵ | 0,000377 | 3,83242 | 0,000116 |
| ε = 0,15, ν = 10⁻⁵ | 0,02717 | 3,29822 | 0,00391 |
| ε = 0,002, ν = 0,005 | 0,18684 | 3,69012 | 0,05859 |
| ε = 0,15, ν = 0,005 | 0,22532 | 3,14024 | 0,06409 |
| ε = 0,15, ν = 10⁻⁵, E₀ = 7/8 | 0,03866 | 4,43500 | 0,00570 |

Tablica prikazuje 100 ‖Ŷ−Y‖₂/‖Y‖₂ na osnovnoj mreži. [NEMESIS](engine/discovery_panel.py) izdvaja protivnika s najvećim pouzdanim pogoršanjem. Za PASS najmanji dobitak na trima kontrolama mora biti veći od raspona dobitaka uz zaokruživanje, bez upozorenja, pogrešnog razriješenog predznaka Y i pogreške iznad 25 %. Obratni jasni gubitak ili kontradikcija na svim mrežama daje REFUTED. Ostalo ostaje UNKNOWN. Upozorenje repa zahtijeva REFINE. Za uporabu je potreban PASS svih obitelji za unaprijed izabranu korekciju.

## Ista materija do 2Z₀ i 4Z₀

[Slobodna prognoza](engine/repair_forecast.py) od početka samostalno integrira brzinu, položaje i J = ∂x/∂a. Prognozna mreža ima vlastiti RK4 i korak 0,04. Ispis cijele prognoze prethodi izračunu referentnih putanja. To je prognoza numeričkim solverom bez mjerenja usred putanje. Primjenjivost naučene korekcije K na višekoračnu evoluciju ostaje otvorena.

Na 8 × 12 × 8 oznaka u početnoj ćeliji uzimamo glatku težinu W = sigmoid(2,5(Pₗₒₖ/rms(Pₗₒₖ) − 0,75)), gdje je Pₗₒₖ = ω·Sω. Fiksiramo W₀ i zasebno pratimo trenutačni W. Po [materijalnom izvodu](../sustavi_4_0/systems_adversarial/MATERIAL_ALIGNMENT_REPAIR_PRESSURE_EFFORT.md) uzimamo τ = 0,15, m = |ω|², f = τ log tr exp(S/τ), B = mf, σ = exp(S/τ)/tr exp(S/τ). Za doprinos G u DₜA i vrtložnost g pridruženu antisimetričnom dijelu G, potpisana obnova kapaciteta je

    D(Pₗₒₖ−B)[G] = 2g·(F−fω) + (ω⊗ω−mσ):sym G.

Zasebno integriramo G = −A², −dev Hₚ, −tr(Hₚ)I/3, νΔA i ∇ρ. Izravni izotropni prinos ovdje iščezava jer tr σ = 1. Izotropni tlak ostaje u ubrzanju enstrofije. Koristimo trapez na izvornom vremenskom koraku svake mreže. Za svaki pogodak uspoređujemo integrale od nule u istom fizičkom času osnovne reference. Svaka putanja čuva i vlastiti prvi doseg na zajedničkom satu od 0,04. Nedosegnuti rekord ostaje UNKNOWN.

Promjena ⟨W₀ det J⟩ mjeri numeričko odstupanje od očuvanja materijalnog volumena. Promjena ⟨W⟩ jednaka je prirastu težine regrutiranih čestica umanjenom za izgubljene. Razlika obnove pomičnog i fiksnog skupa jednaka je ⟨(W₀−W)(B−Pₗₒₖ)⟩ na kraju. Audit provjerava obje bilance i zasebno zbraja spremljene stope. Ostatak integracije u `closure` ostaje vidljiv. Audit dugog horizonta koristi spremljenu čestičnu kvadraturu. Ne izvodi drugi neovisni solver za sve čestice.

| ε i ν | prvi 2Z₀ | prvi 4Z₀ | geometrija do 4Z₀, prognoza / osnova | tlak, prognoza / osnova |
|---|---:|---:|---:|---:|
| 0,002 i 10⁻⁵ | 1,32 | 2,24 | −5,00358 / −5,00079 | +0,00477 / +0,00525 |
| 0,15 i 10⁻⁵ | 1,28 | 2,12 | −8,24174 / −8,28461 | +0,57592 / +0,57696 |
| 0,002 i 0,005 | 1,40 | 3,00 | −7,92074 / −7,92105 | +0,02241 / +0,02413 |

U sva tri primjera znak promjene materijalnog volumena je neodlučen. Promjena težine zbog regrutiranja mjerljiva je i pri približno konstantnom materijalnom volumenu. Opći prag za rep u solveru je 5 % enstrofije u vanjskih 20 % reza po bilo kojoj osi. [Registar](discovery_registry.py) dodatno primjenjuje oprezniji prag od 1 % iz izvornog kosog panela. **Jaki slučaj dugog horizonta zahtijeva REFINE** jer najveći rep na prognoznoj mreži doseže 4,75 %. Prva grublja mjerenja koja su prešla 5 % čuvaju se odvojeno.

## Granice dokaznog statusa

[Kanonski registar](../sustavi_4_0/systems_adversarial/CANONICAL_CLASS_SUBCLASS_REGISTRY.md) odvaja konačno opažanje, egzaktni početni primjer i prethodne analitičke klase. Dodavanje numeričke putanje ne može dati dokaz na ℝ³. Za stare klase registar provjerava povezanost s točno određenim analitičkim izvodima za cijeli kontinuum frekvencija, uključujući izlaze izvan ulaznih prstenova i okolicu nule. Ponovno poziva raniji racionalni auditor nad nepromijenjenim zadacima i certifikatima. Otisak izvoda veže izvor, dok provjera analitičkih premisa ostaje matematički posao. Nepoznat izvor ili izmjena dokaza prekida provjeru. Discovery 2 nema takav izvod za univerzalni prijenos. Njegov status na ℝ³ ostaje UNKNOWN.

## Izravna usporedba s izvornim panelom 0.41.26

[Izvorni pokus](../sustavi_4_0/systems_adversarial/CORE_04126_PHYSICS_FIRST_DISCOVERY_UPGRADE.md) upotrebljava cjelobrojne faze X = x+y+z, Y = x−y, Z = x+y−2z u kartezijskim koordinatama. Fizičko polje je isto kao u rotiranoj bazi. Konačni rez u indeksima Fourierove mreže razlikuje se pri promjeni baze. [Nova provjera](benchmark_discovery.py) čita izvorne početne modove iz arhive, ponovno integrira advektivnim RK4 i uspoređuje svako Z, P, D i R₀ s arhivom. Najveće apsolutno odstupanje bilo je 1,78 × 10⁻¹⁵. Sve tri putanje koriste istu zamrznutu formulu iz f. Na slabom polju sada mjerimo cijelu putanju. U 0.41.26 dio te putanje služio je za učenje.

Za T = 1,4 i h = 0,025 svaka ćelija sadrži pogreške u postocima redom na 24³, 24³ uz dt/2 i 32³ uz dt/2. Na obje kontrole zadržano je istih 56 intervala prognoze.

| ε i ν | R₀ | K iz prethodnog Z″ | Izabrani K | Ocjena izabranog K |
|---|---:|---:|---:|---|
| 0,002 i 10⁻⁵ | 0,000909 / 0,000907 / 0,000823 | 0,000106 / 0,000105 / 0,000098 | 10,3008 / 10,3008 / 10,3008 | REFUTED |
| 0,15 i 10⁻⁵ | 0,09815 / 0,09816 / 0,13773 | 0,01051 / 0,01051 / 0,01140 | 9,4763 / 9,4763 / 9,4930 | REFINE |
| 0,15 i 0,005 | 0,43383 / 0,43383 / 0,41813 | 0,05686 / 0,05686 / 0,05650 | 9,6446 / 9,6446 / 9,6509 | REFINE |

Izvorne vrijednosti 2,47 % i 8,46 % na TG-u odnose se na drukčiji izbor ulaza i koeficijenata. Ovdje je izmjereni R₀ usporediv s izvornim. Nova korekcija iz nagiba smanjuje pogrešku, ali oba jača kartezijska testa ostaju iznad praga upozorenja čak i na 32³. Iduća neovisna provjera treba nov skup cijelih obitelji uz unaprijed izabran model i prostorno razriješene repove.
