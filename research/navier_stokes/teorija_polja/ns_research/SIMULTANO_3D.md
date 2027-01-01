# Jedno 3D polje u CORE-u, GENESIS-u, NEMESIS-u i NHC-u

**DRNAS NS 1.1 · CORE 0.41.25 · DRNAS_FLUID3D_1**

Svaki profil javne kampanje prati istu trodimenzijsku brzinu kroz sve izlazne korake. Na svakom koraku dobivamo prostorne srednjake, tri glavna smjera, pomični vrh vrtložnosti i istu označenu česticu. Tako možemo utvrditi mijenja li se rastezanje zbog lokalne promjene polja, promjene poravnanja ili premještanja vrha. Te mogućnosti mogu nastupiti istodobno.

## Pokretanje

Iz korijena repozitorija uz [ovisnosti i uvjete izgradnje](README.md) pokrenite jedan od profila.

```sh
python3 drnas.py --ns-research quick --out pokus
python3 drnas.py --ns-research full --seconds 1800 --out pokus
python3 drnas.py --ns-research autonomous --seconds 1800 --out pokus
```

Prvi služi kratkoj provjeri. Drugi pokreće cijelu novu kampanju. Treći ponovno provjerava postojeću kampanju ako su izvor, konfiguracija i spremljeni rezultati sukladni. Inače pokreće novu. Ukupni rok obuhvaća izgradnju, sva mjerenja i provjeru. Na sporijem računalu može se povećati do 3600 sekundi. Prekid ili istek roka ne potvrđuje hipotezu.

U izlazu potražite **campaign**. U toj se mapi nalaze sljedeći zapisi.

| Zapis | Što se može provjeriti |
|---|---|
| `izvjestaj.html` | Potpisani rad po smjerovima, korekcije i provjera prijedloga na kasnijem dijelu putanje |
| `results.json → fluid3d.groups` | Koliko je veza ispitano, koje su odabrane, u kojem su trenutku promašile predznak i koje kontrole nedostaju |
| `results.json → reports.<putanja>.fluid3d` | Integral matrice izvora, promjena Q, disipacija, prostorno preklapanje, upozorenja i tročlana vremenska razlika |
| `<putanja>/physics_first.json → rows[i].joint` | Istodobni podaci iz jednog polja. Vrijeme je `rows[i].t`. Nijedna os nema vlastitu simulaciju. |
| `theory.json → response` i `interference_control` | Egzaktna eliminacija ukupnog rada i polinomski kontratest s neovisnim provjerivačem |
| `manifest.json` | Otisci izvora, izvršnih datoteka i sadržaja kampanje |

Ponovna provjera postojeće kampanje iz istog izdanja pokreće se s `python3 research/navier_stokes/teorija_polja/ns_research/engine/stroj.py verify PUTANJA_KAMPANJE`. Arhive prijašnjih izdanja zadržavaju svoj izvorni opseg. Podaci iz njih ne dobivaju novi status bez ponovnog izvođenja.

## CORE i fizikalne veličine

Neforsirana periodička Galerkinova jednadžba na kocki [0,2π)³ koristi srednjak po volumenu. A je gradijent brzine, S simetrični dio, ω vrtložnost, H Hessian tlaka, F = Sω. Svi su položaji u radijanima u periodičkoj kocki. Normalizacije su E = ⟨|u|²⟩/2, Z = ⟨|ω|²⟩/2, P = ⟨ω·F⟩ i Q = ⟨|F|²⟩. Simbol Q ovdje označava odziv, odvojeno od drugih funkcionala u starijim radovima.

| Polje unutar `joint` | Značenje |
|---|---|
| `cartesian` | Potpisane komponente E, Z, P, Q i rada u fiksnim koordinatama x, y, z |
| `principal` | Z, P, Q u rastućem poretku svojstvenih vrijednosti S, udio spojenih smjerova, rastežući dio Q i težina pozitivne srednje svojstvene vrijednosti |
| `principal.work` | Tri retka za smjerove i četiri stupca za izvore. Prva tri čine bliski doprinos s viskoznošću. |
| `gram` | Srednjaci svih 16 skalarnih produkata vektorskih izvora. Zbroj svih članova daje kvadrat rezultante. Izvandijagonalni članovi uključuju pojačavanje i poništavanje. |
| `overlap`, `mismatch` | Prostorni prosjek minimuma te apsolutne razlike dvaju lokalnih prosjeka proizvodnje ω·F i −4 det S u istim kuglama |
| `peak`, `material` | Položaj, brzina, A, ω, glavne vrijednosti S, p, ∇p, H, F, osno rastezanje, zakretanje, viskozni i projekcijski članovi |
| `geometry` | Matrice deformacije J, metrike C = JᵀJ, C′ i C″, rotacije W = Jᵀ(A−Aᵀ)J te pojedini doprinosi tlaka, difuzije i projekcije |
| `adjoint`, `principal.adjoint` | Projekcija na unatrag prenesenu završnu vrtložnost u zadnjem prozoru, kad je dostupan |

Dodatno ostaju izvorni CAPTURE profili energije, disipacije, razdiobe po pojasevima, aktivnog sata, BKM uzoraka, projekcije, izračuna na drugoj FFT putanji i upozorenja. Podaci o polju reduciraju se na mreži prije spremanja. Puni 3D nizovi na svim koracima ne pohranjuju se trajno. Mogu se rekonstruirati iz specifikacije i odgovarajuće verzije koda.

**Tlak i viskoznost.** Iz q = tr(A²) računamo kanonski tlak s nultim srednjakom. Izvori su lokalni trag qω/3, bliski kutni dio, miješani član −2ν Σ(∂ₖS)∂ₖω i udaljeni tlak. Podjela se izvodi na stvarnoj udaljenosti d = π/3, istoj na svim mrežama. Daleki dio je kuglasti prosjek beztragovnog Hessiana s množiteljem 3j₁(d|k|)/(d|k|). Periodični doprinos izvan lokalne kugle ostaje uključen. Promjenom d mijenja se raspodjela rada.

**Kontrola projekcije.** Uz ρ jednaku razlici između projekcije ubrzanja i punog ubrzanja, konačni sustav dodaje (sym ∇ρ)ω + S curl ρ u jednadžbu odziva. NHC uspoređuje neovisnu trenutačnu derivaciju Q/2 sa zbrojem rada izvora i te korekcije umanjenim za ν⟨|∇F|²⟩. Korekcija može biti velika čak i kad je ostatak numeričke bilance malen. Prostorna dijagnostika ima više od 5K čvorova po smjeru, gdje je K najveći zadržani indeks po koordinati. To pokriva prostorne srednjake polinomskih članova do petog stupnja. Gramova matrica, spektralni projektori, minimum i maksimum tretiraju se kao uzorkovana dijagnostika.

**Prijenos među smjerovima.** Svaki redak matrice rada mjeri projekciju izvora u trenutku mjerenja. Promjena spremnika pojedine osi uključuje i vremensku promjenu njezina projektora. Za razmak do 10⁻⁷ puta maksimum od 1 i najveće apsolutne svojstvene vrijednosti spajamo susjedne osi. Pripadne komponente prikazane su jednakim udjelima zajedničkog doprinosa. Fizičko značenje ima zbroj na tom potprostoru. Pri gotovo nultoj vrtložnosti neodređeni smjer dobiva null.

**Materijalna putanja.** Čestica počinje na prvom uzorkovanom vrhu i zadržava oznaku. Vrh se ponovno traži na svakom izlaznom koraku. Česticu i J integriramo RK4 korakom s Fourierovom interpolacijom u prostoru i linearnom interpolacijom brzine između susjednih vremena. Izvještavamo singularne vrijednosti i pogrešku |det J−1|. Izravni član simetričnog H poništava se u W′, a u C″ ulazi kao −2JᵀHJ. Ostaju ν∆A i ∇ρ. To ne isključuje posredni utjecaj tlaka na putanju. Vrijednosti s nastavkom RHS prikazuju punu jednadžbu prije projekcijske korekcije. Usporedba materijalnih prediktora zahtijeva jednak početni položaj.

## GENESIS i NEMESIS

GENESIS egzaktno eliminira međukorake bilance odziva. Odvojeno ispituje parove prvih vremenskih razlika iz [zadanog skupa](../../../../runtime/core/integration/fluid3d/genesis.py), na istom koraku i uz pomak od jednog koraka. Na prvih 60 % intervala odabire najviše tri najbolje rangirane veze po apsolutnoj korelaciji, uz očuvane predznake. Koeficijenti se zatim zamrzavaju.

NEMESIS provjerava kasnija vremena bez ponovnog prilagođavanja. Vremenska i prostorna kontrola moraju imati iste početne modove i usporediva vremena. Finiji uzorci preslikavaju se na izvorna vremena prije računanja razlika. Za oznaku REPLICATED_NUMERICAL_PATTERN potrebno je najmanje osam trening-parova i šest kontrolnih parova po putanji, obje kontrole, relativna L² pogreška do 0,25 i odsutnost značajnog promašaja predznaka ili upozorenja. Pragovi su radne postavke za izbor sljedećeg pokusa. Kratki pokusi mogu odbaciti prijedlog ili ga ostaviti otvorenim.

CONTRADICTED_ON_SAMPLE označava neuspjeh zamrznute brojčane procjene. UNRESOLVED uključuje nedostatne podatke, različite početne čestice i neriješenu rezoluciju. Odabir iz više parova, autokorelacija i zajednički članovi jednadžbi mogu proizvesti prividnu povezanost. Ni jedna oznaka ne potvrđuje novi fizikalni zakon, univerzalan predznak ili uzročnost.

## NHC i granice zaključivanja

NHC provjerava Poissonovu jednadžbu, Betchovljevu jednakost, momente, zbrojeve redaka i stupaca, Gramovu matricu, lokalne vektore i materijalne bilance. U zasebnom prolazu ponovno se konstruira cijela putanja te se uspoređuje svako polje zapisa. Ugrađeni polinomski provjerivač potvrđuje samo opseg zadanih algebarskih tvrdnji. Izbor suprotstavljenih vektora u kontratestu sam za sebe ne daje protuprimjer za Navier–Stokesove jednadžbe.

Test triju vremena uzima posljednjih devet intervala i omjer 8 prema 1. Pasivna adjungirana jednadžba računa se unatrag na istoj brzini s linearnom interpolacijom. Trokutasta težina raste od nule do jednog vremenskog koraka pa opada na nulu. Odvojeno su spremljeni projekcija, ostatak kvadrature i transporta te norma testa. Taj je prozor dijagnostički. Ne identificira stvarno udvostručenje ni analitički radijus na ℝ³. Za manje od deset čvorova vraća INSUFFICIENT_NODES. Upozorenja obuhvaćaju odstupanje volumena veće od 0,001, normalizirani ostatak bilance Q/2 veći od 0,001, normu testa iznad 1,001 ili apsolutni ostatak vremenskog testa veći od 0,001.

**Status ostaje RESEARCH_ONLY, globalna regularnost OPEN, bez upisa u dokaznu memoriju.** To vrijedi i za uredan replay. Ne troši se rezerva ¾D₃.

## Primjer provjere na drugom početnom polju

U lokalnom pokusu s 11 putanja iz punog profila pregledan je 751 vremenski čvor. Nakon pretraživanja 334 kombinacije prediktora, cilja, putanje i pomaka odabrano je 17 prijedloga. Pet je prošlo provjeru na kasnijim vremenima i finijim mrežama, pet je palo, a sedam je ostalo neriješeno. Na dvije putanje `stress_0` i `stress_0_space` ostala su upozorenja o razlučivosti i spektralnom repu.

Uzmimo `stress_1` s početnim poljem `mixed`, ν = 1/50, amplitudom 1 i T = 0,4. Neka je Q₁ prvi član `principal.Q` u smjeru najniže svojstvene vrijednosti S, a D viskozna disipacija enstrofije. Na prva 24 intervala osnovne putanje dobiveno je

    Δ(P−D) ≈ −2,354561 ΔQ₁ − 0,0071065.

Δ označava razliku između susjednih uzoraka pri razmaku 0,01. Za ponavljanje testa uzmite pune koeficijente prijedloga `compression_Q → net_Z` s pomakom 0 iz `fluid3d.groups`. Primijenite `nemesis.evaluate` na zadnjih 16 razlika tako da proslijedite cijeli niz čvorova i izvorni `split=24`. Za drugi redak prvo uzmite svaki drugi čvor. Za zaseban pokus promijenite samo `case` u `tg` na sve tri putanje, bez ponovnog učenja koeficijenata.

| Mreža i broj koraka | Relativna pogreška L² za mixed | Relativna pogreška L² za Taylor–Green |
|---|---:|---:|
| 24³, 40 | 4,00 % | 196,41 % |
| 24³, 80 | 4,00 % | 196,41 % |
| 32³, 40 | 3,82 % | 196,10 % |

Pri t = 0,25 na osnovnoj Taylor–Greenovoj putanji procjena daje −0,007150, a izmjerena razlika je +0,010983. Predznak se razilazi i na obje finije kontrole. Veza je lokalna hipoteza za jednu obitelj početnih polja. Ovaj dodatni pokus prijenosa odvojen je od automatskih provjera unutar iste obitelji.

### Prijenos između dvaju početnih polja

Dodatni alat [transfer_3d.py](transfer_3d.py) izvodi šest mjerenja i neovisno rekonstruira svako od njih. Pokrenite ga iz korijena repozitorija. Prva naredba treba novu mapu. Druga provjerava postojeću mapu i uspoređuje rezultate s datotekom `transfer.json`.

```sh
NS=research/navier_stokes/teorija_polja/ns_research
python3 "$NS/transfer_3d.py" --source mixed --target tg --out prijenos
python3 "$NS/transfer_3d.py" --source mixed --target tg --out prijenos --replay
```

Dostupna su polja `mixed`, `tg`, `random`, `beltrami` i `shear`. Izvorno i ciljno polje moraju se razlikovati. Prijedlozi se biraju na izvornom polju prije čitanja ciljnog polja. Kod usporedbe oba polja koriste iste mreže, viskoznost, amplitudu, trajanje i izlazna vremena. Upozorenja o razlučivosti i neusporedive početne oznake materijalne čestice ostaju zabilježeni.

U primjeru `mixed → tg` početne energije jednake su 0,5 unutar numeričke preciznosti. Početne enstrofije razlikuju se, približno 1,328 i 1,500. Tablica prikazuje promjenu P po glavnim smjerovima između 0,24 i 0,40 na mreži 24³ s 40 koraka. Vrijedi ΔP = ΔP₁ + ΔP₂ + ΔP₃. Za promjenu neto stope rasta enstrofije treba oduzeti i ΔD.

| Polje | ΔP₁ | ΔP₂ | ΔP₃ | Najveći potpisani prirast po intervalu |
|---|---:|---:|---:|---|
| mixed | +0,07886 | +0,02292 | −0,00346 | Prvi smjer u 16 od 16 intervala |
| tg | −0,02042 | +0,04415 | +0,17375 | Treći smjer u 16 od 16 intervala |

Na obje finije kontrole vodeći smjer isti je kao na osnovnoj mreži u svakom od 16 intervala. U polju `mixed` negativni doprinos P₁ postaje manje negativan. U polju `tg` raste pozitivni doprinos P₃. Ovi prostorni srednjaci uključuju promjene svojstvenih vrijednosti, poravnanja i intenziteta vrtložnosti. Ne izdvajaju njihov pojedinačni uzrok. Praktički jednaki prirasti bilježe se kao neriješeni uz apsolutnu toleranciju 10⁻¹⁰ i relativnu 10⁻⁸.

### Udio vrtložnosti i promjena deformacije

Za svaku os alat [moments_3d.py](moments_3d.py) odvaja promjenu težine m = 2Zᵢ od promjene ponderirane srednje svojstvene vrijednosti μ = Pᵢ/m i varijance σ² = Qᵢ/m − μ². Kod spojenih smjerova vrijedi ranije opisano zajedničko računanje momenata. Oznaka avg predstavlja aritmetički srednjak dvaju krajeva intervala. Na svakom intervalu provjeravaju se diskretni identiteti

    ΔPᵢ = avg(μ) Δm + avg(m) Δμ
    ΔQᵢ = avg(μ² + σ²) Δm + avg(m) Δ(μ²) + avg(m) Δσ².

Za postojeći zapis jedne putanje može se odabrati bilo koji prozor s izmjerenim krajnjim vremenima. Bez dodatnih opcija koristi se cijela putanja.

```sh
python3 "$NS/moments_3d.py" prijenos/source/base/physics_first.json --start 0.24 --end 0.40
python3 "$NS/moments_3d.py" prijenos/target/base_time/physics_first.json --start 0.24 --end 0.40 --stride 2
```

U prethodnom pokusu zbroj članova avg(μ) Δm čini **90,2–90,9 %** prirasta P₁ u polju `mixed` i **74,4–74,6 %** prirasta P₃ u polju `tg` na trima postavkama. U prvom slučaju težina na kompresijskoj osi opada. U drugom raste težina na rastežućoj osi. Ti su udjeli vezani uz odabrani prozor i način razlaganja. Težina ovisi i o iznosu i o smjeru vrtložnosti. Njezinu promjenu ne možemo pripisati samo poravnanju.

Alat prikazuje izvedene vrijednosti i otisak ulaznog zapisa. Potpunu provjeru izvora provodi zasebni replay kampanje ili pokusa prijenosa. Kad je m blizu nule na bilo kojem čvoru prozora, vraća se INSUFFICIENT_MASS za tu os.

### Ista čestica kroz tri faktora

Ista naredba u polju `material` zasebno prati česticu s početnom oznakom `particle_label`. Slijedi [simetrični rastav triju faktora](../sustavi_4_0/systems_adversarial/MATERIAL_THREE_FACTOR_MOMENT_SPLIT.md) za lokalne Pᵢ i Qᵢ. Faktori su m = |ω|², aᵢ = (ω·eᵢ)²/m i zᵢ = λᵢ za Pᵢ odnosno λᵢ² za Qᵢ. U svakom koraku član intenziteta iznosi Δm (avg(aᵢ) avg(zᵢ) + Δaᵢ Δzᵢ/12). Preostala dva člana dobivaju se cikličkom zamjenom faktora. Zbroj se provjerava po osi na svakom intervalu.

Ako bilo koji zabilježeni čvor u prozoru ima spojene osi ili neodređen smjer vrtložnosti, ostaju ukupne promjene P i Q uz oznaku CLUSTERED_SPECTRUM ili UNDEFINED_DIRECTION. Provjera obuhvaća i međučvorove preskočene s `--stride`. Ne isključuje susret svojstvenih vrijednosti između mjerenja. Rezultati opisuju jednu oznaku fluida. Za procjenu cijele zone trebali bi drugi podaci o česticama i prolasku kroz granicu zone.

U polju `mixed` na mreži 24³ od 0,24 do 0,40 prostorni P raste za oko 0,0983, dok se P odabrane čestice smanjuje za 1,3152. Zbrojeni doprinosi intenziteta, poravnanja i deformacije toj lokalnoj promjeni iznose približno +0,1204, −1,2546 i −0,1810. Prepolovljeni vremenski korak prati istu česticu i reproducira isti raspored predznaka. Mreža 32³ bira drukčiji početni položaj vrha, pa ta putanja ne potvrđuje rezultat za istu materijalnu oznaku. Na osnovnoj Taylor–Greenovoj putanji u ovom prozoru djeluje zaštita od spojenih osi.

**Prostorna kvadratura.** Dopunjena mreža s više od 5K točaka po osi obuhvaća srednjake polinomskih članova bilance odziva do petog stupnja za rez K. Gramova matrica može uključiti članove šestog stupnja. Ona, projekcije na svojstvene smjerove i ekstremi mjere se na mreži. Njihovu osjetljivost na prostornu rezoluciju treba provjeriti zasebno.

## Nastavak rada

Za novu obitelj uključite početni uvjet i u izvorni CAPTURE i u neovisnu rekonstrukciju u `engine/physics_first.py`. Isti promatrač radi pri svakom izlazu. Za istraživanje novih veza dopunite skup opažanja i prediktora, dodajte kontrolu protiv obratnog predznaka ili promijenjenog položaja te test ponovnog izvođenja. Jedna uspješna putanja ne određuje univerzalni smjer.

- [Odziv i udaljeni tlak na granama A i B](../sustavi_4_0/systems_adversarial/ALL_BRANCH_GAP_FREE_RESPONSE_LOG_RENEWAL.md)
- [Tri spektralna momenta](../sustavi_4_0/systems_adversarial/GAP_FREE_THREE_MOMENTS_AND_BRANCH_A_RENEWAL.md)
- [Materijalna metrika i rotacija](../sustavi_4_0/systems_adversarial/MATERIAL_METRIC_ROTATION_AND_PRESSURE_COMPATIBILITY.md)
- [Lokalne pobude i pomični vrh](../sustavi_4_0/systems_adversarial/LOCAL_THREE_AXIS_EXCITATION_AND_RESULTANT_REPORT.md)
