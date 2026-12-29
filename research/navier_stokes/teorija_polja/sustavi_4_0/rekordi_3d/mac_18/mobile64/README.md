# DRNAS Fluid 1.8.0 · što nosi cijenu između dvaju rekorda

[Nastavak s osnovnim korakom Δt](../mobile64_dt/README.md) uspoređuje oba mobilna pokusa pri istim pragovima i provjerava prijenose energije između modova.

**Mobilni pokus 64³, Smicanje 3D, Δt/2.** Za fiksni pojas M = {1 < |k| ≤ 8} dobiveno je J_M/A_R = **39,355083 %**. Referentni CPU iz [prethodnog pokusa](../README.md) dao je 39,355084 %. U ovom paru 86,48 % od J_M dolazi iz samo dva konjugirana para ±(1,1,0) i ±(1,−1,0). Iz samih normi brzina po modu u tri stvarne snimke slijedi donja ograda koja doseže 98,01 % izmjerenog J_M. Taj postotak opisuje cijenu već opaženog prolaska. Predviđanje budućnosti iz jedne snimke zaseban je problem.

![Prijenosi energije i udjeli u cijeni](prijelaz.png)

## Izvor i bilance

[Izvorni arhiv](../../../../../mobile_archives/DRNAS-1798567840679-64x3-1798567886865/README.md) iz commita 043169a sadrži 7 dijelova. Potvrđeni su njihove duljine i SHA-256, izvorna duljina 35 462 484 bajta, SHA-256 cijelog ZIP-a, CRC svih 65 zapisa i otisci sedam snimki. README iz ZIP-a jednak je onome iz potpisanog izdanja. U [measure.json](measure.json) je zapis o ulazu bez identifikatora uređaja.

Periodička kocka stranice 2π, ν = 0,004 u FP32, 377 prihvaćenih koraka, GPU Vulkan FP32 1.3, bez vanjske sile. Uzimamo punu enstrofiju Z = 2 enstrophy_mean i prostornu sredinu. Konačno Z(4)/Z₀ = 4,31695065. Pad energije 0,03558195877 i trapezni ν∫Z dt = 0,03558194701 razlikuju se za 1,18·10⁻⁸. Integracije koriste samo postojeću putanju. Nema dodatnog terećenja ¾D₃.

Za račun J koristimo stvarne prihvaćene snimke pri k = 0, 193 i 354. Trenutak prelaska može biti raniji od vremena snimke. Stupac F₁₂₀ odnosi se na konjugirani par ±(1,2,0). Pozitivan F znači primitak energije.

| Snimka | t | Z | Y = Z′ | Z″ | Q₄ | RMS ∂ₜp | F₁₂₀ |
|---|---:|---:|---:|---:|---:|---:|---:|
| 193 | 2,08022343 | 2,043621 | 0,951495 | 0,391282 | 0,511476 | 0,050036 | +0,036109 |
| 354 | 3,77274637 | 4,093117 | 1,376012 | 0,055689 | 0,704593 | 0,072865 | −0,037455 |
| 377 | 4,00000000 | 4,406655 | 1,380633 | −0,016194 | 0,773124 | 0,083831 | −0,040664 |

Ovdje je Q₄ pozitivan i raste, dok Z″ mijenja predznak između koraka 371 i 372, oko t = 3,95067. Y tada ostaje pozitivan. To izravno opovrgava pravilo da bi pozitivan Q₄ sam jamčio pozitivnu zakrivljenost. Razlika Z″ − Q₄ uključuje sve mješovite i viskozne članove. Nije mjera učinka samo tlaka. Rekonstruirani projekcijski tlak na dostupnim početnim, rekordnim i susjednim snimkama odstupa najviše 1,41·10⁻⁷ po ćeliji. Na lijevim snimkama spremljena je samo brzina.

## Koja je informacija potrebna za cijenu

Neka su A, X, B kompleksni trovektori brzine istog moda u tri uzastopne snimke. Trajanja su d i h, r = νλ_MAC. Definiramo

    α = sinh(rh)/sinh(r(d+h)),     β = sinh(rd)/sinh(r(d+h)),
    w = r[coth(rd)+coth(rh)].

U nultom modu uzimaju se limesi h/(d+h), d/(d+h), 1/d+1/h. Za C(a,b,T) = 2r ‖a−exp(−rT)b‖²/(1−exp(−2rT)) dovršenje kvadrata daje

    J_k = C(A,X,d) + C(X,B,h) − C(A,B,d+h)
        = w ‖X − αA − βB‖².

### Donja ograda samo iz modalnih amplituda

Za duljine l = (‖X‖, α‖A‖, β‖B‖) obrnuta nejednakost trokuta daje

    J_k ≥ w [max(0, 2 max(l) − Σ l)]².

Zbrajanje po modovima u M daje 0,3535234775 prema J_M = 0,3607032906. Ako tri popisa duljina prvo sažmemo na samo tri norme cijelog pojasa, svaka ponderirana s √w, ista nejednakost daje 0,1256944626 ili 34,85 % od J_M. Opažanje raspodjele među modovima ovdje je presudno. Obje ograde vrijede bez poznavanja faza, ali zahtijevaju i treću snimku.

### Egzaktno razdvajanje preostale razlike

Fiksiramo grupiranje p = X − αA, q = βB, c = p*·q. Tada

    J_k/w = (‖p‖−‖q‖)² + 2(‖p‖‖q‖−|c|) + 2(|c|−Re c).

Sva tri člana su nenegativna. U M prvi dio daje 0,353523478, neusklađenost kompleksnih smjerova 0,003965092, a relativna faza 0,003214720. Prvi dio može ovisiti o fazi između X i A. U ovom pokusu A u M gotovo nestaje pa je prvi dio blizu donje ograde samo iz duljina. Udjeli ovise o izabranom grupiranju i referentnom okviru. Ne radi se o tri nova izvora disipacije. U [memory.py](memory.py) svaka se suma neovisno uspoređuje s izravnom razlikom triju minimuma. Algebarski test mijenja fazu i polarizaciju uz iste duljine. To nisu zasebne 3DNS putanje.

| Pokus | J_M/A_R | Dva vodeća para kao udio u J_M | Donja ograda iz modalnih duljina kao udio u J_M |
|---|---:|---:|---:|
| GPU mobitela 64³, Δt/2 | 39,3551 % | 86,476 % | 98,009 % |
| CPU 32³ | 39,7300 % | 85,654 % | 97,669 % |
| CPU 64³ | 39,2961 % | 86,354 % | 97,986 % |
| CPU 64³, Δt/2 | 39,3551 % | 86,476 % | 98,009 % |
| CPU 96³ | 39,2947 % | 86,473 % | 98,011 % |

A_R = ∫‖N−2νLu‖² dt = 0,91653545 do drugog prihvaćenog dosega. Zajednički saldo nakon C, niskih viškova i J_M iznosi +0,20627753. Zasebni W na [4,8) je −0,00210469. Ne zbrajamo W i J_M. Za (2,8] dobiva se ρ = 5,06905 %, za (4,8] 1,05163 %. Na završetku para u M vrijedi J′ ≈ +0,207248 i ρ′ ≈ +0,110677. Riječ je o fiksnom pojasu i δ ≈ 112,12, izvan sporog režima. Nema primjene univerzalnog praga od 20 %.

## Koje se gibanje gubi i kada se vraća

Za svaki od dva vodeća para energija na prvoj snimci iznosi oko 0,0795734, a na drugoj samo 0,00053876. Omjer je 0,677 %. Energija koja više nije u paru mogla se prenijeti ili disipirati. Iz samog omjera ne može se odrediti njezino odredište. F₁₁₀ je na oba dosega negativan, −0,024250 i −0,008629, pa na završnoj snimci postaje pozitivan, +0,007493. Točke su neovisno izračunate iz stvarnih polja.

Na svakoj arhiviranoj vremenskoj točki ponovljena je puna dinamika u FP64 od početne brzine, uz izvorne korake SSPRK3. Izvorni solver i kôd za Android nisu korišteni. Nije bilo naknadnog podešavanja stanja prema snimkama. To provjerava evoluciju uz zadanu vremensku mrežu. Odabir samih koraka nije predmet testa.

- U ponovljenom računu F₁₁₀ mijenja predznak oko 1,85742 i 3,88843 te je na svim uzorcima između rekorda negativan. Ponovni primitak nakon drugog rekorda nije treći rekord. Mobitel nije zapisivao F₁₁₀ na svakom koraku. Vrijeme povratka između snimki dolazi iz ponovljenog računa.
- F₁₂₀ je na mobitelu praćen kroz svih 377 koraka. Obrat je između k = 282 i 283, linearno oko t = 3,04059747. Tangenta s lijeve strane daje 3,04060224. Neovisni račun daje 3,04059745. Slabi imaginarni dio prijenosa traži oprez s argumentom blizu nule. Promjena predznaka ne dokazuje glatku rotaciju faze za π.
- Između prihvaćenih rekorda ∫F₁₂₀ dt ≈ +0,006833. Taj par sam nosi 3,224 % od J_M. Velik opaženi obrat prijenosa nije dovoljan za prepoznavanje najvećeg doprinosa cijeni.

## Lokalan test prognoze prelaska

[forecast.py](forecast.py) koristi samo projiciranu lijevu brzinu, početni prag i fiksni horizont 0,01 u oba slučaja. Ovo je retrospektivna provjera na već odabranim lijevim snimkama. Izbor tih snimki zna da će slijediti prijelaz. Brojčani postupak za vremensku ogradu ne čita desno stanje ni njegov trenutak.

Neka je z(s) = Z(0) + Ys + Z″s²/2 od lokalnog početka. Iz [ograde ostatka](../LOKALNA_OGRADA.md) uzimamo E(s) tako da je |Z(s)−z(s)| ≤ E(s). Za v(s)=u+sf+s²g u formuli zamjenjujemo ‖Lv(s)‖ zbrojem ‖Lu‖+s‖Lf‖+s²‖Lg‖, a dva člana repa zbrojem njihovih apsolutnih vrijednosti. E je tada neopadajuća. Provjeravamo da z raste do 0,01. Dok z+E ostaje ispod cilja, prelazak je nemoguć. Prva nađena točka sa z−E iznad cilja daje gornju granicu vremena prvog lokalnog prelaska po neprekidnosti. Ne zahtijevamo monotonost točne putanje.

| Cilj iz zapisa | Vremenski raspon iz lijeve snimke | Neovisni RK4 | Linearno iz aplikacije |
|---|---|---:|---:|
| 2Z₀ | 2,07805537 do 2,07805626 | 2,07805583 | 2,07805205 |
| 4Z₀ | 3,76547843 do 3,76547860 | 3,76547851 | 3,76547833 |

Linearna interpolacija u oba je slučaja ranija. Čak i linearna interpolacija krajeva dobivenih istim FP64 RK4 daje 2,07805187 i 3,76547810. RK4 u oba slučaja na krajevima izračunanih raspona daje suprotne predznake odstupanja od cilja. Riječ je o kontinuiranom vremenu poludiskretne MAC jednadžbe krenuvši od projicirane snimke, s pragom iz aplikacije. Matematička ograda vrijedi u egzaktnoj aritmetici. Izračunate granice su procjene u FP64 bez certificiranog intervalskog zaokruživanja. Ne uključuju pogrešku putanje prije lijeve snimke ni pogrešku prema kontinuumu.

## Neovisnost, razlučivost i sljedeći pokus

- [verify_transit.json](verify_transit.json) sadrži provjere svih sedam snimki, četiri susjedna koraka, bilance i cijene. Pojedinačni koraci na objema stranama obaju rekorda odstupaju manje od 3,48·10⁻⁸ relativno u L².
- [replay.json](replay.json) i [curve.csv](curve.csv) prate ponovljeni račun od početka. Relativno odstupanje brzine u L² prema mobitelu iznosi 4,12·10⁻⁷ na prvoj, 7,71·10⁻⁷ na drugoj rekordnoj snimci i 8,52·10⁻⁷ na t = 4. Najveća razlika F₁₂₀ iznosi 9,12·10⁻⁹ ili manje.
- [match.json](match.json) uspoređuje mobitel s ranijim CPU FP32 pokusom 64³ uz Δt/2. Na k = 354 relativno odstupanje sve brzine u L² je 2,02·10⁻⁷, a tlaka 3,04·10⁻⁷. Na cijeloj mreži H² relativno odstupanje brzine je 2,07·10⁻⁵. Na zajedničkoj kocki |k_i| ≤ 31 iznosi 1,97·10⁻⁵. Prema 96³ uz osnovni korak razmak na toj kocki je 6,87 % na drugim prihvaćenim dosezima, pri različitim vremenima. To nije čisti test prostorne pogreške.
- Indikator h/η prelazi 2 na 123 uzorka. Na drugom je dosegu 2,208. Kriterij H² od 10⁻⁶ ostaje nezadovoljen. Rezultati ne dokazuju ni regularnost ni slom. Dva udvostručenja daju jedan tročlani račun. Zbrajanje istog rada na preklapajućim intervalima nije opravdano.

Sljedeći pokus je 64³ uz osnovni korak na istom telefonu radi vremenske kontrole, pa 96³ uz osnovni korak radi usporedbe na finijoj mreži. U oba slučaja treba sačuvati Puni ZIP do t = 4. U drugoj obitelji početnih polja trebalo bi provjeriti ostaje li tolika koncentracija u dva para ili proizlazi iz simetrije ovog smicanja.

## Reprodukcija

U repozitoriju iz ove mape pokreni `bash reproduce.sh`. Zahtijeva Python 3.11+, NumPy 2+ i Matplotlib. Izvorni ZIP obnavlja se u lokalnoj mapi run. Za dodatne CPU usporedbe navedi i odredište te mapu punih CPU ZIP-ova kao u `bash reproduce.sh run /putanja/do/mjerenja`. Dodatni arhivi pripadaju prethodnom paketu mjerenja 1.8.0. U [memory.json](memory.json) prvi unos je mobitel. Nenegativni članovi reda strojne pogreške mogu numerički biti vrlo malo negativni. Skripte izvršavaj bez opcije -O.
