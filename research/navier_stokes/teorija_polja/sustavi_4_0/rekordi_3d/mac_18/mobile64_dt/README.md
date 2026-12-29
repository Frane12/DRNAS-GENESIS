# DRNAS Fluid 1.8.0 · što prenose dva vodeća para između rekorda

**Smicanje 3D, dva mobilna zapisa 64³.** Između procijenjenih prijelaza 2Z₀ i 4Z₀ parovima ±(1,1,0) i ±(1,−1,0) ostane **0,758 %** njihove početne energije na tom intervalu. Dvije skupine interakcija objašnjavaju **94,47 % neto pada**. Iste dvije skupine daju uvjetnu donju ogradu od **82,23 % izmjerene cijene J u pojasu (1,8]**. Za posljednji zaključak treba kontrolirati predznak ili gornju granicu preostalog doprinosa. Ispod je i protuprimjer za univerzalan predznak.

![Energija dvaju parova i raspodjela njezina pada](prijenosi.png)

## Usporedba na jednakim pragovima

[Osnovni korak Δt](https://github.com/Frane12/DRNAS-GENESIS/releases/download/zadotsona/DRNAS-1798571103928-64x3-1798571120199.zip) i [prethodni Δt/2](../mobile64/README.md) imaju bitovno jednake početne brzine. Periodička kocka 2π, ν = 0,004 u FP32, GPU Vulkan, puna prostorna sredina Z = ⟨u,Lu⟩, L = −Δ na MAC mreži. Račun koristi puni 3DNS, nelinearni transport, projekciju tlaka i viskoznost. Bez vanjske sile i bez dodatnog terećenja ¾D₃.

Za M = {1 < |k| ≤ 8} mjerimo J_M kao dodatnu minimalnu kvadratnu cijenu prolaska kroz srednju snimku. Nazivnik A_R je integral ‖N(u)−2νLu‖² od početka do drugog rekorda po cijelom polju. N je projicirani nelinearni član. ρ = J_M/A_R. Energija E_G obuhvaća četiri moda dvaju konjugiranih parova G iz naslova.

| Mjerenje | Δt | Δt/2 |
|---|---:|---:|
| Broj koraka do t = 4 | 189 | 377 |
| Z(4)/Z₀ | 4,31694569 | 4,31695065 |
| Prva prihvaćena snimka preko 2Z₀ | k = 97, t = 2,09110050 | k = 193, t = 2,08022343 |
| Prva prihvaćena snimka preko 4Z₀ | k = 177, t = 3,77309325 | k = 354, t = 3,77274637 |
| ρ na tim snimkama | 39,296122 % | 39,355083 % |
| Procijenjeni trenutak m za 2Z₀ | 2,07805608 | 2,07805583 |
| Procijenjeni trenutak t za 4Z₀ | 3,76548097 | 3,76547851 |
| ρ na procijenjenim prijelazima | **39,286363 %** | **39,286410 %** |
| J_G / J_M na prijelazima | 86,550109 % | 86,550132 % |
| E_G(t) / E_G(m) na prijelazima | 0,757988 % | 0,758013 % |

Razlika ρ smanjuje se s 0,05896 na 0,0000469 postotnih bodova, oko 1 257 puta uz trapeznu integraciju. Simpsonova integracija A_R daje 39,286480 % i 39,286439 %. Tada sitna preostala razlika mijenja predznak. Iz nje ne zaključujemo koji korak daje veću stvarnu cijenu. U [align.json](align.json) su sve tri rekonstrukcije te nezavisna provjera drugom formulom cijene.

### Zašto je važno vrijeme srednje snimke

Za svaki mod pišemo r = νλ_MAC, p = exp(−rT), c = 2r/(1−p²). Za krajnje vektore a,b cijena je C(a,b,T) = c‖a−pb‖². Optimalni reziduali na lijevom i desnom kraju su l = −c(a−pb) i q = p l. Uzmimo R = u′−νLu. Deriviranje C uz gibanje lijevog kraja daje ‖R−l‖²−‖R‖², a uz gibanje desnog ‖R‖²−‖R−q‖². To slijedi uvrštavanjem u′ = R+νLu i p′(T) = −rp. Za J = C(0,m)+C(m,t)−C(0,t), nakon zbrajanja u M, dobivamo

    J_m = ‖R_m − l(m,t)‖² − ‖R_m − q(0,m)‖²
    J_t = ‖R_t − q(0,t)‖² − ‖R_t − q(m,t)‖²
    ρ_m = J_m / A_R
    ρ_t = (J_t − ρ ‖R_t‖²_svi modovi) / A_R.

Prva dva retka koriste projekciju na M. Derivacije vrijede za kontinuirano vrijeme poludiskretne jednadžbe, fiksni pojas i istu putanju. Središnje razlike duž pune tangente u dovršenom kvadratu daju iste derivacije J unutar 5·10⁻⁹.

Na prihvaćenim snimkama Δm = +0,01087707 i Δt_kraj = +0,00034687. Srednje vrijednosti derivacija dviju serija daju linearne doprinose −0,000627439 i +0,000038581 prema izmjerenom Δρ = −0,000589614. Ostatak je −7,56·10⁻⁷. To je dijagnostika razlike dviju numeričkih putanja. Dominira kašnjenje prve snimke. Podudarnost nakon neovisne rekonstrukcije prijelaza provjerava to objašnjenje.

### Lokalna prognoza i pogreška

[Izvorni horizont 0,01](forecast_original.json) zatvara prvi prijelaz. Drugi ostaje neodlučen jer do njega treba oko 0,012457. Nakon tog opažanja produljili smo horizont na 0,02 u [seriji Δt](forecast_02.json) i [seriji Δt/2](half_forecast_02.json). To je naknadni test na već odabranim lijevim snimkama. Sama [ograda ostatka](../LOKALNA_OGRADA.md) koristi samo projiciranu lijevu brzinu, prag i horizont.

| Osnovni korak | Raspon iz kvadratne prognoze i ograde | RK4 iz lijeve snimke |
|---|---|---:|
| 2Z₀ | 2,078055604 do 2,078056526 | 2,078056078 |
| 4Z₀ | 3,765473358 do 3,765488475 | 3,765480972 |

Za prikaz su krajevi zaokruženi. Pri oba kraja svakog raspona provjereni su suprotni predznaci pomoću RK4. Hermiteova interpolacija brzine s obje strane uz pune tangente daje vremena unutar 6·10⁻⁸ od RK4 u dvije mobilne serije. Za A_R koristimo zapis R² do posljednjeg lijevog stanja i iznova računamo zadnji dio intervala. Ograda se odnosi na lokalnu MAC jednadžbu. Račun FP64 nema certificirano vanjsko zaokruživanje, kontrolu prethodne globalne pogreške ni ogradu prema kontinuumu.

## Odakle dolazi neto pad energije

Za parove G koristimo po jedan kompleksni predstavnik s pozitivnim kₓ. Tada E_G = Σ‖u_k‖². Označimo njihove vektore na prijelazima s X i B. Samo viskozno nasljeđe H = exp(−r(t−m))X imalo bi 97,338 % energije X. Dodatak B−H ima normu 0,914695‖H‖ i kosinus s H od −0,999721 u realnom skalarnom produktu. U osnovnom pokusu energija se rastavlja na 0,155018 + 0,129698 − 0,283509 ≈ 0,001207. Mješoviti član opisuje gotovo potpuno poništavanje. Za raspodjelu rada treba pratiti cijeli interval.

[donors.py](donors.py) prvo ponavlja razmak između stvarnih snimki od 97 do 177 te od 193 do 354. Za izlaz k eksplicitno se zbrajaju uređeni parovi p+q=k s barem jednim ulazom |p| ili |q| ≤ 4. Ostalo se dobiva iz pune nelinearnosti. Tri izravne fizičke provjere po putanji testiraju niske, visoke i jedinične ulaze. Za korak τ, a = 1−rτ, G_τ = 1/3+a/2+a³/6, SSPRK3 daje egzaktno u aritmetici bez zaokruživanja

    u_novi = G_τ u_stari + τ(a²N₀ + aN₁ + 4N₂)/6.

Zbroj akumuliranih doprinosa i viskoznog dijela reproducira završne koeficijente unutar 4·10⁻¹⁶. Za k=(1,1,0) među niskim ulazima vode (0,−1,0)+(1,2,0) i (0,1,0)+(1,0,0). Zrcalni izlaz ima obrnute znakove y. U [donors.json](donors.json) i [half_donors.json](half_donors.json) prikazane su projekcije na viskozno nasljeđe.

[transfer.py](transfer.py) zatim ponavlja **interval između procijenjenih prijelaza** uz unutarnje čvorove iz mobitela. Polazi od prvog rekonstruiranog stanja. Završno stanje služi samo usporedbi. Na svakoj međufazi u fizičkom prostoru izdvajamo tokove obiju skupina. Samo promatrani ulazi imaju k_z = 0, a pri evoluciji koristimo sva tri smjera i sve modove. Pritisak ostaje u punoj dinamici. U radu s bezdivergentnim izlazom gradijent je ortogonalan. To provjeravamo i punom 3D projekcijom.

| Doprinos promjeni E_G | Rad uz Δt | Udio u padu uz Δt | Udio uz Δt/2 |
|---|---:|---:|---:|
| (0,∓1,0) i (1,±2,0) | −0,12085888 | 76,46891 % | 76,46894 % |
| (0,±1,0) i (1,0,0) | −0,02844697 | 17,99875 % | 17,99876 % |
| Preostala nelinearnost | −0,00676163 | 4,27817 % | 4,27817 % |
| Izravna viskozna disipacija u G | −0,00198214 | 1,25413 % | 1,25413 % |

Integriran je rad 2 Re⟨u_k,N_k⟩ i viskozni član −2r‖u_k‖² težinama (1,1,4)/6 po međufazama. Ostatak diskretne energetske bilance iznosi −7,60·10⁻⁸ i −9,57·10⁻⁹. To su udjeli u neto padu energije G, različiti od projekcija amplituda i udjela u J. [Osnovni račun](transfer.json) i [polovični korak](half_transfer.json) daju i rad na sva tri člana svake skupine.

**Kamo odlazi energija.** U prvoj skupini G predaje 0,12085888. Parovi s (1,±2,0) primaju 0,12067498, a ±(0,1,0) prima 0,00018390. U drugoj skupini G predaje 0,02844697, ±(1,0,0) prima 0,02750075, a ±(0,1,0) prima 0,00094623. Najveći ostatak pojedinačne razmjene je ispod 5·10⁻¹⁷. Ukupna energija parova s (1,±2,0) istodobno raste samo za **0,00830067**. Ostatak njihove bilance, uključujući sve druge razmjene, viskoznost i diskretnu pogrešku, iznosi −0,11237432. Iz samih krajnjih energija ne vidi se koliko je energije prošlo tim putem.

## Uvjetna ograda iz dviju interakcija

U G svi modovi imaju isti r. Vektori A, X, B predstavljaju dva odabrana predstavnika na početku te na prvom i drugom prijelazu. Uz d = m, h = t−m stavimo

    α = sinh(rh)/sinh(r(d+h)),   β = sinh(rd)/sinh(r(d+h)),
    w = r[coth(rd)+coth(rh)].

Iz [dovršenja kvadrata](../mobile64/README.md) vrijedi J_G = 2w‖X−αA−βB‖². Neka je g = ΠG_τ za SSPRK3, odnosno exp(−rh) za kontinuiranu dinamiku u vremenu. Pišimo B = gX + D₁ + D₂ + D_ost + e. Vektori D su akumulirani doprinosi nelinearnosti uz viskozno prigušenje do kraja. Za procjenu iz numeričkog računa e je razlika završnog lokalnog RK4 stanja i završetka ponovljene putanje. Kad X ≠ 0, neka vrijedi

    Re⟨X, D₁+D₂+D_ost+e⟩ / (g‖X‖²) ≤ s.

Projiciranjem na X/‖X‖ i primjenom Cauchyjeve nejednakosti na A slijedi

    J_M ≥ J_G ≥ 2w [ (1−βg(1+s)) ‖X‖ − α‖A‖ ]₊².

Za X = 0 uzimamo trivijalnu ogradu nulom. Za fiksni s i poznata vremena ovo je algebarska implikacija. Uz Δt izmjerene projekcije D₁ i D₂ u navedenoj normalizaciji iznose −0,617724 i −0,252566, a preostala projekcija −0,044151. Gornju granicu doprinosa e računamo iz odstupanja cijelog polja u L² i Parsevalove jednakosti. Dobivamo 2,10·10⁻⁷ i 5,51·10⁻⁷. To mjeri razliku numeričkih završnih stanja.

| Informacija za s uz Δt, uz dodatak za e | Donja ograda | Udio u J_G | Udio u J_M |
|---|---:|---:|---:|
| Samo nepozitivnost zbroja D | 0,070995 | 22,83 % | 19,76 % |
| D₁ i nepozitivnost ostatka | 0,214496 | 68,97 % | 59,70 % |
| D₁, D₂ i nepozitivnost ostatka | **0,295453** | **95,01 %** | **82,23 %** |
| Sve tri projekcije | 0,310933 | 99,98 % | 86,54 % |

[Račun ograde](floor.py) uspoređuje svaku vrijednost s izravnim J_G = 0,310981 iz snimki. [Rezultati](floor.json) daju 82,22860 % i 82,22859 % za treći redak. Ograda povezuje putanju s cijenom, uz naknadno izmjerene projekcije i utvrđen predznak ostatka. Za prognozu bi trebalo unaprijed ograničiti i doprinose i trajanje do prijelaza. Ista cijena ne smije se ponovno zaračunati kroz rad ovih interakcija.

### Protuprimjer za opći predznak

Na periodičkoj kocki uzmimo glatka bezdivergentna početna polja u i −u za neforsirani 3DNS, gdje je

    u(x,y,z) = (cos(3y), sin(3z), sin(x−2y)+cos(x+y)).

Obje odabrane interakcije na početku nestaju jer nema moda (0,±1,0). U komponenti z član −cos(3y)cos(x−2y) daje za G rad −1/4 po prostornoj sredini. Ostali članovi s nenultim k_z ne doprinose toj projekciji. Za suprotno polje −u rad mijenja predznak jer je N kvadratičan. Na MAC mreži dobivamo ∓sin(Δx)/(4Δx), što [izravni test](sign_test.py) potvrđuje na [32³ i 64³](sign_test.json). Kontinuitet prenosi predznak na dovoljno kratke intervale. To opovrgava opću tvrdnju za proizvoljno početno stanje. Ovaj primjer ne zahtijeva dva udvostručenja i ne rješava predznak pod tim dodatnim uvjetom.

## Povratna veza i ograničenja mjerenja

- [Očitanja](measure.json) pri k = 97, 177 i 189 daju redom Q₄ = 0,511844, 0,704683, 0,773121 te Z″ = 0,390132, 0,055586, −0,016191. RMS ∂ₜp raste od 0,050055 preko 0,072879 do 0,083831. Pri t = 4 još vrijedi Z′ = 1,380632 > 0. Pozitivan Q₄ sam ne jamči pozitivan Z″.
- Prijenos F₁₂₀ mijenja predznak oko 3,040593 uz Δt i oko 3,040597 uz Δt/2. F₁₁₀ u [ponovljenoj putanji](curve.csv) ostaje negativan na uzorcima među rekordima te se vraća u plus oko 3,88845. Taj trenutak za F₁₁₀ dolazi iz ponovljenog računa. Mobitel potvrđuje znakove u spremljenim poljima.
- [Neovisna provjera](verify_transit.json) obuhvaća sedam snimki i četiri susjedna koraka s relativnim razlikama u L² ispod 3,54·10⁻⁸. Rekonstruirani tlak u dostupnim snimkama odstupa najviše 1,41·10⁻⁷ po ćeliji. [Ponovljeni račun od početka](replay.json) koristi samo početnu brzinu i zabilježene korake, bez prilagođavanja stanja. Završno relativno odstupanje u L² iznosi 2,00·10⁻⁷. Maksimalna apsolutna razlika F₁₂₀ je 7,56·10⁻⁹. Pad energije cijelog fluida 0,035582204 i trapezni ν∫Z razlikuju se za 1,09·10⁻⁷.
- U [usporedbi s CPU 64³](match.json) na k = 177 relativna razlika brzine u L² iznosi 1,59·10⁻⁷, tlaka 2,84·10⁻⁷ i brzine u H² 1,61·10⁻⁵. Između dvaju koraka na telefonu razlika na zajedničkoj kocki |k_i| ≤ 31 pri drugom rekordu pada s 4,22·10⁻⁴ na 3,67·10⁻⁵ u H² nakon usklađivanja po pragovima. Kriterij 10⁻⁶ ostaje nezadovoljen.
- [Raniji CPU 96³](grid.json) na procijenjenim prijelazima daje ρ = 39,20784 %, J_G/J_M = 86,5964 % i zadržanu energiju 0,85173 %. Uz korekciju faza za položaj MAC ploha razlika H² prema mobitelu 64³ na drugom pragu iznosi 6,758 %. Uspoređujemo različite mreže, uređaje i vremena istog relativnog praga. Na 64³ je tada na prihvaćenoj snimci h_mreže/η = 2,208 uz upozorenje kvalitete.
- Jedan slijed 0 → 2Z₀ → 4Z₀ daje jednu cijenu. Podaci ne dokazuju kumulativnu donju ogradu duž proizvoljnog lanca, regularnost ni slom. Sljedeća provjera je **Smicanje 3D, GPU 96³, ν = 0,004, osnovni Δt, do t = 4, Puni ZIP**. Treba provjeriti znak preostale projekcije i oba vodeća rada na finijoj mreži.

## Reprodukcija

U ovoj mapi pokreni `bash reproduce.sh` za oba mobilna pokusa. Potrebni su Python 3.11+, NumPy 2+, SciPy s podrškom za NumPy 2, Matplotlib, curl i sha256sum. Ne uključuj Python opciju -O. Mapa run lokalna je i izuzeta iz Gita. Prvi argument može biti druga radna mapa. Ako je novi ZIP već u njoj, provjerava se njegov SHA-256 bez preuzimanja. Stariji ZIP obnavlja se iz [dijelova na mainu](../../../../../mobile_archives/DRNAS-1798567840679-64x3-1798567886865/README.md). Provjereni su CRC svih zapisa obaju arhiva i SHA-256 spremljenih polja. Novi arhiv ima 65 zapisa i otisak `ac2dc60510f8eca34eb1a2806e9d4040d508f79759e14af1354add263b28d273`.

Za dodatnu CPU kontrolu pokreni `bash reproduce.sh run /putanja/do/CPU` s punim arhivima mac_64_1_0_6.zip i mac_96_1_0_6.zip iz [ranijeg pokusa](../README.md). Za brzu provjeru već priloženih numeričkih rezultata pokreni `python3 check.py . --cpu`.
