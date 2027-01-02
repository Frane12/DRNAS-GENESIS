# CORE 0.44.0 · JOJO i Miller na istim stanjima

[Interaktivni grafovi](replays/0.44.0/miller.html) · [CSV](replays/0.44.0/miller.csv) · [Registar](replays/0.44.0/registry.json) · [Neovisni audit](replays/0.44.0/audit.json) · [Pokretanje i podaci](replays/0.44.0/README.md)

**Glavni nalaz na K5.** Jezgra u t = 0,325 opet ima rastući smjer na sve četiri kontrole dok joj ukupna enstrofija pada. U t = 0,35 okolini se promijenio predznak. Najveći dio ukupnog rasta i dalje nosi ostatak fluida. Slijed do rekorda pomičnog pojasa ovisi o rezoluciji i razmaku čvorova. **REFINE** za fizikalni prijenos. **PASS** za provjerene identitete. Globalna regularnost **OPEN**, ¾D₃ netaknuto.

## Isti vremenski sat

Puna neforsirana 3DNS na periodičnoj kutiji, ν = 10⁻⁴. Koristimo prostorne prosjeke. Profil čita jedinstvene RK4 putanje [materijalnog pokusa](HANDOVER.md), ili ih generira kad nedostaju. Svaki red veže SHA-256 polja, vremenski čvor, materijalne oznake i oba spektralna računa. Početno polje je `worst_three_axis/ic/opt09.npz`. Oznaka f i položaji čestica slijede istu brzinu kroz sve međukorake. Zone C, N i O definirane su komplementarnim glatkim težinama jezgre, neposredne okoline i ostatka fluida iz `handover/pressure.py`. Početna oznaka je produkt osmih potencija kosinusa poluodmaka od markera po trima osima. Nema ponovnog centriranja na maksimum.

Mase po zonama nisu podijeljene volumenom. Početni udjeli volumena na 144³ iznose 0,125 %, 1,122 % i 98,753 %. Oznake tvore particiju jedinice, s prijelaznim slojevima. Zasebna kontrola zadržava identitete 4096 Sobolovih čestica početne kocke K5. Njihova procjena za O pokriva samo dio kocke. Grešku transporta težine, projekcije i kvadrature čuvamo. Zbog različitih oznaka brojevi nisu izravno usporedivi sa stratificiranim kockama iz [analitičke podloge 08b274e](../sustavi_4_0/systems_adversarial/JOINT_MILLER_MATERIAL_REOPENING.md).

| K5 | dt najviše | CFL | Δt zapisa | gašenje C | povrat C | N prelazi u rast | rekord |
|---|---:|---:|---:|---:|---:|---:|---:|
| 80³ | .010 | .55 | .025 | .100 | .300 | .350 | .475 |
| 80³ dt/2 | .005 | .275 | .0125 | .100 | .300 | .3375 | .350 |
| 112³ | .008 | .55 | .025 | .100 | .300 | .350 | .475 |
| 144³ | .008 | 1.10 | .025 | .100 | .325 | .350 | .500 |

Vremena su prvi odgovarajući pohranjeni čvorovi. Na zajedničkoj mreži od 21 čvora kontrola dt/2 vraća .100, .300, .350 i .475. Pri prorjeđivanju treba iznova vrednovati prethodnu masku na današnjem polju (`registry.aligned`). Na .350 gušći zapis već ima prethodni prijelaz u .3375. Rjeđi zapis u .350 tek bilježi prijelaz pa taj čvor ne može ujedno zadovoljiti četvrti uvjet.

U t = .300 na 112³ r = +.5711, dok su samo istezanje i viskoznost na −.6200. Na 144³ r = −.3966. U t = .325 na 144³ r = +1.1857, tr G′ = −.6914, ρ = 3.1085 i prag orijentacijskog člana .7826. Samo istezanje i viskoznost daju +.3181. U t = .350 tri traga na 144³ iznose −.5818, +.8554 i +31.8166. N tada nosi 2,67 % neto stope. U N su istezanje +.9021 i viskoznost −.0546, uz projekciju +.0319, transport oznake −.0240 i kvadraturu −.00002. Istodobnost sama ne dokazuje uzročni tok iz C u N.

## Materijalni izvod

Za glatki tok bez promjene volumena i istu materijalnu težinu vrijedi G = ⟨μωωᵀ⟩/2, B = G′ = sym⟨μω(Dₜω)ᵀ⟩, H = G″ = ⟨μ(Dₜω)(Dₜω)ᵀ⟩ + sym⟨μω(Dₜ²ω)ᵀ⟩. Na konačnoj mreži diferenciramo upravo pohranjeni funkcional. Uz sym X = (X+Xᵀ)/2 dobivamo

    B = ⟨μ′ωωᵀ⟩/2 + sym⟨μωωₜᵀ⟩
    H = ⟨μ″ωωᵀ⟩/2 + 2 sym⟨μ′ωωₜᵀ⟩ + ⟨μωₜωₜᵀ⟩ + sym⟨μωωₜₜᵀ⟩
    f′ = −div M(uf),  f″ = −div M(uₜf+uf′)
    μ′ = μ_f f′,  μ″ = μ_f f″ + μ_ff (f′)².

M je rez modova. Kubični prijelazi su C¹, zato čuvamo udaljenost do čvorova prekida druge derivacije. Na njima tražimo REFINE. Koristimo ωₜ = curl R gdje je R potpuni Lerayev RHS. Druga derivacija je curl od M(R×ω + u×curl R) + νΔR. Rastavimo R na advekciju, gradijent cijelog tlaka iz −Δp = tr((∇u)²), viskoznost i ostatak projekcije. Deriviramo po svakom doprinosu uz posebno praćenje oznake. Tlak ima nulti curl i ulazi kroz promjenu brzine u tangenti i transportu. Raspodjela među silama ovisi o zapisu jednadžbe. Izravna nerastavljena tangenta neovisno daje H. Suma tr H po zonama provjerava se prema Z″.

Za G > 0 neka su V svi G-ortonormirani maksimalni smjerovi Bv = rGv. Iz diferenciranja omjera slijedi

    J = H − B G⁻¹ B
    r′₊ = λmax(Vᵀ J V)
    ∫[λmax(J,G)]₊ dt ≥ −r(t₀)    ako r(t₀)<0 i poslije r≥0.

Potonje slijedi integracijom gornje ograde za derivaciju na glatkom intervalu punog ranga. Na 144³ od .100 do .325 zahtjev je 3.0065 i trapezna procjena kapaciteta 26.9745. Integral r′ daje 3.4082 naspram izmjerenog prirasta 4.1922. Ta razlika ograničava vremensku interpretaciju. Nema nezavisne ukupne gornje ograde na ℝ³.

Za svojstvene blokove Pᵢ od G postavimo D = Σ PᵢBPᵢ. Kad je D strogo negativan, kosi povrat postoji upravo ako je ρ = λmax(B−D,−D) > 1. Zasebno je T doprinos zakretanja same vrtložnosti, A = B−T. Uz A < 0 i λmax(T,−A) > 0 kritični množitelj za A+cT je c* = 1/λmax(T,−A). Množitelj je osjetljivost na tom čvoru. Nema promjene sila u evoluciji.

Za obični vodeći blok G s vrijednošću g najprije biramo cijeli vodeći podblok U od B na tom prostoru, nagiba b. Rotacijski dodatak 2UᵀB(gI−G)†BU uspoređuje se s (b²/g)I−UᵀHU za ubrzanje log g. Kod singularnog G relativni račun na nosaču ima oznaku REFINE. Ne nastavljamo derivaciju preko promjene ranga. Relativna tolerancija grupiranja 10⁻⁸ daje blokovsku dijagnostiku kod bliskih vrijednosti. Unutar bloka nema dijeljenja malim jazom.

## Dvije različite optimalne osi

Za materijalnu os brzina promjene prostora V računa se preko vanjskih smjerova W. Za silu k i V = QR vrijedi

    Cᵏᵢⱼ = wᵢᵀ(Hₖ−rⱼ Bₖ)vⱼ / (rⱼ−rᵢ)
    Yₖ = (I−QQᵀ) W Cᵏ R⁻¹
    speed² = ‖Σ Yₖ‖²_F.

Za Millerovu os izračunamo M_s kao Gram stupaca 2S s Fourierovom težinom |k|^(2s), C = M_(−1/2), D = tr M₁/4 i B = M₁/(2D). Ovdje B označava Millerovu metriku. Na svim modovima i unutar trenutačne zamrznute maske tražimo minimalni blok Cn = λBn. Za j u njemu i i izvan njega spremamo po silama

    Yᵏᵢⱼ = nᵢᵀ(C′ₖ−λⱼB′ₖ)nⱼ / √(λⱼ(λᵢ−λⱼ))
    R_os = (Σ Yᵏ)ᵀ(Σ Yᵏ).

Na višestrukosti to je matrica vanjskih sprega. Na jednostavnoj grani to je geometrijski član iz derivacije Millerove ograde. Za obje osi spremamo puni Gram po silama. Na 112³ pri .350 Millerov zbroj dijagonalnih kvadrata je 20.69538, doprinos 2× tlak–advekcija −20.47293 i puni R_os .22251. Nijedna od tih veličina ne ulazi ponovo u disipaciju.

## Pomična granica i kriterij preuzimanja

Za numerički pojas izabrali smo [a/2,2a) sa a² = Σ |k|²|ω̂|² / Σ |ω̂|². To je dijagnostika radijalne skale na torusu. Analitički rezovi po udvostručenju na ℝ³ imaju drukčiju definiciju. Nema dodatnog log 2. Za h unutar pojasa i v = u−h formiramo simetrični odziv vrtložnosti pojasa na curl Π od četiri umnoška grupirana u tri kanala

    h×ω_h,   h×ω_v + v×ω_h,   v×ω_v.

Dodaje se jedino νΔω_h. Prvi trag daje stvarni P_self. Na 144³ u .500 tragovi su +10.440, +34.975, +20.483 i −.410, ukupno +65.487. Promjena maske na istom novom polju daje skok mase −.908, odvojen od stope. Lokalni G sadrži i sve križne članove pojasa i komplementa. Njihov zbroj po zonama nestaje ortogonalnošću.

Tražilica ispituje svih šest uređenih parova zona. Četiri događaja moraju doći na različitim čvorovima.

1. Relativna stopa izvora prelazi iz pozitivne u nepozitivnu.
2. Stopa se ponovno otvara u barem jednom smjeru.
3. Dok je izvor još otvoren, trag druge zone iz nepozitivnog prelazi u pozitivan, premašuje trag izvora i ukupna stopa je pozitivna.
4. Primatelj je ponovno iznad izvora i nule. Stopa pojasa je pozitivna i enstrofija pojasa premašuje sve ranije zabilježene vrijednosti i na novoj i na prethodnoj maski.

Fazni protivnici 0, 4 i 9 imaju iste početne E, Z i ν. Svaki ima 32³, 32³ dt/2 i 48³. Samo 0 na 48³ daje puni slijed. To je konačan test. Izostanak slijeda do .500 ne isključuje kasniju obnovu.

**PASS** za obitelj traži isti par, podudarna vremena do jednog osnovnog razmaka, pozitivne minimalne margine nakon odbijanja raspona kontrola i čist prefiks. **REFINE** slijedi kod neslaganja ili upozorenja. Prag 1 % za rep Z, rep D i rubni udio pojasa je numerički izbor. Rub znači barem jednu komponentu |kᵢ| ≥ 0.8 Kᵢ. Provjeravamo i gornji rez pojasa. Na 144³ u .500 rep Z iznosi 1,18 % i rep D 15,87 %. **FAIL** označava neispravan zapis ili proturječan identitet. **OPEN** ostaje za čisti prefiks bez potpunog svjedoka i za globalno pitanje. Nema automatske promocije u dokaz.

[Komplementarna provjera eaf0568](../sustavi_4_0/systems_adversarial/MATERIAL_SPECTRAL_REOPENING_CHANNELS.md) razlaže materijalnu derivaciju po fiksnim pojasevima. Globalni dotok u pomičnu masku i lokalni doprinos derivaciji r mogu imati različite predznake. Ovaj profil bilježi njihov zajednički sat i zonski sadržaj pojasa. Pitanje koji je član uzročno otvorio smjer ostaje otvoreno.
