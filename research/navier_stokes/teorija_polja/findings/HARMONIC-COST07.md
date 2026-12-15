# HARMONIC-COST07 — koliko kinetičke energije odnosi udvostručenje?

15.12.2026. · [Izvod, definicije i reprodukcija](../evidence/HARMONIC-COST07/README.md) · [Lokalni rezultati](../evidence/HARMONIC-COST07/pilot.json) · [GitHub Actions](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49492373463)

## Koja tvrdnja nedostaje

Za glatki neforsirani nestlačivi 3D tok s ν>0 uzmi Y=‖curl u‖², X=‖Δu‖², E=‖u‖²/2, P=∫ω·Sω i F=P−νX. Na torusu dosljedno koristimo prosjeke. Na R³ traži se dovoljan pad za integracije po dijelovima. Kako je E′=−νY i Y′=2F, pri fiksnom a>0 vrijedi

    ∫ [F]₊/[Y(Y+a)] (−dE) = (ν/2) ∫ [(log(Y+a))′]₊ dt.

Težina na Y=0 definira se kao 0. U prozoru udvostručenja desna strana iznosi najmanje ν log(2)/2. Ova jednakost sama ne kontrolira stvarni pad E.

Za uzastopna prva dostizanja Lₙ=2ⁿ(Y(0)+a), Y(0)>0, uzmi samo završni dio [s,b] između posljednjeg dodira Lₙ i prvog dodira 2Lₙ za Y+a. Uz Hₙ=[F(s)]₊+∫ₛᵇ[F′]₊ i Kₙ=Hₙ/[Lₙ(Lₙ−a)] slijedi **ΔEₙ≥ν/(2Kₙ)** za cijeli prijelaz. Dokaz i dovoljan uvjet po blokovima nalaze se u [izvodu](../evidence/HARMONIC-COST07/README.md#uvjetna-ograda). Ključ ostaje neovisna gornja ograda za Kₙ ili njegove zbrojeve. Empirijski minimum iz konačnog broja prijelaza ne može dati takvu ogradu.

## Kontrola iz CLOCK42

Iz [izvornog koda](https://github.com/Frane12/DRNAS-GENESIS/blob/a6eb8217208c14a01fb9513707abd6683fc2f31d/research/challenges/ns_sat_global_clock42.py) lokalno su provjerene funkcije grids, make_row i replay egzaktnim razlomcima, K=1, amplituda 4. Od 18, 34 i 132 retka redom 4, 11 i 42 zadovoljavaju skalarne uvjete. Nijedan od tih 57 redaka nema konačan pozitivni logaritamski integral. Ovo je aritmetička kontrola. Nisu ponovljeni native SAT i NHC.

Za s=1−t, p=3/4, q=2, ν=1 dobiva se Y=8s^(−3/4), E=8+32s^(1/4), X=4s^(−2), P=X+Y′/2. Na razini Y+a=Lₙ vrijedi Eₙ=8+32(8/(Lₙ−a))^(1/3), pa je

    ΔEₙ = 32[(8/(Lₙ−a))^(1/3) − (8/(2Lₙ−a))^(1/3)].

Trošak je reda 2^(−n/3), ukupno 32. Stoga (n+1)ΔEₙ→0 iako su skalarne bilance zadovoljene. Ovo isključuje dokaz predložene harmonijske ograde samo iz tih uvjeta. Nije konstruirano vektorsko rješenje NS s tim ponašanjem.

## Usporedba u punoj periodičkoj evoluciji

Na ε=0,10, ν=0,0025, a=0,1, N=72 utvrđena su dva prijelaza interpolacijom. Drugi pad E bio je 1,779 puta veći od prvog. Na istom prozoru predznak djelovanja tlaka na P′ se mijenjao. Rezultat se odnosi na tu putanju.

Za odvojeni ulaz ε=0,20 završili su razvoj polja, tri usporedne analize i zajednička provjera. [Zapis izvršenja](../evidence/HARMONIC-COST07/registration.json) i [sažeci](../evidence/HARMONIC-COST07/holdout.json) pohranjeni su uz izvorni kod. Neovisno su provjereni SHA-256 i CRC završnog ZIP-a. Ponovljena obrada istih spremljenih dijagnostika dala je bajtovno jednake tri tablice i usporedbu. Time je provjerena reprodukcija izračuna na istim podacima.

| N | dt | Prvi pad E | Drugi pad E | ∫Bp u drugom prozoru | ∫R u drugom prozoru |
|---|---|---|---|---|---|
| 36 | 0,0125 | 0,00733581 | 0,01242887 | 0,00247749 | −0,02569963 |
| 36 | 0,00625 | 0,00733581 | 0,01242887 | 0,00247750 | −0,02569953 |
| 48 | 0,0125 | 0,00733580 | 0,01240689 | 0,00312253 | −0,00736361 |

Drugi pad energije promijenio se za 0,177 % pri profinjenju mreže i za 4,41·10⁻¹¹ u apsolutnom iznosu pri prepolovljenom vremenskom koraku na 36³. Na 48³ omjer padova iznosi 1,691. U drugom prozoru apsolutna vrijednost integrala ostatka projekcije i dalje je veća od apsolutne vrijednosti integrala tlačnog člana. Ostatak mjeri razliku u cijelom P′, a ne pogrešku samo u tlaku. Fizička uloga tlaka u kasnom prozoru ostaje nerazriješena. Dva prijelaza ne dokazuju harmonijsku ogradu.

**Sljedeći prioritet** je usporediti isti ε=0,20 na 60³ i 72³ pri dt=0,0125, razlučiti ∫Bp i ∫R te tražiti ogradu zbroja Kₙ iz dinamike. Ne zbrajati prijelaze različitih mreža kao dodatne događaje na jednoj putanji. Globalna regularnost ostaje otvorena.
