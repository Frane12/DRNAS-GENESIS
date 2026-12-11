# FT28-AUDIT01 / FT28-A01 — obrat globalne enstrofije
11.12.2026. | Dopuna sintezi 2.8, istraživačka evidencija; ne admission u dokaznu memoriju.

## Izvori i status
- Središte: README/STATUS/PROTOCOL, DOCUMENTS, findings/INDEX, DOPUNA_2_7_REGISTAR i v2/formula_ledger (333 inventarizirana izraza nisu 333 dokaza). Izdanja 2.6 U5 i S4: FT26-04/05, potpisana materijalna stopa beta, varijanca, izvor N+P+nu M. Uspoređeni dostupni dijelovi oba PDF-a 2.6, noviji arhivski zapisi #291 FIELD15–24, ACTIVE17/18, #153 te aktivni PR-ovi. Izvorni 2.8 PDF potvrđen blobom e68f1c2dadea37d0b63f65a6d8e8c34344e12c90; puni PDF nije bio dostupan za lokalno binarno spajanje. Lokalni FINE17/INTERFACE24 i drugi stari ZIP-ovi nisu ponovno materijalizirani; ne tvrdi se da su ponovno numerički pregledani.
- [FT28 pilot](../FT28_globalna_enstrofija_tangentni_pilot_2026-12-11.md) i [PR #353](https://github.com/Frane12/DRNAS-GENESIS/pull/353), head 4dae65c63c70853cac42c0f8e18bd9572f3219da, [CI 48737829275](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/48737829275): šest poslova SUCCESS. Neovisna ponovna aritmetička analiza svih ZIP-ova, ne nova DNS replikacija. Ne ponavljati ove simulacije bez razloga.
- [Core PR #352](https://github.com/Frane12/DRNAS-GENESIS/pull/352): prvi [run 48737511682](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/48737511682) odbijen prije izvršavanja zbog nehomogene premise m>=1. Native ns_lemma zahtijeva b=0 u svakoj premisi i zaključku. Ispravak 42ca802b06f79d5bf982ecf1fec49172613157ac mijenja u m>=0 i eksplicitno vanjski uvjet m>0 za strogi obrat. [Run 48741209432](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/48741209432) SUCCESS, stvarni artefakt 16498249880. Ishodi: positive_start i negative_end IMPLICATION_PROVED (2 i 6 iteracija); linear_root_nonpositive i linear_root_nonnegative IMPLICATION_REFUTED (3 i 3); continuum_remainder OPEN_ANALYTIC. Neovisni Python Fraction audit sva četiri certifikata PASS: provjerena nenegativnost multiplikatora nejednakosti, nulti ponderirani koeficijenti i negativna desna strana odnosno sve premise i negacija zaključka za svjedoke. Refutacije su u relaksiranom afinnom modelu, ne NS putanje; m=0 je degeneriran, stroga promjena predznaka zahtijeva m>0. Core physical_validation=false, R3 UNKNOWN.

## Analitika
Za glatko neforsirano nestlačivo polje na T³ s normaliziranom L2 normom ili konzistentan konačni Galerkinov sustav, B(a,b)=P(a×curl b), P ortogonalna Lerayeva (i spektralna u Galerkinu) projekcija, V=u', W=u'', Q=u''':
```
V = B(u,u)+nu Delta u
W = B(V,u)+B(u,V)+nu Delta V
Q = B(W,u)+2B(V,V)+B(u,W)+nu Delta W
Z = ||curl u||²/2
F = Z' = <curl u,curl V>
F' = ||curl V||²+<curl u,curl W>
F'' = 3<curl V,curl W>+<curl u,curl Q>
```
Ako je M>=sup_[t,t+h]|F''|, Taylor s integralnim ostatkom daje |F(t+h)-F(t)-h F'(t)|<=Mh²/2. Strogo F(t)>0 i F(t)+hF'(t)+Mh²/2<0 jamče barem jedan korijen s prijelazom predznaka; obrnuto za obnovu. Ne jamče jedinstvenost ni trajanje cijele epizode.

**FT28-A01 — egzaktna, ali pregruba konačnomrežna ograda.** Neka K=max zadržani |k|, m broj nenultih zadržanih Fourierovih modova (nulti srednjak očuvan), U=||u(t)||₂. Fourierov Cauchy daje ||a||_inf<=sqrt(m)||a||₂, ||curl b||₂<=K||b||₂. Definiraj b0=K sqrt(m), d=nu K². Tada ||B(a,b)||₂<=b0||a||₂||b||₂, ||nu Delta a||₂<=d||a||₂. Galerkinova energija ne raste, stoga U vrijedi za cijeli budući interval. Iz tri tangentne jednadžbe redom:
```
A1=b0 U²+d U
A2=(2 b0 U+d) A1
A3=(2 b0 U+d) A2+2 b0 A1²
M=K²(3 A1 A2+U A3)
```
||V||₂<=A1, ||W||₂<=A2, ||Q||₂<=A3. Cauchy u F'' daje sup |F''|<=M. Za normalizirani volumen [Z]=T^-2, [F]=T^-3, [M]=T^-5. Ovo je apriorna ograda idealnog konačnog sustava, ne intervalno certificirani numerički restart niti ograda uniformna u K. U praksi TG48³ M(0)=7.35334e14, uzorci max |F''|=2.25306; na svih 936 prozora konzervativni test daje nula certifikata. Time je odbijena praktična korisnost ove grube ograde za h=.1/.2, ne sam identitet. Nema globalnog dokaza.

## Ponovna obrada stvarnih numeričkih artefakata
T³ [0,2pi]^3, normalizirani E0=.5; strogi 2/3 Fourier-Galerkin, RK4, t=4, izlaz .05; TG nu=.02 i neovisno slučajno polje nu=.08, seed 20261211. Prognoze zamrznute iz F, F', F'' na početku svakog prozora; budući uzorci samo ocjena. 6 CRC PASS, 486 redaka tragova, 936 prozora (79+77 po putanji). Ponovni račun arhivskih stupaca max abs defekt 1.78e-15, sve spremljene E monotono padaju, trapezni defekt E'=-2nu Z max 8.90e-5. Nije stroga pogreška PDE diskretizacije.

| ulaz / N / dt | linearni MAE h=.1 | kvadratni MAE h=.1 | linearni MAE h=.2 | kvadratni MAE h=.2 | interpolirani korijeni F | max rep |
|---|---:|---:|---:|---:|---|---:|
| TG24 / .01 | .0043886643 | .0003735162 | .0174679448 | .0029572024 | .15012292, 2.53377869 | .12669551 |
| TG32 / .01 | .0039144012 | .0002865600 | .0156551556 | .0022531750 | .15012292, 2.42980534 | .07005090 |
| TG32 / .005 | .0039144013 | .0002865600 | .0156551558 | .0022531749 | .15012292, 2.42980534 | .07005090 |
| TG48 / .01 | .0039722999 | .0003021178 | .0158890391 | .0023826933 | .15012292, 2.44406231 | .00887274 |
| R24 / .01 | .0794241982 | .0269986063 | .2591718198 | .1780228687 | nijedan | .00906336 |
| R32 / .005 | .0794466478 | .0271003510 | .2593707424 | .1785348641 | nijedan | .00136292 |

Na svim 12 usporedbi kvadratni MAE manji od linearnog. Na TG48 h=.1 faktor 13.15. Kvadratni predznak na kraju prozora: TP=48, FP=0, FN=0, TN=888; linearni TP=47, FP=4, FN=1, TN=884. To su preklapajući prozori dviju obitelji početnih polja, ne 48 neovisnih obrata ili dokaz univerzalnosti. U stvarnom TG tragu prvi interval [.15,.20], kasniji [2.4,2.45] na 32³/48³; 24³ [2.5,2.55]. Na 32³ dt prepolovljen max |delta F|=4.91303e-9; 32→48 max |delta F|=.01211543, max |delta Z|=.00964083; kasniji interpolirani korijen odstupa .01425697. Izvodi visokog reda i rep osjetljivi su na mrežu. Slučajno polje služi negativnoj kontroli, ali nije dokaz da pri drugim ulazima nema obrata.

## Arhivi i neovisna reprodukcija
Iz CI preuzeto i lokalno provjereno:
| ID artefakta | SHA256 |
|---|---|
| 16496489558 | 02097459b9a4b5072f49b199d6871f67fc56c3317c8b90a8fcb43d90afb8cecd |
| 16497618439 | 7efddbd3a1a15294e466691f1bcb21b223db22320835fd66910d4466d5113ea8 |
| 16496479878 | f6b3a1b599934a144a3c2d319470000aba60021823939ee612ba21f090724396 |
| 16497499040 | cff0926b4115a42a5f991292f041c812bb04ce344319b71cd863b119356b031a |
| 16497977508 | 25528ae4ab43595c1ef5cb67c42ab5b1ec307de81a5e4e835ad39f462f11a0c6 |
| 16497237306 | f2cf8574b6e52c69d9ba05bf0639cf1c2ebbfa7374cb4eb7bc6efa1c4df2d3a8 |
| 16497307508 (odbijen ulaz) | 5ebe117968d5399eeb2c503b9906d0d4971903d47bb367532eab2060a781dc31 |
| 16498249880 (Core uspjeh) | b99f0e3fdd9a276cf0289c365a564083b7057319582cac60e3c6c2ae8cfe3c3e |

Lokalni ZIP DRNAS_FT28_AUDIT01_reprodukcija.zip SHA256 912d4d5471ebece44d24ef1bd587fedc45bdbd33743353cdbd89a39119a29d33, CRC PASS; sadržava osam izvornih ZIP-ova, audit.py, audit.json, core_audit.py i render.py. Dodatak PDF 2.8-A1, 3 stranice, SHA256 32bb7bda18a6e93a8c1f1073652b370248c60e65bb24111315217ecada37e449, vizualno pregledan. Lokalna datoteka, nije binarno prenesena u GitHub. Prvi pokušaj Library spremanja odbijen AccessDeny; ne tvrdi se trajno spremanje.

## Sljedeća obveza
1. Oštrija, lokalna vremenska ograda ostatka (iz trenutnih koeficijenata, kontrola polinomskog RHS-a i intervalni integrator); ne kalibrirati M iz budućih uzoraka. Usporediti stvarno certificirane prozore s lažnim alarmima.
2. Materijalni obrat nije globalni F. Nastaviti FT26-04/05 i 2.8: b'=avg(D_t beta)+m Var beta, D_t beta=N+P+nu M, te potpisani izvori tlaka/istezanja/viskoznosti i Galerkin/interpolacijski ostatak. Prvo pronaći i auditirati već spremljene materijalne putanje, ne duplicirati ACTIVE ili FIELD.
3. Neovisna DNS replikacija/finija prostorna provjera prije tvrdnje o trajnom zakonu. R³, uniformna ograda svih skala i globalna regularnost UNKNOWN. Bez izmjena solverskog koda, rasporeda i dokazne memorije.
