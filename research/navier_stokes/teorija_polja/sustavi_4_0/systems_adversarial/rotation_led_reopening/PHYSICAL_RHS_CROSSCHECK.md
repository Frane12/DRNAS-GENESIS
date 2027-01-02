# CORE — provjera punog RHS za zakret-prvi (veza s DRNAS_K5_kosi_povrat)
2.1.2027. Kao odgovor na K5 PDF, ponavljamo njegovu ključnu provjeru na novom konstruiranom pokusu 9a7a354. To je replay već arhiviranih 3DNS čvorova, ne nova evolucija niti iznova izračunati gradijenti iz punog polja. ZIP SHA-256 87fce1684048196f4d2f89689d017b64260ecffceb46d6abf414a0c2500fae61 verificiran prije replaya. Svi materijalni markeri, vremenski čvorovi i ravnine Q ostaju isti.

Iz arhiviranih neovisno uzorkovanih Sω i νΔω rekonstruiramo B₀=I_s+O_s+I_ν+O_ν, a iz stvarnog Galerkin RHS B_K. R=B_K−B₀ uključuje projekciju i interpolaciju; ne tvrdimo da se te dvije pogreške ovdje zasebno razlučuju. `full_rhs_replay.py` evaluira cijelu zamrznutu ravninu i generalizirani maksimalni r=λmax(B,G); za G pozitivno definitnu:
|λmin(QᵀB_KQ)−λmin(QᵀB₀Q)|≤||QᵀRQ||op,
|r_K−r₀|≤||G^(-1/2)RG^(-1/2)||op.
Ovo je usporedba operatora na istom dobivenom stanju, ne ograda povijesti pune kontinuirane jednadžbe. G_min > .149 na svim čvorovima konstruiranih putanja; bez inverzije degenerirane matrice. Račun s ηI iz PDF je ispravan način za opći degenerirani slučaj. Maksimalno algebarsko zatvaranje B_K−B₀−R = 2.78e−15.

| mreža / zona | t | min B₀ u ravnini | max I₀ | min O₀ | tr B₀ | ||QᵀRQ||op | r₀ | relativna ograda |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 32³ dt=.02 / uža | .76 | .02572997 | −.12549003 | .25726257 | −2.1534094 | 5.93e−6 | 1.17156899 | 4.39e−5 |
| 48³ dt=.005 / uža | .76 | .02202092 | −.12578375 | .25464684 | −2.1538567 | 4.17e−7 | 1.16759778 | 1.60e−6 |
| 64³ dt=.01 / uža | .76 | .02112284 | −.12577359 | .25453004 | −2.1539404 | 2.42e−7 | 1.16712265 | 1.32e−6 |
| 32³ dt=.02 / šira | .88 | .00699076 | −.11787372 | .28043649 | −1.5452914 | 3.93e−6 | 1.78521665 | 2.27e−5 |
| 48³ dt=.005 / šira | .88 | .00368946 | −.11809078 | .27826499 | −1.5458375 | 5.46e−7 | 1.78245578 | 1.73e−6 |
| 64³ dt=.01 / šira | .88 | .00382118 | −.11810176 | .27837229 | −1.5459413 | 1.59e−7 | 1.78213335 | 6.33e−7 |

Sve vrijednosti B,I,O i njihove projekcije su normalizirane ε²; r je neovisan o toj normalizaciji. Na svim mrežama i na svakoj kontroli prvih tri uzastopna pozitivna čvora ostaju .76/.88. Prethodni čvorovi .74/.86 negativni u punom RHS. Pri ε=.03 oba događaja ostaju na 1.00, s još otvorenom prostornom kontrolom. Na N64 pri .76 je r_K=1.16712138, r₀=1.16712265; pri .88 je r_K=1.78213278, r₀=1.78213335. Za razliku od K5 .325, ovdje smjer rasta nije artefakt odrezanih modova na izmjerenom stanju. Strogi kontinualni predznaci između čvorova nisu certificirani. Svi kompleti se mogu regenerirati iz 9a7a354 ZIP-a pokretanjem `python full_rhs_replay.py`.

## Zašto je to lokalna viskozna preraspodjela, a ne globalna proizvodnja
Za glatku materijalnu zonu A, volumena V_A, Vν=ν/V_A∫_A ω⊙Δω. Egzaktno:
Vν = (ν/V_A)∫_{∂A} ω⊙∂ₙω − (ν/V_A)Σ_i∫_A ∂ᵢω⊗∂ᵢω.
Negativni član je negativno semidefinitan za **svaki** smjer; tok kroz granicu može biti potpisano pozitivan ili negativan. Za puni prostor bez graničnog doprinosa Vν je negativno semidefinitan. U materijalnoj razdiobi unutarnji rubni tokovi se poništavaju jer su normale suprotne; u lokalnom računu ostaju. Uz oštru materijalnu granicu nema advektivnog prelaska čestica, ali difuzija nije zabranjena.
Na 64³ uža zona .76: eig(QᵀVνQ)=(+.01966048,+.19453100), tr Vν=−2.14420692; eig(QᵀS_stretchQ)=(−.00304598,+.00674928). Šira zona .88: eig(QᵀVνQ)=(+.00503148,+.35561266), tr Vν=−1.54050400. Stoga viskozni granični tok u svakom fiksnom smjeru te ravnine mora nadmašiti lokalni odgovarajući gradijentski gubitak za pozitivan iznos, iako viskozni trag iste zone slabi. Ovo slijedi iz identiteta i izmjerenog Vν; izravna pokretna površinska kvadratura i gradijentski integral još nisu napravljeni na ovom pokusu. To je sljedeća fizikalna kontrola. Ne dodajemo granični tok kao drugi izvor već zbrojenog Vν. Uključuje se zajedno s komplementom iste materijalne unije.

## Veza s PDF rekordnim saldom
PDF-ov r_a regulariziran s ηI i težinama s_a daje egzaktno χ=Σs_a(r_a−d_a). Težine pri η>0 nisu vjerojatnosti; u d_a≥0 koristi se trag B_a / trag F_a kao F_a-ponderirani prosjek relativnih svojstvenih vrijednosti. W_a' = −1_S s_a stoga integriranje po dijelovima na glatkom dovršenom rekordu daje prikazanu jednakost i samo jednu uporabu log 2. Ovaj konstruirani pokus ima pad ukupne enstrofije, ne dovršeni rekord, pa brojke ne zatvaraju tu globalnu ogradu. Pruža mehanizam koji zajednički račun treba razlikovati: lokalni pozitivni r može nastati iz viskozne preraspodjele dok χ<0; ne može se automatski tumačiti kao obnovljena globalna proizvodnja. Potrebna je neovisna kumulativna ograda stvarnog povrata na istim vremenima, uz puni S/Ω/Hessian, sve zone i rubne tokove.
GLOBAL REGULARITY OPEN. ¾D₃ netaknuto.
