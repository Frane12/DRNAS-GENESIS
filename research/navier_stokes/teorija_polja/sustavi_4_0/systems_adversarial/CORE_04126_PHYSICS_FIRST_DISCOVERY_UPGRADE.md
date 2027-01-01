# CORE 0.41.26 · provjera punog autonomnog rada i upgrade iz naših fizika

1.1.2027. Source main 2296f5d53ab530ba28f4b52cf8b92c1bda452f38 (CORE upgrade ada91e66). **RESEARCH ONLY za ovaj periodički pokus; globalna regularnost svih podataka OPEN.** Odvojeno od našega rigorous ℝ³ razreda 19 PASS/2 UNKNOWN. ¾D₃ netaknuto.

## 1. Stvarno pokrenuta puna autonomna kampanja

`python3 drnas.py --ns-research autonomous --seconds 1800 --out ...` na neizmijenjenom sparse checkoutu stvarnog enginea, sa svim njegovim potrebnim source modulima. Python 3.12, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0. Git LFS arhive izvan ove izdvojene istraživačke rute nisu instalirane niti tvrdimo provjeru cijelog integracijskog paketa.

- NEW run, COMPLETED, 754.35 s uključujući build, stvarnu integraciju i native neovisni verify: “PASS • podaci i certifikati odgovaraju”.
- 15 stvarnih putanja, 805 sampled states uključujući početne, 790 vremenskih intervala. 4 dodatna discovery pokusa potrošena. 16 racionalnih polynom provjera, 10 finite CNF queries (ne univerzalni NS), 3 periodic residual entry i jedan UNKNOWN.
- Odvojeni native C++ regressions: 420 truth-table formula, 484 prihvaćena pokretanja, 81 factor cases; 42/42 engine unittest PASS. Ne mijenjamo iskaz screenshot-a “51” jer je to druga ukupna zbirka testova, ovdje je stvarno izvršeno 42 Python testova plus native kontrole.
- Dva stresna TG izvještaja N24/N32 imaju SCALE_WARNING/TAIL_WARNING i ostaju REFINE. Discovery osnovna putanja i oba probe controls bez upozorenja. Native NHC POLYNOMIAL_ONLY; fluid3d REPLAYED_NUMERICAL_IDENTITIES_ONLY.
- Rezultati SHA256 `5599b3fccb7bca437c3cca56791e2c78b005700f77bd640469c0fcc22cf73078`, manifest SHA256 `5807803761e706da3a67a587719da9b80cc6bfe4726fbc9ad46d6093fd63ba7e` (pun originalni archive sačuvan odvojeno; panel archive u repou je subset za regression replay, ne manifest-complete).

CORE sam generira do 81 afini kandidat na devet dimenzionalno normaliziranih inputs; 64 prolaze linearne uvjete. Uči samo na početnih 60% intervala s forward validation u prefixu, zaključava coefficients, testira zadnjih 40%. Zatim bira novo polje s najvećim disagreement t=0 među 4 pripremljena polja, uz istu E0, ν, dt i CFL. Tri kontrolne mreže/koraka, ako clean. Nakon failed transfer još jedna ν/2 putanja je preliminarna. To je **jednokoračna prognoza iz stvarnog lijevog DNS stanja**, ne dugo autonomno predviđanje cijele putanje.

Dobiveni frozen modeli: single overlap, combined −0.9885765 overlap+1.0066056 compression+0.0198725. Native holdout single 36.23% i pogrešan znak [0.50,0.52] na svim kontrolama; combined 8.67% i replicirani pattern. Sam bira TG zbog razilaženja. Na novom TG, single 29.39%, combined 75.31%; oba CONTRADICTED_ON_ALL_GRIDS. Viscosity ν/2 single 26.10%, combined 74.95%; jedna putanja, UNRESOLVED. Ovo se ne pretvara u zaključak o svim početnim poljima.

## 2. CORE samostalno nalazi naš JOJO dinamički kontratest

NEMESIS physics-first dynamic entry: falsificirana numerička tvrdnja “global enstrophy decline forbids positive net enstrophy refeeding above a fixed cutoff” u stvarnoj unforced projected periodic T³ putanji mixed, ν=.02, amplitude=1. Specifičan trenutak t=.01, cutoff |k|≥4. Sve tri kontrole isti početni modovi i isti fizički trenutak:

| mreža / dt | ukupni P-D | high PiZ | high DZ | high net Z | ostatak low net Z |
|--|--:|--:|--:|--:|--:|
| 24 / .01 | −.468715000233 | +.034801877907 | .000172187378 | +.034629690529 | −.503344690762 |
| 24 / .005 | −.468714999593 | +.034801879127 | .000172187393 | +.034629691734 | −.503344691327 |
| 32 / .01 | −.468714908367 | +.034801947653 | .000172188768 | +.034629758884 | −.503344667251 |

PiZ je nelinearni rad u visokom pojasu, DZ je stvarni viskozni gubitak za isti pojas. Low+high točno daje cijelo Z'. U trenutku kad ukupnost gubi enstrofiju, mali prostorni scales dobiju neto enstrofiju. To je numerički ostvariv jedan JOJO refeed, ne dokaz beskonačnog ponavljanja. Visoki net Z može imati i lokalnu nelinearnu proizvodnju; ne namećemo čistu enstrofijsku konzervativnost među pojasevima. Cijeli nelinearni rad kinetičke energije je neutralan; enstrofija ima stvarno vortex stretching. Kumulativni potpis i redoslijed povrata ostaju sljedeća meta.

## 3. Test na našim stvarnim kosim 3D poljima

Neovisni puni numerički panel `ourphysics.py` koristi stvarni novi CORE Field.observe i discovery.synthesize na oblique physical tri-axis polju iz 7ad79c5/f4c036aa:
e1=(1,1,1)/√3, e2=(1,−1,0)/√2, e3=(1,1,−2)/√6. Faze X=(x+y+z), Y=(x−y), Z=(x+y−2z) u standardnom periodic T³, stvarne frekvencije √3,√2,√6. u=e1(sinY+εcosZ)+e2 ε(sinX+sinZ)+e3 sinX. Puna brzina, Leray, RK4, Poissonova rekonstrukcija, sve tri osi, početni material label tracked, pressure and peak observed. N24 dt=.025, N24 dt/2, N32 dt/2, T=1.4. ε=.002 i .15, ν=1e−5; zasebni ε=.15, ν=.005, isti početni modovi za par viscosity test. 9 actual field paths, 849 sampled states. U oba mala ν slučaja dosegnuto prvo udvostručenje. Slaba i jača sprega nisu identična početna energija (.500003 vs .516875); ne tvrdimo izolirani geometry-only test s fixed E, upgrade treba dodati taj control.

Na source slabog ε učimo 60% prefix (33 intervals), frozen 23 holdout. Native single chooses response = Q/w⁴; combined stretch+response. U originalnom mehanizmu pressure gotovo nula na slabom ε pa je ovo fizički razumno, ali ne univerzalno. Greške relativne L² u % za Y:

| obitelj | native combined osnovna / dt/2 / finija | egzaktni RHS baseline osnovna / dt/2 / finija | status |
|--|--|--|--|
| slaba ε=.002 (holdout) | .00808/.00808/.00363 | .00200/.00199/.00166 | REPLICATED_NUMERICAL_PATTERN |
| jaka ε=.15 | 2.09399/2.09399/.93627 | .09815/.09816/.13773 | REFINE |
| jaka ε=.15, ν=.005 | 15.92817/15.92817/15.14692 | .43383/.43383/.41813 | REFINE |

Svi fizički row residuals do 4.45e−15 (energy, enstrophy, full pressure momentum, trace, geometry deficit). Source tail≤.00301, strong coarse .03630 i fine .01582, visc coarse .02762 i fine .01018. Konzervativni tail caution >1% zato zadržan na strong/visc (ispod native hard 5%, ali ne proglašavamo prostornu konvergenciju), response relativni spatial differences 1.35% i .628%. Time controls vrlo bliski. Bez sign errors u ovom kratkom prozoru. Originalne numeričke prognoze u tih 9 putanja su testirane na našoj fizici; nije dugo-horizon autonomni solver. Z/Z0 završni ≈2.17565,2.24929,2.04182.

Dodatni analytic geometry inputs (D_shape/w³, D_align/w³, D/w³, pressure-drive²/w⁶, peak/material α difference /w) eksperimentalno dodani IZVAN CORE izvora. Na istom mild prefixu native synth opeta bira isti par modela, proširenje pukog broja značajki ne popravlja transfer. Zato je potreban trening po cijelim različitim flow families, ne samo više modela na skoro-shear podacima.

## 4. Test boljeg upgradea: egzaktni RHS plus učenje samo korekcije

Y_i = [Z'(t_i+h)−Z'(t_i)]/[h(2Z_i)²]. Egzaktni instantaneous Galerkin baseline R0=Z''/(2Z)² = Z(Hτ+4H²)/2 već je u CORE row. Učimo Δ=(Y−R0)/(h√(2Z)); predikcija R0+h√(2Z) Δ_model iz poznate stvarne left state. Posebni zero-acceleration control. Završne sign checks i za Y i za Z'(t+h) = Z'(t)+h(2Z)^2 Y. Isto freeze prije holdout/transfer, nikakvo ponovno fitanje na novom TG. Originalni model nije modificiran.

| periodička official kampanja | native single | native combined | samo R0 | correction single | correction combined |
|--|--:|--:|--:|--:|--:|
| source holdout (base) | 36.2325% | 8.6697% | 6.1514% | .2951% | .1307% |
| TG transfer (base) | 29.3941% | 75.3117% | 4.1407% | 2.4671% | 8.4584% |
| TG dt/2 | 29.3941% | 75.3117% | 4.1407% | 2.4671% | 8.4584% |
| TG finer | 29.4120% | 75.3068% | 4.1405% | 2.4657% | 8.4582% |
| TG ν/2 coarse | 26.0999% | 74.9535% | 2.0357% | .2960% | 6.5591% |

Na transferu correction single beats baseline, correction combined ne. Ovo je eksperiment izvan same native selection route (isti originalni rows, native synthesize, nova response). Ne proglašavamo univerzalno bolji model i ne biramo pobjednika retroaktivno na istom testu. U production requirementu izbor modela mora preživjeti held-out-family validation i imati zaseban nedirnut final blind test.

Na našim poljima source correction single ~.00019% vs R0 .002%; ali strong transfer correction single .09863% vs R0 .09815% (space .13840 vs .13773%). Dodatna geometry+combined correction na promijenjenoj ν smanjuje .43383%→.34036% (space .41813→.33417%), ali na strong ν=1e−5 pogoršava .09815→.27012%. ZATO **default fallback na egzaktan R0 i correction selection po stvarnoj izvan-family učinkovitosti**, ne naučeni dodatni član po svaku cijenu.

## 5. Egzaktni odvojeni znakovi i transport gradijenta

Starter f=(sin y,sin z,sin x−cos x sin y), u=A f. Iz rational initial Fourier jets:
Z=A², Z'=A³/4−(5/2)ν A²,
Z''=15A⁴/16−(5/2)ν A³+7ν²A².
Konkretan numeric full CORE initialized snapshot verify `jet_controls.py`: (A,ν,Z',Z'')=(1,.08,.05,.7823),(1,.1,0,.7575),(1,.12,−.05,.7383),(−1,.1,−.5,1.2575). Greške reda 1e−15. Sva 4 acceleration pozitivna dok growth ima različite predznake. Predznak SLOPE ne identificira se sa znakom ACCELERATION, a −f čuva početni tlak (A→−A daje q=tr A² isti), ali mijenja signed proizvodnju.

Pun continuum identity (dovoljan smooth prefiks, periodic ili R³ decay): definiraj B_i=∂_iS, w_i=∂_iω i
G=∫Σ_i w_i·S w_i, B=∫Σ_i w_i·B_iω, T=∫Σ_{ij}S_{ij}(w_i·w_j).
Tada kod jedne fiksne spatial state u,
Z''=C0+ν C1+ν² C2,
C0=∫(|Sω|²−ω·Hω), **C1=−4G−6B+2T**, C2=2∫|Δω|².
Iz LP=|Sω|²−ω·Hω−2νΣ(w_i·S w_i+2w_i·B_iω) i
d/dt ∫|∇ω|²=2(B+G−T)−2ν∫|Δω|².
T dolazi baš iz commutator ∂_i(u·∇ω) i nije univerzalno nula. Ne smije se ispustiti. Za finite Galerkin na kasnijem općem stanju zadrži projection correction, ne poistovjećuj direktnu retained RHS bazu s continuum formulom bez kontrole. Na initial fields iz `jet_controls.py` svi quadratic outputs sadržani u retained K7, 4 konfiguracije (random,mixed,TG,jet) × dvije ν, direct agreement do 5.69e−14. Random T≈−.53749, jet T=−.25, dokaz konkretno da transport gradijenta nije nulti. Tlak je Poisson istog u; H ne ovisi o ν u istom početnom presjeku, ali se mijenja tijekom putanje.

## 6. Konkretna lista za sljedeći CORE upgrade (predana Frani za Codex)

1. Egzaktni Galerkin full RHS R0 obvezna baza, learned finite-step correction tek dodatak, default fallback na R0. Compare i zero-acceleration, score holdout/transfer. Ne učiti cijelu poznatu fiziku iz korelacija.
2. Razdvojiti predznake growth (Z') i acceleration (Z'') uz numerički uncertainty band iz matched dt/space checks, ne samo fiksni eps. Exact jet fixtures gore.
3. Full pressure, deformacija, viskoznost, **gradient transport +2T**, projection residual, all 3 axes. U candidate inputs dodati signed shape/alignment deficit, νD, stvarni dev/iso pressure i mixed viscozni rad, material versus migrating maxima. Acceptance samo kad unaprjeđenje preživi različite fizikalne families.
4. Trenirati na više fizičkih početnih polja i cijelu held-out family odvojiti prije treninga. Same-energy geometry probes, deterministic viscosity triplet sa svim controls, pressure/geometry sign cross tests. Unresolved upozorenja ne promovirati.
5. Dugoročniji open-loop forecast bez resetiranja odvojiti metrikom od jednokoračnog teacher-forced testa. Jojo-record target: signed PiZ/DZ i full pressure/transport, stvarni record first hits, kumulativni neto povrat i materialni receiver. Testirati trajnu regeneraciju, ne samo jedan instant.
6. GENESIS generira hipotezu; NEMESIS traži stvarni full-3DNS counterpath, CORE/NHC provjeravaju formalne/polynomial ili continuum residual certificates odvojeno. Nema proof-memory iz numerike. Pravi ℝ³ verified classes žive odvojeno od konačne T³ prognoze.

## 7. Reprodukcija

Actual campaign source pin 2296f5d53ab530ba28f4b52cf8b92c1bda452f38. Iz root:
```sh
python3 drnas.py --ns-research autonomous --seconds 1800 --out pokusi
export DRNAS_REPO="$PWD"
# iz direktorija core_physics_first_upgrade/ uz stvarni source
python ourphysics.py --n 24 --steps 56 --eps .002 --out base_base.json
python ourphysics.py --n 24 --steps 112 --eps .002 --out base_time.json
python ourphysics.py --n 32 --steps 112 --eps .002 --out base_space.json
# analogno --eps .15, strong_{base,time,space}, i --eps .15 --nu .005, visc_{base,time,space}
python ourphysics.py --assess .
python correction_upgrade.py .
python jet_controls.py
python official_correction.py PATH_TO_NATIVE_CAMPAIGN
```
Priložena compact panel arhiva ima originalne potrebne rows za replay feature/prognoze (ne manifest-complete full raw campaign) i omogućuje `ourphysics.py --assess panel_compact/our`, `correction_upgrade.py panel_compact/our`, `official_correction.py panel_compact/official`. Compact replay custom summary i correction have identical SHA256 to source raw row evaluation. Native full campaign archive je odvojeno sačuvan; puni native manifest/provenance u summary. Fizičke simulacije ostaju periodički numerički eksperimenti; opća R³ regularnost OPEN, ¾D₃ netaknuto.
