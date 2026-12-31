# NEMESIS — stvarni zajednički tlačni dual, egzaktni kvadrat i potpisani σ odgovor

**NUMERIČKI REFINE, ne puni rekord ni certifikat kontinuuma. GLOBAL REGULARITY — OPEN; ¾D₃ netaknuto.** [Analitički (55)–(69)](MIDDLE_CORE_LOCAL_SQUARE_AND_COMMON_HESSIAN_DUAL.md). [Izvršeni samostalni kod](pressure_triad/nemesis_shared_pressure_dual.py), [svi neizmijenjeni rezultati](pressure_triad/nemesis_shared_pressure_dual.jsonl). Kod commit f5aecfdf872bf57891d694622e26c870a3512ea0, blob 117f17530f22fd6ed32e9f7c43332cd69ad11ced, SHA256 a1c9eb4d00d1c5f43f855a21fd85f6a0a0f001f16cdfe65c2b90faf274a6270e. JSONL commit 8c8a60e217b4524bdc0c31df5348f42970138ca7, blob 1151ba5b4b1fa603d348892fbae1f851a3735157, SHA256 855081ae31550ba0cc473047d5af54112850ab30b18cb950711b059cd35a6776. Obje datoteke ponovno dohvaćene i byte-identical izvršenim datotekama.

## 1. Ista povijest, dva stvarna adjungirana odziva

Puni 3D periodički Fourierov Galerkinov prefiks iz točne šestmodne kontrole 1 (ulaz exact.py blob a4a5451ea05964f2830860a9fb3a1ca9b6f95973), amplituda 2, ν=.01, prostorni srednjak. Vrijeme od nule do .25, R=42, Z_end<84 na svim kontrolama: **nedovršeni prvi rekord**. Stvarna u, w, B, g i nelinearni izvor u čvorovima, endpoint/midpoint Hermite drift, stvarna komponentna pasivna jednadžba i njezina stvarna diskretna povratna RK4 transpozicija. D=[0,.125], D'=[.125,.25] disjunktni primatelji (zajednički rub ima trapezne polovice). Za test maski fiksno q=.025,d=.15,V=1.5, jakosna maska i superlevel w⁺; to su prikazani dijagnostički parametri, ne certifikat kasnih asimptotskih pragova. Puna maska ostaje na izvornoj strani propisanoj (49). Račun pakira sve tri zamjene, zajednički σ selektor pozitivnog stvarnog primljenog zbroja, stvarni reverse time adjoint.

| N | dt | pomak | maska | čvorovi | Z(.25) | obnovljeni rad | direktni rad | zajednički rad | 2cross proj. | 2cross prije Π |
|---:|---:|---:|:---:|---:|---:|---:|---:|---:|---:|---:|
|2|0.025|0|da|11|6.643516e+1|4.454099e-7|5.116741e-2|5.116785e-2|3.612955e-10|-1.424572e-9|
|2|0.0125|0|da|21|6.643667e+1|5.917525e-7|5.097983e-2|5.098042e-2|3.681708e-10|-1.849777e-9|
|3|0.0125|0|da|21|7.073669e+1|1.286568e-6|7.522807e-2|7.522936e-2|6.495656e-10|-2.302728e-9|
|3|0.00625|0|da|41|7.073691e+1|1.344839e-6|7.522074e-2|7.522208e-2|6.083534e-10|-2.607637e-9|
|4|0.00625|0|da|41|7.225976e+1|1.869656e-6|8.476363e-2|8.476549e-2|1.072656e-9|-1.259858e-9|
|3|0.0125|0.37|da|21|7.073669e+1|1.295154e-6|7.514641e-2|7.514771e-2|4.614827e-10|-2.335402e-9|
|3|0.0125|0|ne|21|7.073669e+1|1.640615e-6|1.304166e-1|1.304183e-1|-2.395092e-9|-9.325254e-9|
|3|0.00625|0|ne|41|7.073691e+1|1.699002e-6|1.303743e-1|1.303760e-1|-2.429706e-9|-9.680444e-9|

Križ je puni kvadrat L² u prostoru i vremenu, ne smije se poistovjetiti s potpisanim radom tlaka. **6/6 maskiranih** kontrola ima pozitivan križ nakon gradijentne projekcije i negativan prije nje; **2/2 nemaskiranih** kontrola ima negativan križ i nakon projekcije. Svi pojedinačni potpisani radovi ovdje su pozitivni na istom fluidu i disjunktnim primateljskim vremenima. To je konkretna nekompatibilnost sa zamišljenim univerzalnim pravilom "obje komponente moraju se međusobno poništavati", ali konačan numerički trag ne isključuje asimptotsko poništavanje. Unmasked test vraća diskretnu konvoluciju cijelog tlaka; raw S_* neovisno je izračunat iz stvarnog B i w, ne poistovjećujemo ih (N3 .00625 razlika w rekonstrukcije .00118254, fazni rad raw 1.69888293133e−6 vs unmasked rekonstrukcija 1.69900222632e−6).

## 2. Stvarni kvadrat i σ-ovisna toplina

|N|dt|pomak|maska|χ|p#|W, parc.|W_heat supremum parc.|W_heat konačni σ parc.|potpisani kvadrat cijeli|kvadrat D|
|---:|---:|---:|:---:|---:|---:|---:|---:|---:|---:|---:|
|2|0.025|0|da|8.581142e-2|1.515003e+0|1.115388e+2|3.191947e+0|7.876795e-3|-1.893227e-2|-7.442625e-4|
|2|0.0125|0|da|9.198278e-2|1.523240e+0|1.288567e+2|3.430521e+0|1.095891e-2|-1.869351e-2|-7.104930e-4|
|3|0.0125|0|da|4.552740e-2|3.172618e+0|6.574536e+1|1.658920e+0|1.180370e-2|-1.964582e-2|-7.200690e-4|
|3|0.00625|0|da|4.508721e-2|3.177073e+0|6.457092e+1|1.600147e+0|1.213254e-2|-1.948925e-2|-7.123897e-4|
|4|0.00625|0|da|3.885877e-2|4.734719e+0|7.147746e+1|1.467356e+0|1.949130e-2|-3.154584e-2|-8.541236e-4|
|3|0.0125|0.37|da|4.577784e-2|3.163177e+0|6.627285e+1|1.669318e+0|1.191220e-2|-2.001016e-2|-7.279558e-4|
|3|0.0125|0|ne|3.748158e-2|7.446749e+0|1.045933e+2|2.308911e+0|2.068090e-2|-1.324542e-2|-5.387486e-4|
|3|0.00625|0|ne|3.713514e-2|7.422640e+0|1.023367e+2|2.230617e+0|2.086888e-2|-1.325603e-2|-5.311559e-4|

**Puna stvarna (59) algebarska bilanca**, ne dodatan budžet. U svim 218 čvorova, 210/210 nepočetnih neto kvadrata negativno, 8 početnih nula; raw S_* kvadrat također negativan. To ne opovrgava (60),(61) jer ranije r_i nije malo, rekord nedovršen, a (57) nije tvrdnja o malom r_i na svakom ranom intervalu. Rigidne translacije uklonjene kao L² projekcija na stvarne ∂aB. Stvarna σ toplinska težina računa se na svakoj grupi prije integriranja i odvojena od ω supremuma: tablično W_heat supremum koristi kontinuirani vremenski supremum kao dijagnostiku nad finite-grid izvorom, ne stvarni maksimum konačnog σ. Konačna spektralna težina nije automatski 1 na D. W vrijednosti su parcijalni dijagnostički izračuni **na istim** izvorima, ne asimptotske (33)/(62) veličine i ne mjerenje nove (69) tenzorske norme.

## 3. Zatvaranja, kontrola i FAIL/REFINE

- Maksimalni diskretni Fubini: renewal ≤8.47e−22, direktni ≤5.55e−17; Riesz test 3.39e−20. Stvarne tri pozicije: ciklus ≤8.88e−15, derivacija svih triju ≤8.17e−14, raw izvor iz (31) ≤1.39e−14. Reverzni RK4 transpose ≤5.55e−16.
- Maksimalni ostatak lokalnog kvadrata 6.72e−14, zajedničke projicirane kvadratne bilance 2.92e−18, rad gradijentne projekcije 6.66e−16. To su algebrajska diskretna zatvaranja, ne pogreške pune PDE između čvorova.
- N3 dt/2 h-rekonstrukcija .000139932→.000034544; N3 .00625 energijska trapezna greška 1.32587e−5. Reprodukcija prostornog pomaka .37 zadržala Z i raw fazu do roundoffa, ali maske imaju malu osjetljivost: direktni rad .07522807→.07514641, fazni 1.28657e−6→1.29515e−6.
- N3→N4 iste .00625: direktni .075220735→.084763625 (+12.7%), fazni 1.34484e−6→1.86966e−6 (+39.0%). **REFINE**, ne prostorno konvergiran rezultat. Najfiniji N4 puni-grid gradijentni normni maksimum ∥G∥_L∞L³=.06912529, L²_tL∞=.06863886; to su konačne norme, ne O(J) konstante. Z_end=72.25976<84.
- Egzaktni 20-rekordni torusni kontratest i raniji R³ konačni kontratest nisu promijenjeni. [Novi racionalni paired sign test](pressure_triad/joint_dual_signs_exact.py) dodatno čuva pozitivan/pozitivan i pozitivan/negativan slučaj na nemaskiranim kratkim intervalima.

**NEMESIS zaključak:** jedna ista povijest i jedan isti tlak reproduciraju oba adjungirana rada; stvarno projekcijsko i maskovno preklapanje ovisi o prostorima i vremenima. Otvoren je univerzalni gornji zajednički signed rad, sada i (69). Nema zaključka o beskonačnoj putanji iz 218 čvorova.