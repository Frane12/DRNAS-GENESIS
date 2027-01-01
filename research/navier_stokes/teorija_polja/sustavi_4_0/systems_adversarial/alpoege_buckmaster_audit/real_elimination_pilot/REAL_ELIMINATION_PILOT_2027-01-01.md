# Neovisni pilot stvarne eliminacije: globalni list i svih 10 rubnih ploha

Nastavak `9a199c11dbdbb3284cdb56fb8e06ab210568741d`. Izvorni kod `tristanbuckmaster/navier-stokes` na `04d6f97e4a3092e2ab0f210a319eb97b551068ee`; stvarni HF certifikat na `83451ddb400ab4fa43494dfa4ab9b722d8b0a8d6`, manifest SHA-256 `3f7a335b84b6c7631742cacc5343dfcd11cf72f5221ff79b2b9268790b4b22c5`. Ovaj račun nije autorski verifikator, ne objavljujemo njihove sirove podatke. Rasponski dohvat stvarnih `plane_credit.npz` (11 515 950 bajtova, SHA-256 `83f7e2cd91caf58eb2686d658aad069bdba8722b28ce7720f02873a3f7995955`) i `plane_credit_rows.json` (1 501 608 bajtova, SHA-256 `49c646f58bdeccdf1041e81be2ae6713f78176d64fb8266bf07a7a89df70a88c`). Obje se datoteke provjeravaju prema manifestu. Bez preuzimanja cijele arhive.

## 1. Pilot stvarnog globalnog lista 96×96

Iz 2 548 autentičnih budgeta, binarnih zaokruživanja i racionalnog π_below rekonstruiran je **stvarni globalni list** (48 κ i 48 ζ). Njegov H+L je dijagonalan, s negativnim dijagonalama `−a`, `−b` gdje je a≈0,060198129006771406, b≈7,957747154594776e-5. Nije korišten izmišljeni ulaz. Neovisna dva čvora: prvo se eliminira κ, zatim ζ; ostavljeni ζ-komplement prenesen je identično između čvorova. `b40_node_pilot.py` provjerava B.39 (jači entrywise uvjet) i B.40 egzaktno s racionalnim brojevima red po red, bez skladištenja rezidualne matrice. Odabrani pozitivni pomak p=10^-19, negativni stupci izračunati dyadičkim gornjim korijenom, m=2^-100 kod pivota. Oba čvora sadržavaju 48 negativnih stupaca, najveći B.40 reziduali 9,38e-38 i 9,82e-39; p−m>0. Korijen V=0. Ukupni prijenos komplementa PASS. Kontrola umetanja neusklađenog H i kontrola promjene negativnog stupca obje se odbijaju. Ovo je novi potpisani eliminacijski test **stvarnog globalnog lista kao samostalne matrice u neovisnom redoslijedu**, nije stvarni finalni redoslijed blokova. Izolirani list je negativno definitan, 96 negativnih stupaca prema 48 slobodnih ζ: zato sam list ne zadovoljava globalni B.7/B.8 count uvjet i nije primjer globalne koercitivnosti. Nedostaju stvarni ćelijski/plošni doprinosi na zajedničkim koordinatama.

## 2. Stvarne nedijagonalne rubne matrice: svih 10 potpisanih eliminacija

Objavljeni `plane_credit.npz` sadržava svih 10 `H_i,L_i` (simetrični H i dijagonalni L). U skladu s faktorom 2 u B.38, formiran je točan dyadički `N_i=2(H_i+L_i)`. Za svaki i izveden je neovisni LDL prijedlog pomoću 80 decimalnih znamenki, sa simetričnim pivotiranjem; prijedlog sam po sebi nije dokaz. Svaki je pozitivni i negativni stupac pretvoren u **egzaktne cijele brojeve s faktorom 2^105**; zatim neovisno iznova računamo cijeli potpisani produkt i provjeravamo B.40 red po red u racionalnoj aritmetici, uz p=10^-19. B.39 je identitet na samostalnoj matrici; svi lokalni koordinatni smjerovi su pivoti, K=V=0. Ni najmanji negativni stupac nije uklonjen. Rezultati:

| patch | l | red N | pozitivni stupci | negativni stupci | max redni B.40 rezidual |
|---:|---:|---:|---:|---:|---:|
| 0 | 78 | 296 | 221 | 75 | 2,78323e-28 |
| 1 | 77 | 288 | 215 | 73 | 2,36963e-28 |
| 2 | 78 | 288 | 215 | 73 | 2,36453e-28 |
| 3 | 76 | 264 | 197 | 67 | 1,95370e-28 |
| 4 | 77 | 264 | 197 | 67 | 1,95405e-28 |
| 5 | 78 | 264 | 197 | 67 | 2,02266e-28 |
| 6 | 75 | 240 | 179 | 61 | 1,68735e-28 |
| 7 | 76 | 240 | 179 | 61 | 1,77077e-28 |
| 8 | 77 | 240 | 179 | 61 | 1,58558e-28 |
| 9 | 78 | 240 | 179 | 61 | 1,72416e-28 |

Ukupno 2 624 momenata, 1 958 pozitivnih i 666 negativnih stupaca **ovih samostalnih pomaknutih signed faktorizacija**. Nisu broj negativnih pivota cijelog N. Najveći odnos reziduala i pomaka 2,78323e-9; za svaki red stroga pozitivna razlika. To je egzaktno verificiran signed residual stvarnih objavljenih nedijagonalnih matrica. Budući da `plane_patches` u aktualnom kodu regenerira H/L, ovo samo po sebi ne autentificira generirani `credits.npz` ili konformnu mapu XΠ u završnom sweepu.

## 3. Dublje: varijacijski dokaz za svih 10 stvarnih objavljenih rubnih kredita

Faktorizacija proizvoljnog H uz negativne stupce nije dovoljna. Potvrđena je i konkretna matematička usporedba rubnog kredita s Dirichletovim računom iz B.26. Za svaki stvarni pravokutnik iz `spec` iznova sastavljamo (G) u neovisnoj Bernsteinovoj bazi (radijalni stupanj q=6, vertikalni stupanj 6, šest vertikalnih funkcija iščezavaju na vrhu). Rubni stupci se lijepe na susjednim segmentima, vanjski bočni rubovi iščezavaju. Egzaktne racionalne integracije na svakom sloju b>0, s radijalnim a>0 i k=|n|·19, daju gornju matricu Dirichletove energije (koristimo k²/r≤k²/a) i momentnu matricu Y normaliziranu Legendreovim korijenima. G je strogo PD iz pozitivne energije na nezavisnoj konačnoj bazi; ne pretpostavljamo pozitivnost računalnog pivota. Dimenzije G su 1 074–1 326, momenti 240–296; matrica sparse, u pilotu 50 940 nenultih unosa.

Umjesto skupe direktne intervalne inverzije, uzimamo proizvoljan numerički kandidat T za G^-1Y i koristimo **egzaktni identitet**

`Y^T G^-1 Y − (Y^T T + T^T Y − T^T G T) = (G^-1Y−T)^T G (G^-1Y−T) ≥ 0`.

Numeričko sparse solve samo predlaže T, koji zatim smatramo točnim dyadičkim brojevima. G i Y se zaokružuju u cijele brojeve s faktorom 2^150; racionalni podaci i korijeni imaju eksplicitne intervalne ograde. Sve matrične produkte računamo egzaktno cijelim brojevima, koristeći sparse G. Pogreška između izraza s točnim G,Y i njihovim dyadičkim predstavnicima ograđena je operatorskim troškom `2 ||T|| ||δY|| + ||T||² ||δG||`. Strogo zaštićena matrica razlike prema objavljenom H+L testira se visokopreciznim Cholesky prijedlogom i **egzaktnim** rezidualom, uz pozitivni pomak i strogu pozitivnu rednu marginu. Prva kontrola na 105 bita za patch 6 bila je INCONCLUSIVE (konzervativni račun preširok); nije promijenjen ulaz, podignuta preciznost na 150 bita. 

| patch | red G | red kredita | stroga certificirana donja margina razlike |
|---:|---:|---:|---:|
|0|1326|296|6,938893903907147e-18|
|1|1290|288|1,3877787807814394e-17|
|2|1290|288|1,3877787807814363e-17|
|3|1182|264|1,3877787807814410e-17|
|4|1182|264|6,938893903907147e-18|
|5|1182|264|1,3877787807814401e-17|
|6|1074|240|1,3877787807814418e-17|
|7|1074|240|1,3877787807814383e-17|
|8|1074|240|1,3877787807814400e-17|
|9|1074|240|2,775557561562887e-17|

**10/10 PASS** za matematičku usporedbu *objavljenog* kredita prema iznova izgrađenom varijacijskom računu, pod deklariranim fizičkim slojnim ograničenjima. Najveća zaštitna operatorska pogreška 8,85728e-30, najveći egzaktni završni rezidual 9,37536e-32. Time doista neovisno potvrđujemo ovu analitičko-numeričku vezu; ne tek oblik spremljene matrice. Pozitivnost nije zaključena iz float64 eigenvalues. Rezultat ne utvrđuje da je svaki b fizički dopušten u punoj B.29/B.30 ogradi niti da je upravo ova matrica u aktualnom generiranom sweepu.

## 4. Fizički slojni budžet: objavljene tablice prijenosa

Neovisno egzaktno ispitane sve deklarirane `plane_credit_rows.json` (15 920 redaka): ID ćelije, slojna podjela, geometrijski pokrov i odnos svih 10 patch specifikacija prema stvarno objavljenim raspoloživim troškovima. Za svaki patch provjeren je uvjet n<0, 1≤l≤78<l−n, |n|≤J, susjedna geometrija, lista segmenata i egzaktan prostorni pokrov; sve slojeve koji se preklapaju računamo s maksimalnim troškom u istom sloju, zbrajajući doprinose patch-eva. **2 830 aktivnih slojnih troškova**, niti jedan preko objavljene granice, najveći omjer 0,9500000544579815, minimalni pozitivni saldo 0,13699227249421853. To nije neovisna potvrda da su autorovi raspoloživi budžeti fizički valjani; za to trebaju ponovno dobiveni `exterior`/`admissible_charge` intervalni izračuni. Provjeren je prijenos informacija iz objavljenih redaka, ne puni finalni plane table.

## 5. Granica izvedenog pilota i daljnji rad

DOKAZANO: točni signed pilot stvarnog globalnog lista, svih 10 objavljenih nedijagonalnih rubnih matrica i usporedba svih s neovisno sastavljenim racionalnim Dirichletovim problemima; točan prijenos njihovih deklariranih slojnih budžeta. Ovo obuhvaća sve objavljene rubne patch-eve l=75..78. Nije puni blok 75 niti puni blok 0: nedostaju izračun stvarnih A_Q, konformni X_Q i XΠ, stvarni models/ports i free kopije u svim blokovima, generirani H/K/V/Y iz CUDA programa, stvarna fizička admissible-charge ograda te count n_neg=b za cijeli N. Ovaj cloud ima ~9,7 GB RAM, 20 GB diska, bez NVIDIA/CUDA i torch; autorov `leaf_stage`, `tree_stage`, `assembly` zahtijevaju CUDA i veliki generirani index. Ne prepravljati ih u umjetni CPU PASS ili zamijeniti puni N sa samostalnim listovima. Sljedeći konkretni ciljani test: doći do hash-vezanog stvarnog konformnog lista i fronte jednog bloka (npr. l=75), izvesti H,H0,K,K0,V i Y/Y0, globalne ID-eve i skaliranja, zatim koristiti streaming B.39/B.40 račun, zbrajanje korijenskih transfera i stvarni broj negativnih stupaca. Naše egzaktne male verifikatore, matematičke uvjete i rasponski dohvat možemo tada izravno ugraditi u nezavisni replay. GLOBAL REGULARITY — OPEN; DRNAS ¾D₃ netaknuto.
