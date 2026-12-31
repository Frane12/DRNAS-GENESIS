# Provjere ponovnog rada donora

[Glavni izvod](../MIDDLE_CORE_REPEATED_DONOR_PRESSURE_DEFICIT.md) · [Plan za arhivske presjeke](PLAN.md) · [Kontrole](controls.csv) · [Adjungirani pokus](adjoint.json)

## Doseg rezultata

|Slučaj|Što je provjereno|Status|
|---|---|---|
|Jedan završeni vremenski odsječak izvora, sve buduće zone|Zajednička kvadratna cijena (9), doprinos $o(\sqrt n)$ u (10)|DOKAZANO na R³|
|Beskonačno novih impulsa iste materijalne zone|Moraju zadovoljiti (13), (16), (19) i (19a)|NUŽNO, univerzalni deficit OTVOREN|
|Proizvoljno mnogo konačnih udvostručenja pri fiksnim energiji i viskoznosti|Mogući uz proizvoljno mali ukupni manjak iz (20), uz promjenu početne enstrofije|KONTRATEST jačoj tvrdnji na R³|
|Smicanje 2D3C, svih 20 prvih dosega|Racionalna donja ograda na omjer enstrofija i gornja na zbroj pogrešaka|DOKAZANO na torusu, §6.4|
|Puni Galerkinov pokus s adjungiranim transportom|Provjera znaka, početnog člana i rada pune sile na konačnom vremenu|NUMERIČKI|
|Tri arhivska prva udvostručenja|45 polja, 3 neuspjeha stabilnosti predznaka pri promjeni kvadrature|NUMERIČKI, REFINE_Q|

## 1. Neovisna provjera (4)

[adjoint_test.py](adjoint_test.py) integrira naprijed neforsiranu periodičku 3DNS u Fourierovu Galerkinovu prostoru sa svim modovima u kocki $|k_i|\le2$, pa unatrag puni adjungirani skalarni transport svake komponente na istoj putanji. Rešetke 8³ i pomaknuta 12³ služe provjeri množenja bez aliasinga. Broj Galerkinovih modova ostaje isti. Početno je polje solenoidalno, s konjugiranom simetrijom i nasumičnim sjemenom 8149. Završno vrijeme je 0.45. Ovo je test bez maskiranja na $\Theta_j$.

|ν|Y na kraju|prenesen početak|naknadni tlačni rad|izravni h|apsolutni ostatak|
|---:|---:|---:|---:|---:|---:|
|0.015|−.06140207|.002065835|.000110824|.002176659|2.63e−14|
|0.0001|+.00399686|.002077072|.000113191|.002190263|5.38e−14|

Na sve četiri kontrole preostali rad čistog toplinskog propagatora na gradijentu tlaka je manji od $1.1\,10^{-18}$. Najveći ostatak cijelog identiteta je $6.69\,10^{-14}$. Pozitivan naknadni tlačni rad javio se i pri negativnom Y. Stoga njegov predznak sam ne određuje predznak rasta.

**FAIL sačuvan.** Prva verzija računa koristila je suprotan znak tlačnog ubrzanja. Za $c=(u\cdot\nabla)u$ vrijedi $-\nabla p=c-\Pi c$. Spremljeni stupac wrong_sign_FAIL reproducira prvotni defekt oko $-2.22\,10^{-4}$. Promjena rezolucije ga nije uklonila. Ispravljeni predznak prolazi izravni i obratni test.

## 2. Kontratest skoro jediničnog rada na izvornim poljima

[pressure_check.py](pressure_check.py) provjerava SHA-256 za tri izvorna ZIP-a i svako od 45 spremljenih polja iz [izdanja prvog udvostručenja](https://github.com/Frane12/DRNAS-GENESIS/releases/tag/drnas-accepted-first-doubling-52281715495). Prvo polje ima $R_0=674.125032$, viskoznost je $10^{-8}$. U sve tri grane uzeto je istih 15 vremena do približno 0.06079715863. Prepolovljen je integracijski korak izvorne simulacije. Razmak između pohranjenih presjeka nije prepolovljen. Uporaba Simpsonove i trapezne kvadrature ispituje osjetljivost na izbor pravila.

Računamo $Q_v=\langle Lv,\Pi(v\times\omega_v)\rangle-\nu\|Lv\|_2^2$ i izravno $d_K=\int(Y-Q_v)dt/R_0$ na istim čvorovima. To nije $D_j^{\rm rec}$ iz §8.3. U aritmetici polja smiju se pomaknuti Lerayeve projekcije na solenoidalni test. Pri rekonstrukciji tlaka na cijeloj kvadratnoj potpori uzimamo $-\nabla p=\nabla(|u|^2/2)-(I-\Pi)(u\times\omega)$. Pomoćna mreža 160×120×240 na fizičkoj podrešetki (3,4,2) u svakoj koordinati strogo premašuje četverostruki maksimalni reducirani indeks. Stoga je i prostorni prosjek proizvoda dvaju kvadratnih faktora bez cikličkog preklapanja.

|Putanja|Simpson $\int Y/R_0$|Simpson $\int Q_2/R_0$|Simpson $d_2$|Simpson $d_4$|
|---|---:|---:|---:|---:|
|[320³](N320-primary.json)|1.000003248413|1.000003111755|1.366577103e−7|1.000135210371|
|[320³ pola koraka](N320-half.json)|1.000003248413|1.000003111755|1.366577104e−7|1.000135210371|
|[352³](N352-spatial.json)|1.000003248413|1.000003111755|1.366577104e−7|1.000135210371|

Pri $K=2$ trapez daje $d_2\simeq1.36478645\,10^{-7}$. Izravna razlika ima stabilan znak, iako je pogreška kvadrature ukupnog rekorda veća od samog učinka. Zato se na ovim čvorovima ne smije koristiti $1-\int Q_2/R_0$ kao da je integral stvarnog Y točno jedan. Na sve tri grane pri $K=4$ trapez daje $\int Q_4/R_0\simeq+5.96\,10^{-6}$, a Simpson $-1.32\,10^{-4}$. Sva tri **FAIL** ostaju u controls.csv. Usporedba s [ranijim primarnim računom](../spatial_zone_replay/high_self_n320_sampled.json) uključuje pojedinačne sažetke polja i ukupne integrale.

Izravna provjera $P=\langle u,B\rangle$ odstupa najviše $6.55\,10^{-11}$, a $|\langle Lu,-\nabla p\rangle|\le4.45\,10^{-12}$. Sirovi $\langle-\nabla p,B\rangle/\|B\|_1$ se u čvorovima kreće približno od 41.14 do 69.02. B je ovdje neprojicirani test, dok je $b_t$ iz (4) solenoidalan. Stoga ovaj sirovi iznos nije naknadni tlačni rad iz (4). Za njegovu bi rekonstrukciju trebalo poznavati puni drift između čvorova. Nema potvrde beskonačnog ponavljanja iz jednog konačnog rekorda.

## 3. Reprodukcija

U mapi donor_reuse uz Python 3, NumPy 2, SciPy i SymPy

~~~bash
python audit.py
python adjoint_test.py
~~~

Prva naredba egzaktno provjerava integrale poravnatih jezgara (8), kvadrat u (2), jednadžbu i prosjek smicanja, racionalne nejednakosti §6.4 te ponavlja kontrakcije po vremenu na spremljenim rezultatima. Druga nanovo računa oba smjera Galerkinova pokusa. Skripte ne predstavljaju formalni strojni dokaz analitičkih procjena.

Za novu prostornu rekonstrukciju iz izvornih ZIP-ova bez prepisivanja pohranjenih rezultata staviti datoteke refined-first-doubling-N320-primary.zip, refined-first-doubling-N320-half.zip i refined-first-doubling-N352-spatial.zip u zajedničku mapu i postaviti varijablu DRNAS_ARCHIVES na tu mapu. SHA-256 su ugrađeni u skriptu.

~~~bash
work=$(mktemp -d)
python pressure_check.py "$DRNAS_ARCHIVES" "$work"
python audit.py "$work" --write
~~~

Nema izmjene podataka između čvorova. Izvorni veliki ZIP-ovi ostaju u izdanju repozitorija. Globalna regularnost ostaje otvorena, ¾D₃ netaknuto.
