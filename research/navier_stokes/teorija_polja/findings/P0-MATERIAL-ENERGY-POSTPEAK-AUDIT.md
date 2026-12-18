# P0 — potpisani rad materijalne jezgre nakon maksimuma (18.12.2026.)

**Status: egzaktna identifikacija članova već poznate bilance; nova uzorkovana T³ dijagnostika, NE kontinuumski certifikat. R³ OPEN.** Ne promovirati u proof memory prije NHC i neovisne materijalne/prostorno-vremenske provjere.

## Provenance i kontrolna točka

- Početni i prewrite main: 081949dd6be125285278a02eb17361e3816ca9c1. Kanonska P0 direktiva blob 1248f2428c3ffe663bddb564dea57701696b4743. Izvorna sinteza 2.6, S2, rubni rad; Library također 6.12R (pronađen izvadak, ne potpuna neovisna revizija). #416/7835673346, #300/7834643785, #416/7835046313. Izvorni PDF-i netaknuti.
- Ponovna obrada postojećih N256 polja, T³ L=16, nu=.02; iste 1024 Sobol materijalne oznake iz početne nominalne kugle r=.25, t=.564. t=1.068 dt=.024; t=1.668/1.908 dt=.012. Nijedan novi evolucijski korak.
- U SHA256 po redu vremena: 16713ba8304443bba947d649ecda4928d64607ec2b67f2bfb4a967a9554bf582; f21c7d1cf6f5783e24babddc395263134d8d13931d43a1b76cce028d8da73da3; 917ea9039cbfff1f82cf3eb7598ca9342baeffce4af550e2fbb120b5aae87259.
- Label SHA256: 3d559d02b82801618b89eda5717348b47c47efeb64fdbd8a2a6b69f020a9c69a; 0a14a861f5b76560197a98aaa25a84016145799a6339b143e11d4dc7d854e27d; 1d4129d241f5cfba3b42584fa740aef613b56f6fa5be88b1bb33b457f2651fa6.
- Lokalni ulaz DRNAS_P0_maksimum_i_pad_N256_T1908.zip SHA256 11e8f10f068b8a1504a50da049588ab15a26dcc65c5f783ae89dcc0e38fedff2; provjeren digest i svi unosi SHA256SUMS izdvojenih stanja. Novi lokalni DRNAS_P0_potpisani_rad_jezgre_T1908.zip SHA256 ccf930d3c92462321107b8fc89065e8360f5ff5dc6ebf2126967cb50c83be922, CRC pass; sadrži audit.py, poisson_check.py, četiri JSON, README i manifest. Binarni ZIP-ovi nisu preneseni na GitHub. Raniji audit kritične zalihe i osam RAW08 prozora ostaje odvojen, nije nova spektralna provjera.
- Pregled zadnjih 20 Actions runova: svi završeni; 50252663515 tri success/jedan skipped, 50254480310 skipped. 49502512752 oba replay joba success, PR433 otvoren. PR434 postojeći YOYO, ne dira ovu datoteku. Inventar .github/workflows pročitan; nema registriranog dostupnog dispatcha kroz korišteni konektor. Za ovu dijagnostiku native CORE/NEMESIS/NHC NOT_RUN. Ne ponavljati DNS zbog ovog nalaza.

## Egzaktna bilanca

Za glatko neforsirano nestlačivo NS rješenje i fiksno članstvo materijalnog volumena V(t), gustoća 1, m=|V|>0, neka je v=u-mean_V u, K=mean_V |v|²/2, S=(grad u+grad u^T)/2. Sve donje veličine su po jedinici mase. Reynolds i mean v=0 daju
K'=P+H, P=-mean_V v·grad p, H=nu mean_V v·Delta u.
D=2nu mean_V |S|² >=0. Budući da div v=0 i div(2S)=Delta u, integracija po dijelovima daje
P=-(1/m) int_boundary p v·n, H+D=(1/m) int_boundary v·2nu S n = Jnu.
Dakle Jrel=P+Jnu, K'=Jrel-D. Oduzimanje ubrzanja sredine ne mijenja ovu bilancu. P, H, D, Jrel imaju dimenziju L²/T³. Invarijantno na Galilejev pomak i konstantu tlaka. Vrijedi za glatki materijalni volumen na T³ ili R³, bez prijenosa DNS nalaza između domena. Relativni rubni rad nije automatski suprotan relativnom radu komplementa (različite sredine); nije dodatna globalna disipacija. Predznak se ne pretpostavlja. U Galerkin putanji dodati R=mean_V v·[-(I-P_N) P_Leray(u×omega)] kao zasebnu korekciju.

## Novi uzorci

Puni rekonstruirani kvadratni produkti na padded 384³, bez odrezivanja visokih produktnih modova (retained |index|<=85, produkt <=170). Tlak iz Bernoullijevog potencijala: C=FFT(u×omega), p_hat=-i(k·C)/|k|² - FFT(|u|²/2) za k!=0. Neovisna stresna formula na 1.908: p_hat=-sum_ij k_i k_j FFT(u_i u_j)/|k|². Float32 FFT, float64 uzorkovanje; kubni i kvintni lokalni splinovi. Jnu je izveden iz volumenskih članova, NE neposredno integrirana površina.

| t | P | H+D (Jnu) | Jrel | D | K' (puni operator) | Galerkin R |
|---:|---:|---:|---:|---:|---:|---:|
|1.068|+.0170385268|+.0045989451|+.0216374719|.0260019887|-.0043645169|-.00000721169|
|1.668|+.0070043934|-.0104285704|-.0034241770|.0109777848|-.0144019618|+.000000275814|
|1.908|+.0042210864|-.0121206713|-.0078995849|.0076660505|-.0155656354|+.000000007867|

P pozitivan na sva tri uzorka, slabi 75.23%; ukupni relativni rubni rad mijenja uzorkovani predznak. Na završnom uzorku 50.75% trenutačnog gubitka K pripada negativnom procijenjenom Jrel, 49.25% D. Nije dokaz kontinuiranog znaka, nije dokaz ukupne energije predane okolini, nije dokaz dekoherencije.
Završna neovisna Poisson procjena P=.004221169263, apsolutna razlika 8.289e-8; dvije polovice Sobol oznaka daju .004221841066/.004220487015 (nije neovisna kvadratura). K iz padded quintic=.02811789048 naspram arhivske .02811739973. Max razlika kubnog/kvintnog P na tri uzorka 1.04e-7. Uzorkovani div rms do 2.00e-7. Konačni Galerkin K'=-.01556562751, posljednja backward razlika -.01555545477, odstupanje 1.0173e-5 (razlika tangente i sekante, ne intervalna pogreška).

Postpeak [1.668,1.908] po masi: stvarna promjena K=-.00362784505; dvotočkasta trapezna Jrel=-.00135885143, D=.00223726023, Galerkin-korigirani rezidual -3.17674e-5. [1.068,1.668] grubi rezidual -4.82456e-4; ne izvlačiti kontinuiranu bilancu iz dva kraja. Prethodni disjunktni spektralni ledger [1.668,1.908] delta E_i=(-54.6030763,+7.8210023,+5.7012080), ukupni gubitak 41.0808660, dense global trapez rezidual 3.95564e-5. To je raniji lokalni audit, ne nova provjera; ne zbrajati fizičku i spektralnu bilancu. Osam RAW08 prozora neodlučivo u kontinuiranom vremenu; nema novih certificiranih prijelaza, broj stvarnih kršenja nije utvrđen.

## Sinteza / sljedeća obveza

P0 sada ima dijagnostičku podjelu slabljenja amplitude na unutarnju disipaciju, tlačni rad i viskozni rubni rad. Negativni ukupni Jrel uz pozitivan P znači da se ne smije automatski poistovjetiti tlak s gašenjem. Geometrijska/direkcijska dekoherencija nije nužna za opaženi postpeak pad; koherencija još ~.999993. U literaturi vidi Constantin–Procaccia–Segel, Phys Rev E 51 (1995), DOI 10.1103/PhysRevE.51.3207 (viskozni alignment), ne dokaz univerzalnog P0.

Potrebno: ista putanja preko duljeg postpeak intervala, neovisna površinska kvadratura i materijalne oznake, N i dt konvergencija odvojeno; integrirati potpisane članove kroz sve obnove. CORE: iz punog operatora ograničiti kumulativni pozitivni Jrel i proizvodnju na shrinking-scale rekordima istih početnih podataka; NEMESIS: adversarijalni ponovno napajani slučaj; NHC: tlak, jedinice, full/projection, površinska i volumenska bilanca. Ovo je postojeća P0 obveza, ne nova kampanja. Bez R³ ograde za kasne rekorde ili nastavak ne slijedi globalna regularnost. Branch-protection read 403; nema izravnog main upisa. Predložena samo dokumentacijska revizija u draft PR-u.
