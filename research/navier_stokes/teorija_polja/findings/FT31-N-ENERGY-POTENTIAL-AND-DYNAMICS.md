# FT31-N — integracija energetskog potencijala, toplinske memorije i dinamike repa

11.12.2026. | Pregled lokalnih dopuna EXIT03, GAP-DISCOVERY02, JOINT-HEAT01 i FT31-J–M uz stanje glavne grane. Istraživački nalaz i Core nadogradnja; **nije dokaz globalne regularnosti**. Globalna regularnost za proizvoljne početne podatke na R³ ostaje **UNKNOWN**.

## Opseg pregleda i presjek glavne grane

Provjeren je aktualni main `e339c798f222d767b45ac518b64a9aa9566eb865`, glavna sinteza 2.8, trajni protokol, `CORE-FLUID01`, STATUS/INDEX/DOCUMENTS te priloženi lokalni arhivi. Bazni main već sadrži egzaktne nalaze `FIELD-MATERIAL-ENERGY-LAW.md`, `FIELD-PRESSURE-CURVATURE-PATH.md`, `FIELD-PAIR-DEFORMATION.md`, `FIELD-PAIR-RENEWAL.md`, `FIELD-PRESSURE-STRETCH-EVOLUTION.md`, `FIELD-SCALE-FEEDING-CAPACITY.md` i `FIELD-NORMALIZED-RATE-TURN.md`; ova dopuna ih povezuje s FT31-N/O, materijalnim simulacijama i Coreovim otvorenim ugovorima, bez prepisivanja izvornih nalaza. Reprodukcijski ulazi, njihovi byte-identiteti i izvorni auditi sačuvani su u [FT31N/evidence](../evidence/FT31N/README.md).

Tri aktualne PR grane nisu dio maina u trenutku ovog presjeka i ne tretiraju se kao spojene:

| Grana | Točan head | Stanje koje je očitano | Postupanje u ovom nalazu |
|---|---|---|---|
| FT31-H, [PR #372](https://github.com/Frane12/DRNAS-GENESIS/pull/372) | `31f815e60fce48ec345fc0db4a42a24760e567dd` | Run `48800919422` SUCCESS; PR je otvoren. | Ne preuzimati nepotvrđene fine korake u main. |
| CORE-EXIT01, [PR #373](https://github.com/Frane12/DRNAS-GENESIS/pull/373) | `1fc7b5a46934c527a8c5e0b26537046e95a1c2be` | Run `48802459807` SUCCESS za exact/Core/PDF poslove; PR je otvoren. | Ne preslikavati njegovu klasu uvjeta u opći Core rezultat. |
| FT31-J, [PR #374](https://github.com/Frane12/DRNAS-GENESIS/pull/374) | `d5823b04d57be98a2c775a96547bfd7efaec585e` | Run `48820922888` SUCCESS; PR je otvoren i zahtijeva audit stvarnog heada prije spajanja. | Lokalni nalazi FT31-J–M ovdje su jasno označeni kao istraživački; ne proglašava se PR spojenim. |

GitHub API je za ovaj presjek javio da su #372 i #373 nastali prema starijem main `6d40e9cda2c85ebb2553976bff9bbd88900847e2`, a #374 prema `a71e2f0453d98b1470205938376656353f3eb400`; aktualni main je od tada pomaknut na `e339c798f222d767b45ac518b64a9aa9566eb865`. #372 i #374 su `mergeable=true`, a #373 `mergeable=false`, ali sve tri grane ciljaju stari main. Zato njihovi uspješni prijašnji workflowi ne potvrđuju aktualnu integraciju ni zamjenjuju novi CI.

Glavna grana prije ove dopune nema EXIT03, GAP-DISCOVERY02, JOINT-HEAT01, FT31-K/L/M ni sljedeće lokalne testove spektralnog repa. Stara povijest ostaje sačuvana. Izvodi ispod imaju uvjete i ograničenja; periodički podaci nisu zamjena za R³ dokaz.

## 1. Nova uvjetna ograda integrirane disipacije

Polazimo točno od skalarne premise već zapisane u `CORE-FLUID01`, za (X=\chi^{-1}(u-p)), (D=\chi^1(u-p)), (M=\chi^0(p)) i (F=\chi^{-1}(R_p)):

\[
X'+(\nu-X)D\le 2M\sqrt{XD}+F.
\]

Pretpostavimo da je prihvaćeni audit za cijeli panel (i) već dao (X(t)\le U_i<\nu). Stavimo (H(x)=-\log(1-x/\nu)), pa je (H'(x)=1/(\nu-x)). Dijeljenje nejednakosti s (\nu-X), vremenska integracija i Cauchy–Schwarz daju, za (J=\int D\,dt),

\[
J+H(X(T))\le A+\sqrt{BJ},\qquad
A=H(X_0)+\sum_i\frac{f_i}{\nu-U_i},\quad
B=4\sum_i\frac{m_iU_i}{(\nu-U_i)^2},
\]

gdje su (f_i\ge\int_iF\) i (m_i\ge\int_iM^2\) pune gornje ograde preko istog panela. Budući da je (H(X(T))\ge0),

\[
\boxed{J\le\left(\frac{\sqrt B+\sqrt{B+4A}}2\right)^2},\qquad
\int\chi^1(u)\,dt\le J+\sum_i g_i,
\]

uz (g_i\ge\int_i\chi^1(p)\). Ovo zadržava pozitivni derivacijski član potencijala umjesto da svu disipaciju dijeli vrlo malom fiksnom rezervom.

Coreov auditor sada će uz svaku već prihvaćenu skalaru putanju izračunati i ovaj racionalni gornji budžet. Radi bez promjene verzije zadatka, polinomskog ugovora, strogog prvog dodira ili stare izlazne ograde. Početna pogreška i promjene reference uključene su bez resetiranja: koristi se (H(x)\le x/(\nu-x)\), a skok (j\) iz stanja (x\) naplaćuje se najviše (j/(\nu-x-j)\). Kvadratni korijeni zaokružuju se prema gore racionalnom mrežom. Rezultat se označava kao uvjetni prefiks i ne utječe na to prihvaća li Core izvorne retke.

**Razlika koeficijenata je namjerna.** GAP-DISCOVERY02 istražuje dodatnu premisu s koeficijentom samointerakcije (K=1/2) i miješanim članom (M\sqrt{XD}). Aktualni `CORE-FLUID01` ugovor ima koeficijent samointerakcije (1) i miješani član (2M\sqrt{XD}). Zato njegove brojke nisu prenesene kao izlaz nove Core funkcije. Za njih treba zasebno neovisno potvrditi jaču PDE nejednakost i uskladiti normalizaciju.

### Što je izračunato u GAP-DISCOVERY02 — odvojeno od Core izlaza

Na arhivskim punim panelnim majorantama, uvjetno na njihovu PDE valjanost, nova (K=1/2) ograda spušta konkretni rezultat za (A=1/5,\nu=2/25):

| Lanac | Dosegnut prefiks | Stara fiksna rezerva | (H)+Cauchy–Schwarz | Faktor pooštrenja |
|---|---:|---:|---:|---:|
| Coreov omotač, (h=.01) | (T=2.34) | 19380.990960 | 26.376868 | 734.77× |
| JOINT-HEAT, (h=.005) | (T=2.355) | 19283.774628 | 26.155364 | 737.28× |

Radi se o ogradi za integrirani (\chi^1), ne o smanjenju završnog (X), novom vremenskom dosegu ili maloj izlaznoj kritičnoj normi. Stroga najmanja logaritamska margina u arhivskom auditu je (2.62\times10^{-17}); PDE provenijencija ulaza još traži neovisnu recenziju. Potencijalna metoda je zato vrijedan Core razvoj, ali jači (K=1/2) rezultat ostaje odvojen od trenutačnog ugovora.

## 2. Pooštrena Gaussova toplinska referenca

JOINT-HEAT01 daje analitičku gornju ogradu punog (\mathbb R^3) Fourierova spektra za toplinsku evoluciju trogaussovskog početnog polja (A=1/5,\nu=2/25), uz normalizaciju ((2\pi)^{-3}). Ograda koristi kutne refleksije i Gaussianove radijalne momente; nema konačnog spektralnog reza. Upareni racionalni lanci mijenjaju samo (M^2) i (F) ulazne gornje ograde; Picardov operator i skalarni komparator ostaju isti.

Na drugom redu i (T=1.93), (\int M^2) pada s .54476109166337 na .41203557300806 (−24.364%), (\int F) s .0455739143426 na .03433741797621 (−24.656%), a završna (X) ograda s .1423408596007 na .06154230066264 (−56.764%). Uzročna je promjena ulaznih majoranti, ne novi nelinearni komparator. Neovisna numerička kvadratura prolazi 25/25 točaka uz minimalni omjer ograde i finije kvadrature 1.03437; to nije intervalni dokaz.

Prvi put do kraja prihvaćeni prefiks naraste od (2.34) na (2.355), samo .015 vremena. Na kraju ostaje (X=.15029198826327), dok je barijera .159984. To je margina do skalarne barijere, **ne** margina do globalnog izlaza. Za globalni izlaz još treba strogo dokazati (\chi^{-1}(p(T))+X(T)<2\nu=.16\). Sljedeći prioritet je potpisana kombinirana norma članova (p_1,p_2), osobito križnih članova, a ne samo daljnje smanjivanje vremenskog koraka.

EXIT03 također čuva dvije odvojene klase: (i) za (A=.2) konačan skalarni prefiks do (T=2.25) ili (2.48), ali bez izlazne norme ispod praga; (ii) uvjetni izlaz za posebnu obitelj s (A=.142) i perturbacijama (\chi^{-1}(w_0)\le.002), pri (T=1.8), s gornjom normom .20746544127794 ispod (16/77=.20779220779221). Razlika je .00032676651427. To je klasno i uvjetno, uz naslijeđene PDE premise i neovisnu recenziju pending; nije proizvoljan ulaz R³.

## 3. Što su pokazali pokusi na spektralnom repu

Svi sljedeći pokusi ponovno koriste arhivirana periodička Fourier–Galerkinova polja na (\mathbb T^3), uglavnom (N=32/48), (\nu=.003), oko (t=8.8\)–(9.5). Nove kraće evolucije u paketima ostaju periodički testovi. Različite rezolucije, vremenski koraci i početne perturbacije nisu uvijek upareni, pa se iz njih ne izvodi prostorna konvergencija.

| Pitanje | Opažanje | Što zaključak ne dopušta |
|---|---|---|
| Kada se okreće rep? | Ukupni (F=I-\nu P) mijenja predznak oko uzorkovanih (t=9.1\)–(9.2); u istom uzorku repna energija za (K\ge12) još ima pozitivan trenutni dotok, oko (+.001153). | Obrat ukupne enstrofije nije isto što i prestanak napajanja visokih frekvencija; uzorci nisu intervalna vremenska ograda. |
| Može li se prekinuti veza? | Jednokratno uklanjanje ljuske (8\le|k|<12) na (N48,dt=.01) smanjilo je trenutni neto dotok u (K\ge12) za 68.39% (0.060418→0.019097), uz uklanjanje 5.81% ukupne energije. | Puna NS putanja kasnije je vratila 45.08% kontrolne energije uklonjene ljuske. Trajna projekcija ostaje drukčija jednadžba. |
| Je li bitna raspodjela poremećaja? | U pretraženim 24 poljima diskretni optimum uklanjao je 5% ukupne energije ponajviše iz ljuske 8–12; u toj ljusci to je oko 86.1% njezine energije, prema oko 6.75% u ljusci 0–4. | To nije kontinuirani optimum ni dokaz spontanog slabljenja; mrežna i ljuskovna energija nisu jednako ponderirane. |
| Puni li se rep opet? | Nakon uklanjanja repa omjer energije prema neizmijenjenoj kontrolnoj putanji na (N48,dt=.01,t=.6) bio je .450 za (K=12), .735 za (K=16), .945 za (K=20). | Početno uklonjena ukupna energija varirala je (.402%–5.969%); usporedba nije jednak poremećaj. |
| Ostaje li koherencija poremećena? | Relativni pomak jedne ljuske snizio je početni omjer dotoka/disipacije 17.0% u jednom slučaju, ali se omjer do (t=.6) vratio blizu ili iznad kontrole; drugi predznak pomaka završio je s 0.0796% više energije repa od kontrole. | Trenutno slabljenje ne daje trajno odvajanje ni univerzalni zakon faznog gašenja. |
| Koji mod slabi dotok? | U dva rezolucijska slučaja unutarnja promjena modova objašnjava 81.36% i 97.23% pada (\Pi/D). | Pripisani glavni mehanizam razlikuje se: polarizacija na (N32), amplitudno preslagivanje na (N48). Uzročnost i prostorna konvergencija nisu zatvorene. |

Preostali korisni zaključak je istraživački: treba pratiti potpisane triadne interakcije, fazu i polarizaciju kroz više povratnih ciklusa te zasebno mjeriti ukupnu enstrofiju, repnu energiju, repni dotok i disipaciju. Negativni pokusi nisu odbačeni; trajna projekcija, jednokratni rez i jednakoenergetska kontrola ostaju različiti zahvati.

## 4. FT31-J/K/L/M: korisne formule, otvoreni mostovi

**FT31-J, tangentne stope.** Egzaktno na glatkom polju: (G'=2(I-\nu P)), (F'=I'-\nu P'), (P'=2\langle Lu,La\rangle), uz razliku između pune PDE derivacije i dodatno projektirane Galerkinove derivacije. Na (N128) terminalnom polju znak (F') nije konvergirao iz (N96) u (N128), iako je (F<0) na svim pregledanim mrežama. Nedostaju međupolja oko obrata; kratki nastavak do (12.0125) kontrolira samo lokalni vremenski korak.

**FT31-K, samonapajanje repa.** Fourierov identitet daje uvjetnu apsolutnu ogradu (|I(w)|\le X_wP_w). Zajedno s FT31-J ostatkom vodi do dovoljnog uvjeta (X_w\le(1-\varepsilon)\nu), ako su ostale vremenski integrabilne ograde zaista dostupne. Na terminalnom (N128) polju pri (\nu=.003), (X_w/\nu=.1780) za (\kappa=8) i .02214 za (\kappa=16): kriterij nije zatvoren na tim skalama. Mali (X_w) blizu spektralnog reza nije kontinuumski dokaz.

**FT31-L, potpisana perturbacija i H¹.** Kubna ekspanzija (F_\mu(s+h)) zadržava predznak (F_\mu(s)), linearnu varijaciju, (3L_sG_h) i apsorpcijski član ((\mu-X_h)P_h). Na 10 terminalnih periodičkih slučajeva potpisana ograda bila je znatno oštrija od apsolutne, a 6 kratkih nastavaka zadovoljilo je provjerenu gornju ogradu. Ipak, (C_s,L_s,F_\mu(s),L_p) još nemaju certificirane uniformne vremenske ograde; izmjereni H¹ ostatak nije certifikat kontinuirane perturbacije.

**FT31-M, pokretni maksimum.** Na nedegeneriranoj grani lokalnog maksimuma (m_{peak}=|\omega(t,X(t))|),
\[
(\log m_{peak})''=D_t\beta-(\nabla\beta)^TH^{-1}\nabla\beta.
\]
Kvadratni oblik prije vanjskog minusa je nepozitivan jer je Hessian H negativno definitan; korekcija koju donosi gibanje vrha zato je nenegativna. Pomak vrha može podići akceleraciju logaritamskog rasta iako je materijalna akceleracija negativna. Periodički pilot: 81/81 diskretnih identiteta PASS, osam opažanja imalo je (D_t\beta<0) i pozitivnu akceleraciju vrha. Nedostaju kontinuumska PDE validacija, prostorna konvergencija random slučaja i praćenje svih konkurentnih maksimuma. Ne smije se zaključiti da je „gašenje vrtloga” dokazano.

## 5. Stvarna Core izmjena i granice zaključka

Dodani izlaz `lyapunov_energy_budget` u neovisni racionalni auditor `runtime/core/integration/ns_residual_audit.py` računa (A,B,J) iz već provjerenih punih panela. Osnovni audit i njegovi uvjeti prihvaćanja ostaju isti. Core ne izvodi DNS, ne stvara PDE omotnice, ne provjerava automatski njihovu provenijenciju i ne pretvara uvjetni prefiks u dokaz.

Nisu mijenjani solverski kernel za SAT, drugi procesni rasporedi, dokazna memorija ni vremenska automatika. Izvori `FT31-J/K/L/M` ostaju klasificirani kao lokalni istraživački ulazi, a PR-ovi #372–374 ostaju otvoreni. Iz ovog ciklusa nema novog native Core izvođenja ni nove 3DNS putanje. Primljeni izvori sačuvani su s SHA-256 u manifestu; njihovi spremljeni auditi i postojeći DNS logovi nisu predstavljeni kao novi proračuni.

## 6. Prioriteti za sljedeći prolaz

1. Neovisno izvesti i usporediti koeficijente (K=1) i (K=1/2), miješani član i Fourierovu normalizaciju na istoj funkcijskoj normi; tek zatim dopustiti jaču ogradu kao Core ulaz.
2. Za toplinski/Picardov lanac certificirati punu vremensku PDE provenijenciju (M^2,F,g_1), Fourierov rep, tlak i promjene reference; usporediti s potpisanim zajedničkim članovima (p_1,p_2).
3. Neovisno pregledati posebni EXIT03 izlaz (A=.142); držati ga odvojeno od (A=.2) lanca i proizvoljnih (H^{1/2}\) početnih podataka.
4. Za spektralni obrat pribaviti međupolja (N96/N128) oko (9.1\)–(9.2), odvojiti (N) i (dt), te pratiti isti repni dotok, disipaciju, modalni predznak i tangentne derivacije.
5. Za repni kriterij tražiti vremensku ogradu signed triad/self-feed i H¹ pogreške; terminalni snapshot (X_wP_w) ne zatvara integral ni uniformni prag.
6. Za maksimum vrtloga pratiti više lokalnih grana, Hessianovu degeneraciju i projekcijski ostatak kroz gusto vrijeme; pilot identitet ostaje kinematički.

## 7. FT31-N/O — filtrirana energija, prijenos i geometrijski ostatak

### FT31-N: lokalna bilanca i spektralni rep

FT31-N ponovno analizira postojeća periodička Fourier–Galerkinova polja FT31-J, bez nove DNS putanje. Za Gaussov filtar v = ū, podmrežnu energiju kℓ = overline(|u|²)/2 − |v|²/2, naprezanje τ = overline(u⊗u) − v⊗v, prijenos Π = −τ:∇v i disipaciju dℓ = ν(overline(|∇u|²) − |∇v|²), bilanca je

    ∂t kℓ + ∇·J = Π − dℓ + r,

gdje je r = overline(u·R) − v·overline(R) korekcija reziduala Galerkinove reference, a R = ut + (u·∇)u + ∇pG − νΔu. Mrežno računanje r ne daje intervalnu ogradu nad odbačenim modovima.

Na N=128, t=9.1, ℓ=.25, u 64 fiksne kocke po energijskim kvartilima, niski/visoki kvartil imaju k=.221828422/.299507394, Π=.051456561/.086722203 i lokalni tok Tloc=−.016134722/+.017727937. Pri t=8.8 smjer kvartilnog prijenosa obrće se. Kocke su prostorne i odabrane post hoc, ne iste materijalne čestice. Za oštri cilindrični Fourierov rep s κ=4, dotok enstrofije je pozitivan u 24/24 uzorkovanih osi/polja, ali repna energija opada u 14/24. To je bilanca konkretnih modova, ne zatvoren zakon ni univerzalni mehanizam prigušenja. Gaussov filtar i oštra Fourierova projekcija nisu ista dekompozicija.

### FT31-O: afina/Hermiteova dekompozicija paketa

Uz fiksnu Gaussovu skalu ℓ, kovarijanca se rastavlja na lokalni afini odziv i ostatak:

    τ = ℓ²AAᵀ + E[r_g⊗r_g],    k = kaf + kost,    kost ≥ 0.

Hermiteovi stupnjevi daju ε = (2ν/ℓ²) Σ(n≥2) n kn, pa ε ≥ 4νkost/ℓ². Ovo je egzaktna Gaussova identiteta uz potrebnu integrabilnost. Kandidatna nejednakost za Π−ε zadržava potpisani prostorni tok T; pad k slijedi samo ako se i taj tok uključi i cijela desna strana bude negativna. U mrežnim uzorcima pri N=128, t=9.1, ℓ=.25, viša Hermiteova ograda pokriva 29.15% disipacije za m=1, 53.02% za m=4, 76.98% za m=12; to su prostorni prosjeci, ne točkasti intervalni certifikati.

FT31-O ispravlja interpretaciju stopa u istim kockama: Eulerove stope kt su −.047998689/−.017340324, a filtrirane stope (∂t+ū·∇)k su −.031672278/−.034302941. Zaključak o 2.77 puta bržem pražnjenju niskoenergetskih kocaka ne vrijedi u filtriranom gibanju. To su trenutni prosjeci, ne putanje istih paketa.

### Geometrijski ostatak i toplinska negativna kontrola

U geometrijskom auditu ρ=R/P, R=||r||², zabilježen je egzaktan racionalni toplinski kontraprimjer: ρ′/ν=44064/21125>0, dok R′/ν=−36864/25<0. Relativni ostatak može rasti dok se njegova apsolutna kvadratna veličina smanjuje zbog promjene nazivnika. U tri periodička skupa N=96/128, ν=.003, t=8.8…9.5, neto nelinearni doprinos nadjačava integrirani viskozni pad R u sva tri reza κ=8,16,24. Primjerice, pri N=128 i rezu 8, R raste 5734.38→6190.84 i ρ .554693→.555172; pri rezu 24, R raste 1037.83→1161.94. To ne dokazuje monotonost ni njeno kršenje za sva početna polja.

## 8. Materijalni energetski zakon i ponovna predaja energije

Main već sadrži egzaktni nalaz [FIELD-MATERIAL-ENERGY-LAW](FIELD-MATERIAL-ENERGY-LAW.md). Za dovoljno glatko neforsirano nestlačivo polje, materijalna oznaka zadovoljava Dt a=0. Neka su H=∫V |u|²/2, T=−pI+2νS, L=2ν∫V |S|² i potpisani izlaz Q=−∫∂V u·Tn. Tada:

    ∂t H = −Q − L,
    ∫₀ᵀ Q(s,t)dt = H(s,0) − H(s,T) − ∫₀ᵀ Ldt ≤ H(s,0).

Ovo ograničava potpisani kumulativni neto izvoz, ne pozitivne tokove zbrojene odvojeno ni broj ciklusa ponovnog uvoza. Za materijalnu ljusku vrijedi E′=Q(s1)−Q(s2)−[L(s2)−L(s1)]. Pritisak ostaje nelokalan; nema zatvorenog zakona Q=Q(H), konačne brzine fronta ni kontrole maksimuma gradijenta.

U egzaktnoj shear negativnoj kontroli na T³, viskoznost smanjuje globalnu energiju, ali materijalni pojas |y|≤.1 prolazi kroz energiju .0964148→.0062675→.0103638→.0143311→.0080874. Uzorkovani izvod mijenja predznak; korijeni su približni, nisu intervalno certificirani. Pozitivan viskozitet i rani neto izvoz ne znače nepovratno smirivanje svakog paketa.

Materijalni Fourier–Galerkinovi pokusi daju komplementarnu provjeru. Na mreži 48×24×24, s 8192 čestica i T=4, skup P2 ima J>0, ali J−D<0 u svih 81 uzoraka pri svakoj testiranoj pozitivnoj viskoznosti; P1 gubi više energije. J je razmjena cijelog paketa s ostatkom fluida, ne izravan tok P1→P2. P1-ov rad tlaka povremeno je pozitivan. U T=8 pokusima pojas 2–3 raste u svih 81 uzoraka pri ν=.015; predznak J−D obrće se oko t=7.3–7.4 pri ν=.03 i 4.7–4.8 pri ν=.06. Pojas 3–4 raste u svim uzorcima. Prostorna/vremenska konvergencija nije zatvorena; nema tvrdnje o konačnoj brzini širenja ili R³ regularnosti.

Materijalni paketi koriste gradijentnu knjigovodstvenu formu J−D, a egzaktni nalaz izražava isti energetski zakon fizikalnim simetričnim stresom. Uspoređivati ih treba u paru: pripadajući granični tok s pripadajućim disipacijskim članom. Pojedinačni doprinosi tlaka i viskoznosti nisu sirovo zamjenjivi. T8 auditi i shear kontrola ne opravdavaju usvajanje empirijskog praga ili zatvorenog paketskog modela u Core.

### Zakrivljenost tlaka kroz cijeli materijalni paket

Novi main nalaz [FIELD-PRESSURE-CURVATURE-PATH](FIELD-PRESSURE-CURVATURE-PATH.md) izvodi točan identitet za dovoljno glatko polje. Za paket mase m, središte X, srednju brzinu U, r=x−X, v=u−U, C=mean(v⊗r), Q=mean(r⊗r) i unutarnju energiju K, materijalna kinematika daje Q′=C+Cᵀ. Tlačni unutarnji rad

    Wp = −∫V v·∇p = −∫V v·[∫₀¹ Hess p(X+s r) ds]r

jer je ∫V v=0. Središnja aproksimacija Wc=−m Hess p(X):C=−m/2 Hess p(X):Q′ razdvaja izotropni i devijatorski doprinos. Točan ostatak jest Wp−Wc=−∫V v·[∇p(x)−∇p(X)−Hess p(X)r], pa |Wp−Wc|≤√(2K)||∇p(x)−∇p(X)−Hess p(X)r||₂. Ako je Hess p Lipschitz s konstantom L po svim spojnicama, dodatno vrijedi |Wp−Wc|≤(L/2)√(2K∫V|r|⁴). Energija sama ne daje apriornu ogradu za L; predznak rada nije stalan. Tlačni rad Wp je unutarnji tlakni dio jednadžbe K′ u simetričnoj stresnoj formi, ne nova zatvorena dinamika paketa.

U četiri periodička Fourier–Galerkinova testa do T=2, s 8192 česticama u 128 početnih kocki, ν=.03, Simpsonova kvadratura duž spojnica središte–čestica napreduje znatno: u aktivnom post hoc skupu od 248 uzoraka predznak točno pogađa 168/248 središnja aproksimacija, 220/248 Simpson s 3 čvora i 248/248 Simpson s 5 čvorova na oba N48 i N64 pri dt=.025. Relativni zbroj apsolutnih pogrešaka prema zbroju |Wp| pada s 13.1995/13.1407 na .657285/.627429 pa .029050/.021965. To su skupne pogreške na odabranim uzorcima, ne najgora pogreška ni uniformna ograda.

Na N64, zbroj kumulativnog Wp kroz 128 paketa iznosi .0773288391, središnji dio 1.2542140515, ostatak −1.1768852124. U paketu 25: Wp=.01181324584, izotropni središnji dio −.04992038746, devijatorski +.34182645224, ostatak −.28009281894; petotočkasta kvadratura daje .01189318656. Identitet se zatvara do 3.5×10⁻¹⁶, a Cauchyjeva ograda ostatka prolazi na svim spremljenim uzorcima. To su aritmetičke provjere na istim podacima, ne neovisna PDE validacija. Prostorna, čestična i domenska konvergencija nisu zatvorene; tlak je nelokalan, a spojnice su trenutačni prostorni segmenti, ne putanje ili tlakni valovi.

Za Core je to mjerna dopuna materijalnom ugovoru: integrirati Hessian tlaka duž cijele spojnice i pratiti ostatak po volumenu, ali držati to odvojeno od scalarne Lyapunov funkcije i od tlaka definiranog samo u središtu paketa. Ne prenositi empirijsku kvadraturu u dokazni kanal.

## 9. Par čestica: deformacija i relativna energija

Glavni nalaz [FIELD-PAIR-DEFORMATION](FIELD-PAIR-DEFORMATION.md) daje točan kinematički identitet za dvije različite materijalne čestice u glatkom nestlačivom NS toku. Neka su r=x₂−x₁, v=u₂−u₁, ℓ=|r|, e=|v|²/2, q=e/ℓ² i σ=r·v/ℓ². Uz a=−δ∇p+νδΔu vrijedi r′=v, v′=a, ℓ′=σℓ, e′=v·a te

    q′=Pq+Vq−2σq,   σ′=2q−2σ²+Pσ+Vσ.

Ovdje je Pq=−v·δ∇p/ℓ², Vq=νv·δΔu/ℓ², Pσ=−r·δ∇p/ℓ² i Vσ=νr·δΔu/ℓ². Za e>0 vrijedi (log q)′=(log e)′−2σ; relativna energija e može padati dok usmjereni diferencijski gradijent q raste. q nije enstrofija ni cijeli gradijent, a e nije ukupna energija fluida. Ova relacija organizira parnu dinamiku, ali ne zatvara je iz samih ℓ,e,σ: tlak i viskoznost ovise o cijelom polju.

**Važan algebarski ispravak.** Pišući v=v∥r/ℓ+v⊥, vrijedi 2q−σ²=|v⊥|²/ℓ²≥0. Međutim 2q−2σ²=(|v⊥|²−v∥²)/ℓ² može biti negativno; ranija usmena tvrdnja da je potonji izraz nužno nenegativan bila je pogrešna. Kod je koristio ispravnu formulu; na završnom N48 zapisu član 2q−2σ² bio je negativan u 107 od 288 parova. Također ℓ″/ℓ=2q−σ²+Pσ+Vσ; samo čisti geometrijski poprečni doprinos 2q−σ² nužno je nenegativan.

Materijalno prosječno relativno gibanje u volumenu mase m izražava se kao K=(1/(4m))∫∫|u(x)−u(y)|²dxdy i jednako je Galilejevski invarijantnoj unutarnjoj energiji ½∫|u−U|². Memorija deformacije zadovoljava F′=(∇u)F, det F=1, G=FᵀF; Laplaceov operator povučen na početne koordinate ima oblik div_a(G⁻¹∇_a f̃). To je promjena koordinatnog zapisa, a ne nova viskoznost.

Periodički Galerkinov pilot (T=.8, 288 parova) na N48 slučajnom polju imao je globalnu energetsku pogrešku 4.17×10⁻¹¹, RMS Fourierove divergencije 2.35×10⁻¹⁶ i max|det F−1| 1.25×10⁻⁹. U paru 65 razmak ℓ smanjio se s .12 na .05482, e je pao 32.4 %, a q porastao 224.1 %; geometrijska kompresija na tom je intervalu nadjačala negativne kumulativne tlačne i viskozne doprinose. Jedan primjer ne dokazuje singularnost, konvergenciju ni rezultat na R³.

## 10. Kumulativni geometrijski budžet obnova

[FIELD-PAIR-RENEWAL](FIELD-PAIR-RENEWAL.md) zapisuje istu jednakost kao kumulativni budžet. Za pozitivan e vrijedi

    log[q(b)/q(a)] = log[e(b)/e(a)] − 2log[ℓ(b)/ℓ(a)].

Definirajmo C₊(T)=2∫₀ᵀmax(−σ,0)dt i C₋(T)=2∫₀ᵀmax(σ,0)dt. Tada je C₊−C₋=−2log[ℓ(T)/ℓ(0)], a C₊+C₋=2∫|σ|dt. Za n disjunktnih intervala s q(bᵢ)/q(aᵢ)≥γ>1 i 0<e(bᵢ)≤e(aᵢ) vrijedi

    n log γ + Σ log[e(aᵢ)/e(bᵢ)] ≤ Σ −2log[ℓ(bᵢ)/ℓ(aᵢ)] ≤ C₊(T).

To što se razmak na kraju vrati na početnu vrijednost ne ograničava raniju kompresiju. Za glatko polje vrijedi σ=nᵀ(∫₀¹S(x₁+sr)ds)n i C₊≤2∫||S||∞,op dt. Supremum po svim parovima povezan je s normom ||∇u||∞,op; konačan uzorak parova daje samo donju dijagnostičku procjenu tog supremuma. Iz globalne L² energetske bilance ne slijedi konačna ograda za C₊, pa Lipschitzov kriterij nastavka ostaje otvoren.

U pet potpunih nelinearnih periodičkih 3D proračuna (T=4, ν=.03, 288 parova, 81 vremenski uzorak) zabilježene su konačne obnove: 190 pragovnih prelazaka u random N48 i 247 u TG N48. U paru 180 TG slučaja omjeri lokalnih vrhova q bili su 1.45393 i 1.33591, dok su omjeri e iznosili .70520 i .39984. TG N48 imao je C₊(4)=2.02483182. Integrirani budžet i vremenski integrali numeričke su aproksimacije; pogreške log-identiteta nisu jednake za sve parove. Rezultati ne dokazuju beskonačno mnogo obnova ni singularnost.

Izvorne NPZ datoteke s parnim obnovama (27 MB) nalaze se u lokalnom arhivu SHA-256 `bb3c7215c8689d516a013ac7b6b4043bba7c5ba7bb5c604be6803d1e47623d0e`; u mainu su reprodukcijske skripte, audit, izvješće i sažeti identiteti datoteka. Ovdje nije pokrenut novi DNS niti su izvorni tragovi ponovno izvršeni. Potreban matematički most jest apriorna, uniformna ograda C₊ u istoj PDE klasi. Sljedeća numerička provjera treba obuhvatiti N64/96, kontrolu vremenskog koraka, više vrijednosti ν i zasebne početne obitelji.

## 11. Evolucija istezanja i neodređeni predznak tlaka

Najnoviji main nalaz [FIELD-PRESSURE-STRETCH-EVOLUTION](FIELD-PRESSURE-STRETCH-EVOLUTION.md) zatvara važnu rupu u pretpostavkama o predznaku. Za A=∇u, S=(A+Aᵀ)/2, Ω=(A−Aᵀ)/2, ω=curl u i H=Hess p vrijedi

    DₜA=−A²−H+νΔA,       Dₜω=Sω+νΔω,       Ωω=0.

Za istezno napajanje vrtložnosti J=ω·Sω produktno pravilo daje

    DₜJ=|Sω|²−ω·Hω+ν(2Δω·Sω+ω·ΔS).

Za I=∫J, Aₛ=∫|Sω|², Bₚ=−∫ω·Hω i V=∫(2Δω·Sω+ω·ΔS), periodički ili dovoljno brzo opadajući glatki tok zadovoljava I′=Aₛ+Bₚ+νV. Enstrofija Z=∫|ω|²/2 i P=∫|∇ω|² zadovoljavaju Z′=I−νP; globalna energija opada E′=−2νZ. Egzaktne jednadžbe ne daju fiksni negativni predznak ni Bₚ ni V.

U egzaktnim konačnim Fourier-poljem postoje oba predznaka: dva racionalno izračunana primjera daju Aₛ po jediničnom volumenu 60 i 56, a Bₚ 176/5 i −128/3. Autorov lokalizacijski argument s bezdivergencijskim kompaktnim poljem prenosi oba predznaka na glatke, konačnoenergijske početne podatke na R³; riječ je o argumentu za predznak funkcionala, ne o R³ DNS-u, kvantitativnoj procjeni vremena ni dokazu regularnosti. Neovisna recenzija tog prijenosa još nije obavljena.

Kratka periodička RK4 kampanja (T=.5, mreže N24–40) pokazuje smanjenje bilancnih defekata uz uparene prostorne/vremenske promjene, ali to nisu pogreške cijelog PDE rješenja. Sken od 160 polja dao je 84 pozitivna i 76 negativnih Bₚ; taj odabir nije reprezentativna statistika. Ispravna Core/teorijska posljedica jest da se tlakni i viskozni kanal ne smiju unaprijed označiti kao disipativni. Za q=I/(2Z) i b=(I−νP)/(2Z) slijedi

    q′=(Aₛ+Bₚ+νV)/(2Z)−2q²+νPq/Z,       Z′=2bZ.

Stoga treba tražiti apriornu ogradu ∫[b]₊dt za kontrolu gornjeg rasta Z; energetska ograda ∫Zdt sama je ne daje. U istom nizu treba voditi predznake i veličine istezanja, tlaka i viskoznosti te odvojiti točan cijeli volumen od pojedinačnih materijalnih sučelja.

Kod materijalnih paketa potpisi tlačne i viskozne pretvorbe na pojedinom sučelju ovise o odabranoj razdiobi i referentnoj konstanti tlaka; puni zatvoreni materijalni energetski zakon i ukupni zbroj preko svih sučelja ostaju neovisni o toj konstanti. Zato se pojedinačni sučelni tlakni član ne smije poistovjetiti s cijelim prostornim Bₚ, a pozitivan potpisani Cν predstavlja pretvorbu između srednje i unutarnje energije, ne negativnu disipaciju.

## 12. Kapacitet napajanja visokih frekvencija i promjena faza

Najnoviji main nalaz [FIELD-SCALE-FEEDING-CAPACITY](FIELD-SCALE-FEEDING-CAPACITY.md) ponovno analizira 24 spremljena periodička polja FT31-H (ν=.003, L=2π, t=8.8–9.5), 104 para polje/prag. Za l=P_<K u, h=P_≥K u, f=−P_≥K Leray(l·∇l), J=⟨h,f⟩, H=−⟨h,(h·∇)l⟩, G_h=||∇h||² i D=νG_h vrijedi

    E_h′=J+H−D.

Cauchy daje kapacitet samog izravnog izvora J≤||(-Δ)^(-1/2)f||₂√G_h i J≤||h||₂||f||₂. Prva ograda je oštra ako se f i G_h fiksiraju, ali ne ograničava nužno ukupni J+H: nelinearni H također ovisi o h. U svih 104 spremljenih presjeka izmjereni kapacitet prelazi D−H; na N48 omjer integriranog kapaciteta/D iznosi 4.57, 3.42, 3.47, 3.89 i 4.19 za K=4,8,12,16,20, dok iskorištenje J/kapacitet iznosi samo .082,.115,.171,.213,.226. To pokazuje raspoloživost trenutnog izvora u tim poljima, ne nužno održivu putanju ni univerzalno gašenje.

Kontrole koje zadržavaju modalne energije i G_h, a mijenjaju faze/polarizacije, daju J+H>D u 28/104 prirodnih presjeka, 79/104 nakon faznog preuređenja i 94/104 nakon faze i polarizacije. To su umjetno rekonstruirana stanja, ne putanje. U četiri završene uparene kratke evolucije (osam putanja, Δt=.4) fazno pojačan N48/K16 dotok počinje s omjerom prema disipaciji 2.0166, a završava .8977; najveći omjer repnih energija 1.1092 vraća se na .9993 na kraju. Pri N48/K12 krajnji omjer repnih energija jest .9541 uz oba testirana vremenska koraka, dok N32/K12 daje suprotan predznak omjera, 1.0927. Ukupna disipacija N48/K16 za faznu kontrolu (.0440248) manja je od one u prirodnoj kontroli (.0443018); kratkotrajno veći dotok nije povećao integriranu disipaciju. Prostorna konvergencija nije zatvorena, peta konfiguracija je nedovršena, a najveći K je blizu spektralnog reza.

Sljedeći analitički nedostatak je brzina promjene modalne orijentacije. Za a_k=|û(k)|, n_k=û(k)/a_k i û′=N̂−ν|k|²û vrijedi

    n_k′=(N̂−n_k Re(n_k*·N̂))/a_k.

Izravna toplinska disipacija mijenja amplitudu, ne normalizirani smjer; nelinearnost mijenja oboje. Potrebna je apriorna ograda održavanja i reorganizacije fazne korelacije kroz sve skale. Rezultati su periodički dijagnostički podaci, nisu R³ certifikat i ne dokazuju iscrpljenje sposobnosti reorganizacije. Reprodukcijski ZIP SHA-256 `0aa95f94640cf5d65e9e21220daca5bc8372b2e7bb7e16725ac51a22e501906b` nije u repozitoriju.

## 13. Normalizirani enstrofijski rast i dinamika obrata

Najnoviji nalaz [FIELD-NORMALIZED-RATE-TURN](FIELD-NORMALIZED-RATE-TURN.md) dopunjuje tlačno-vrtložnu bilancu vremenski skaliranim kriterijem. Neka su G=∫|ω|²=2Z, I=∫ω·Sω, P=∫|∇ω|², Q=∫|Δω|², a Aₛ, Bₚ i V definirani u prethodnom odjeljku. Diferenciranje pune jednadžbe vrtložnosti daje

G′=2(I−νP),   I′=Aₛ+Bₚ+νV,   P′=2R−2νQ,

R=Σⱼ∫∂ⱼω·[∂ⱼ(Sω)−(∂ⱼu·∇)ω]dx.

Za q_Z=I/G, κ=P/G i b=q_Z−νκ=G′/(2G) vrijedi

    q_Z′=(Aₛ+Bₚ+νV)/G−2bq_Z,
    κ′=2R/G−2νQ/G−2bκ,
    b′=(Aₛ+Bₚ+νV−2νR+2ν²Q)/G−2b².

Na prijelazu b=0 predznak b′ određuje puni brojnik; to nije zatvorena Riccatijeva ograda. Ako G>0 i κ>0, uvedimo χ_turn=q_Z/(νκ) i dτ=νκdt. Tada su χ_turn i τ nepromjenjivi pri NS skaliranju uz fiksni ν te

    d log G/dτ=2(χ_turn−1),   ∫[b]₊dt=∫[χ_turn−1]₊dτ.

Tražen je apriorni budžet pozitivnog viška χ_turn kroz viskozno vrijeme, ne samo opažanje jednog obrata. Spektralno, Q/G−κ²≥0 jest varijanca |k|² s težinama |ω̂(k)|²/G, a κ′=2(R/G−q_Zκ)−2ν(Q/G−κ²). Identitet razdvaja nelinearno preuređenje od viskozne spektralne selekcije; član −2q_Z² sam ne zatvara ogradu jer Aₛ/G sadrži i varijancu i poprečnu komponentu rastezanja.

Periodički Fourier–Galerkinovi testovi (T³, N24–40) daju ponovljive interpolirane točke obrata, ali nisu vremenski intervalni certifikati. N40 seed0, ν=.03: b prelazi −→+ pri .336131 i +→− pri 1.957381; pri prvom prijelazu q_Z=.1803815=νκ, q_Z′≈−.00323, a (νκ)′≈+.06610, pa b′≈−.06934. N40 seed17, ν=.035: pri drugom prijelazu q_Z≈.3287613 jača za .05751, ali νκ raste za .34647 i b se smanjuje (b′≈−.28906). Dakle relativna disipacija može okrenuti rast enstrofije i dok napajanje i dalje raste, no dva slučaja ne daju trajnu regulaciju. Uparen N32/N40 obrat oko 1.95739 i N40/N32 obrat oko .72267 blisko se podudaraju; repna energija, odsječeni modovi i vremenska trapezna kvadratura i dalje ograničavaju tumačenje.

**Različita uporaba slova q:** u [FIELD-PAIR-DEFORMATION](FIELD-PAIR-DEFORMATION.md) q=e/ℓ² ima dimenziju vremena⁻² i mjeri relativni parni gradijent. Ovdje je q_Z=I/G brzina istezanja enstrofije s dimenzijom vremena⁻¹. To nisu iste veličine i u Coreu ih treba označiti odvojeno.

## 14. Što još treba dovršiti u Coreu i teoriji

1. Uvesti zaseban materijalni ugovor s oznakama, putanjom, unutarnjom energijom, punim fizikalnim stresom i površinskom bilancom; tlačni Hessianov linijski integral i njegov puni ostatak ostaju odvojeni mjerljivi članovi.
2. Za filtrirani paket pratiti putanju X′=ū(X,t), promjenjivu skalu ℓ i rezidual r, zatim usporediti s istom materijalnom oznakom i omeđiti prostornu/kvadraturnu pogrešku.
3. Ugraditi parni log-identitet i C₊/C₋ samo kao dijagnostičku knjigu s intervalnim ulazima; konačan uzorak parova ne smije se tretirati kao ograda norme ||∇u||∞.
4. Zatvoriti apriornu ogradu pozitivne kompresijske varijacije C₊ ili dokazati odgovarajući Lipschitz-nastavak iz dopuštenih podataka; ne zaključivati konačnost iz globalne L² bilance.
5. Uvesti zaseban potpisani proračun Aₛ, Bₚ i νV te potražiti apriornu ogradu ∫[b]₊dt; egzaktni R³ protuprimjeri isključuju pretpostavku da je tlak uvijek povoljan.
6. Uskladiti miješani enstrofijski tok FT31-J/K s energetskim tokom; ne poistovjećivati Jmixed, filtarski J i materijalni Q.
7. Za spektralni rep dodati fazno/modalni mjerni ugovor koji čuva modalne energije i bilježi J, H, D; izvesti intervalnu ogradu brzine promjene n_k kroz sve skale, odvojiti promjenu faze od amplitude i provjeriti N/dt/domenu.
8. Za enstrofijski obrat pratiti q_Z, κ, b, χ_turn i τ odvojeno od parnog q; intervalno omeđiti članove Aₛ, Bₚ, V, R, Q i integral [χ_turn−1]₊dτ. Uzorkovani obrat ne klasificirati kao konačan korijen.
9. Zatvoriti vremensku PDE provenijenciju panelnih M², F, g1 ograda i zasebno dokazati neperiodički ostatak na R³.

**Zaključak:** Core dobiva dodatni racionalni Cauchy–Lyapunov budžet za već prihvaćene panele. Novi točni identiteti poboljšavaju evidenciju lokalne i materijalne energije, a negativne kontrole pokazuju da povratni tok i promjena normalizacije ostaju živi mehanizmi. Kod još ne provjerava prostorne materijalne oznake ni PDE provenijenciju panela. Nijedan rezultat ne zatvara globalnu regularnost proizvoljnog glatkog ulaza na R³; status ostaje **UNKNOWN**.

**Napomena o notaciji za Core:** izvorni nalaz koristi simbol χ za omjer q_Z/(νκ), dok Core već koristi χˢ za kritične funkcijske norme. U provedbenom kodu treba pisati χ_turn za bezdimenzijski omjer, a χˢ ostaviti za Sobolevove norme.

