# CORE-FLUID03 — neovisna revizija Picardovih majoranti i oštra lema ponovnog napajanja
11.12.2026. | nastavak FT31 i #366, bez promjene runtimea ili rasporeda. R³ opći problem UNKNOWN.

## Izvori i status
Glavna grana pri provjeri 74e24c928bc785fda87c10d1a2775b208453f6c6. PR #366, head 16c5d9c100ee0c61b04aad11f9f371612821133d, run 48789619221, job 149999523400 SUCCESS. Pročitani izvorni r3_picard.py, lemma_search.py, CORE-FLUID03.md, ns_residual.py, ns_residual_contract.py i ns_residual_audit.py. U logu A=.2, nu=.08, redovi 0/1/2 pokrivaju 89/2560,39/512,127/1280, red 3 pokriva T=.1 uz X<=.016671202703925. 8 dokazanih i 3 opovrgnute afine implikacije, 1 PENDING; obitelj n=5, odabir odd ostaje PENDING. PR #365 zaseban (e257e3e16fa4d51113b649064ebe1e0bf7b4817d), ne mijenja se. FT31-CRITICAL-RENEWAL-BUDGET u mainu pregledan. Nije ponovljen DNS, nije rerun #366; ovaj audit ne tvrdi da je native Core ponovno izvršen.

## A. Oštra opća konačna lema
Pretpostavke: a_i,b_i,h_i,d_i>=0; q_i potpisan; a_i=a_(i-1)+q_i-h_i, b_i=b_(i-1)-q_i-d_i. E0=a0+b0, E_i=E_(i-1)-h_i-d_i<=E0. Za svaki maksimalni neprekinuti odabrani blok [r,s], sum q=b_(r-1)-b_s-sum d<=b_(r-1)<=E0. Ako je odabrani skup unija m blokova, sum q<=m E0; ako prvi počinje u 1, oštrija ograda je b0+(m-1)E0. Obje su oštre: bez gubitaka prije svakog bloka prenesi svu dostupnu energiju u b, zatim u bloku iz b u a; ako prvi blok počinje u 1, prvi put prenesi samo b0. Između blokova postoji barem jedan neodabrani korak za povrat. Za n=5, odd: q1+q3+q5<=2a0+3b0<=3E0. Eksplicitni protuprimjer C=2: (a0,b0)=(0,1), q=(1,-1,1,-1,1), h=d=0, stanja (1,0),(0,1),(1,0),(0,1),(1,0), odabrani zbroj 3. Time je oštar cijeli C=3 dokazan analitički, ne tvrdi se nova native Core oznaka. Lema vrijedi za proizvoljan konačni n i izbor, ne samo 3/5. Jedinice svih veličina su energija; m bezdimenzionalan. Fizikalna granica: ponovljeni transfer može reciklirati energiju; sama energija ne daje broj blokova niti kritičnu PDE ogradu. Protuprimjer je model bilance, ne NS putanja.
Neovisni egzaktni DP audit: n=3,5, a0,b0=0,1,2,3, sve neprazne maske; 608 kombinacija, 250272 tranzicija cijelih stanja, maksimalna vrijednost jednaka analitičkoj ogradi svaki put. Integer DP je dodatna kontrola, ne zamjena općeg dokaza.

## B. Kutno-radijalno pooštrenje punih R³ majoranti
Ista obitelj kao #366: u0=A sum curl(a_i exp(-|x-c_i|²/(2 sigma_i²))), centri (0,0,0),(1,0,0),(0,1,1), jedinične osi e1,e2,e3, sigma=1,1,3/2. Fourier unaprijed normiran (2pi)^(-3). chi^j(v)=int |k|^j |vhat(k)|dk. Jedinice A i nu: L²/T; chi^j: L^(1-j)/T. Toplinski propagator kontrahira norme. Za svaku komponentu, radijalna Gaussova mjera: E_sphere sin(theta)=pi/4, pa chi^j(p0(t))<= A sum |a_i| sigma_i^(-j-1) E[|Z|^(j+1) sin(theta)], Z standardni 3D Gauss. To je trokutna ograda zbroja, ne pretpostavka da se pojedine komponente ne preklapaju. Toplinski faktor <=1, bez periodizacije ili rezanja frekvencija. Egzaktni kombinirani momenti k>=1: k=2m: (pi/4)(2m+1)!!; k=2m+1: 2^m(m+1)! sqrt(pi/2). Upotreba pi<22/7 i racionalnog korijena prema gore. Za parne k je dovoljno 11/14*(2m+1)!!, za neparne 2^m(m+1)! sqrt_upper(11/7). Ne tvrdi se da je ovo novo u literaturi.

B(v,w)=P div(v tensor w). Kontrakcija Lerayevog projektora i binomni razvoj daju chi^j(B)<=sum_{i=0}^{j+1} binom(j+1,i) chi^i(v) chi^(j+1-i)(w) za cijeli j>=-1. Toplinski iterati p_n=p0-Duhamel B(p_(n-1),p_(n-1)); d_n=p_n-p_(n-1). d_(n+1)=-Duhamel[B(p_(n-1),d_n)+B(d_n,p_(n-1))+B(d_n,d_n)]. Puni rezidual R_n=B(p_n,p_n)-B(p_(n-1),p_(n-1)), bez cutoffa. Pozitivni normni polinomi iz Duhamelove rekurzije opravdani indukcijom; gornja ograda F_n počinje s t^n. Izvorni #366 smjer valjan za ovu glatku obitelj; native skalarni checker sam ne provjerava ovaj PDE prijenos.

Za X=chi^-1(u-p), D=chi^1(u-p), M=chi^0(p), F=chi^-1(R), X'+nu D<=XD+2M sqrt(XD)+F. Ako X<=b<(1-delta)nu, Young daje X'+delta nu D<=M²X/((1-delta)nu-b)+F. Na svakom intervalu s početnom pogreškom x, A_i=int M²/((1-delta)nu-b), f_i=int F, U_i>=exp(A_i)(x+f_i), U_i<b: argument prvog dodira daje X<=U_i na cijelom intervalu. X0=0, referenca kontinuirana; bez resetiranja. Sumom disipacije int D<=(sum A_i U_i+f_i)/(nu min delta). Uz integrabilnu chi^1(p) dobiva se int ||grad u||inf<infty na certificiranom prefiksu; standardna H^s energija s>5/2 daje lokalni nastavak glatkog rješenja. Nema globalnog dokaza za proizvoljan ulaz.

## C. Neovisna racionalna evaluacija
Python Fraction, polinomi u fizičkom vremenu, nema presavijanja stupnjeva ni Core importa. Fiksni koraci .002/.001, odabir najmanjeg valjanog U među tri delta i šest barijera; Core prioritizira delta i adaptivne korake, zato brojevi nisu identični. Eksponencijal prema gore: a zaokružen na 1e-14 prema gore, a<=1/2, zbroj 0..14 plus geometrijski ostatak a^15/15!/(1-a/16). Svaki interval strogo provjerava U<b<(1-delta)nu i nema rupa. 29 evaluacija, iste geometrije/nu=.08/A=.2; 27 kombinacija red 2,3,4 × T=.1,.15,.2 × tri majorante, dodatne dvije fine kontrole. Nije nezavisna DNS validacija.

| majoranta | red | korak | cilj T | pokrivenost | X gornja na kraju |
|---|---:|---:|---:|---:|---:|
| izvorni momenti | 2 | .002 | .1 | .1 | .02227902094 |
| izvorni momenti | 4 | .002 | .2 | .128 | .04044038518 |
| kut pi/4, stari radijalni momenti | 4 | .002 | .2 | .174 | .06066059186 |
| kut i egzaktni radijalni momenti | 2 | .002 | .1 | .1 | .004174490809 |
| kut i egzaktni radijalni momenti | 3 | .002 | .15 | .15 | .01104007762 |
| kut i egzaktni radijalni momenti | 4 | .002 | .15 | .15 | .006218128495 |
| kut i egzaktni radijalni momenti | 4 | .002 | .2 | .184 | .05844873247 |
| kut i egzaktni radijalni momenti | 4 | .001 | .2 | .185 | .06130453147 |

Isti komparator/red/korak: .128->.184, +43.75% pokrivenosti. T=.15 cijeli pokriven, int gradijent gornja 101883595777607/12500000000000 za red4, .002. T=.2 nije pokriven ni finijim korakom. Krajnje ograde različitih prefiksa nisu međusobno usporedive kao iste pogreške. Ne radi se o izmjerenoj DNS pogrešci. Pooštrenje nije tvrdnja o singularnosti ili njenoj odsutnosti izvan pokrivenog prefiksa.

## D. Reprodukcija i nastavak
Lokalni ZIP DRNAS_CORE_FLUID03_audit.zip SHA256 3d3aac6f673ce7f91a346b82c1a72e59d58e1d2e02aae07eebb968805eca43e3, 42413 bytes, CRC PASS. audit.py SHA256 5593823b5de029da43d8099494e34c0ad63487ed953848420a8e37702e17dbcf; results.json SHA256 40f862a31543e0f616b92226d159168f3830b86a83744b0462777ad19003db23. Lokalni paket s racionalnim redovima svih segmenata, binarni upload u GitHub nije izvršen. Ne mijenjati paralelni #366; uputiti mu nalaz. Sljedeće: zadržati toplinsko prigušenje u vremenski ovisnim Gaussovim normama i integrirati pozitivne majorante segmentno uz puni rezidual; provjeriti .2 prije viših redova. Zasebna periodička DNS validacija iste geometrije i domena još nije izvršena. Nema novih simulacija niti univerzalne kritične ograde. Opći R³ UNKNOWN.
