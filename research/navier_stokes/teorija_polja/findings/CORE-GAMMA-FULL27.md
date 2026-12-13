# GAMMA-FULL27 — puni periodički lokalni rast, s neodrezanim rezidualom
13.12.2026. Nastavak PROP25/SUPPORT26. Fiksni normirani T³=[0,2π]³, bez vanjske sile, nulta sredina, realno solenoidalno polje. Isti početni podatak TURN24 i ν=307194167423129/40651259904000000. Nema novog native Core izvršavanja, R³ OPEN. Fizičke jedinice podrazumijevaju odabranu jedinicu duljine; H¹ je normirana nedimenzionalna norma.

## 1. Eksplicitna lokalna egzistencija bez fiksnog reza
N(a,b)=-P_Leray[(a·∇)b]. Za simetrične konačne Galerkinove aproksimacije definiraj A(t)=Σ_k exp(r(t)|k|₁)|û_k|₂ i D(t)=Σ_k |k|₁ exp(r(t)|k|₁)|û_k|₂. Subaditivnost |k|₁, kontrakcija Lerayeve projekcije i procjena konvolucije daju gornju Dini derivaciju A'≤(A+r')D; viskoznost doprinosi nepozitivno. U kodu r0=1/10 i A0=Σ |û_k(0)|₁/(1−r0|k|₁) ≥ A(0), budući da r0|k|₁<1 za početni nosač i exp(x)≤1/(1−x). Izaberi r(t)=r0−2A0 t. Prvi prolaz ili skalarska usporedba daje A≤A0 dok je r>0. Ograda ne ovisi o Galerkinovu rezu. Na [0,h] s r≥r0/2 eksponencijalni rep i Fourierova jednadžba daju uniformne prostorne Soboljevljeve norme svih fiksnih redova i vremensku ekvikontinuiranost svakog moda. Dijagonalna kompaktna podsekvenca konvergira u C_t H^s za svaki fiksni s (uniformno mali rep), pa se konvolucija i linearni član prenose u punu jednadžbu. Dobiva se glatko rješenje i standardna energetska razlika daje jedinstvenost među glatkim rješenjima. Vrijedi ||u||∞≤A0, ||∇u||∞,F≤2A0/r0 i ||u||₂≤||u0||₂. Ovo je eksplicitan lokalni argument za periodički trigonometrijski podatak, ne globalna egzistencija.

## 2. Referenca s generiranim modovima i puni H¹ rezidual
Iz punog neodrezanog operatora egzaktno računamo f=u'(0), g=u''(0), j=u'''(0). Referenca p=u0+t f+t²g/2+t³j/6 sadrži 12, 56, 204, 492 moda po koeficijentu. Definiraj R=p_t−N(p,p)−νΔp=Σ_{i=0}^6 R_i t^i. Konvolucija je bez odrezivanja (dva disjunktna dijela postojećeg PROP25 konvolucijskog koda zajedno pokrivaju cijeli nosač); R0=R1=R2=0 egzaktno. Nosači R3..R6 imaju 960,1586,2524,3730 nenultih modova. Gornje H¹ norme koeficijenata, približno: 231.6137313,126.0949615,141.2053674,189.8968349. Sve odluke razlomcima, kvadratni korijeni zaokruženi prema gore na 10^-22.
Za e=u−p vrijedi e_t=νΔe−P_Leray[(u·∇)e+(e·∇)p]−R. L² i gradijentna energetska bilanca, integracija transporta i Cauchy daju d||e||_{H¹}/dt≤G||e||_{H¹}+||R||_{H¹}, G=2A0/r0+sup||∇p||∞,F+sup||∇²p||∞,F (p-ove norme omeđene apsolutnim Fourierovim momentima). U gradijentnoj bilanci dodatni članovi su (∂_i u·∇)e, (∂_i e·∇)p i (e·∇)∂_i p; posljednji se apsorbira u G preko 2ab≤a²+b². Viskoznost ne povećava pogrešku. Kako e(0)=0, ako hG<1 i Rbar=Σ_{i=3}^6 ||R_i||_{H¹,upper} h^(i−3), dobivamo ||e(t)||_{H¹}≤E4 t⁴ na cijelom [0,h], E4=Rbar/[4(1−Gh)], iz Grönwalla i exp(Gh)≤1/(1−Gh). Nema Galerkinova odrezivanja reziduala ili resetiranja pogreške.

## 3. Certifikacija predznaka relativne koncentracije
K=2, V=I na srednje-nultom T³, W=clip((|k|²−4)/12,0,1), B(z)=||z||²/2, F(z)=<z,Wz>/2, q=F/B. Neka U,P,P1 omeđuju ||u||₂, ||p||₂, ||p||_{H¹}, Pgrad omeđuje ||∇p||∞,F. d4=(U+P)E4/2. Ako B(p)≥b_p>0 i b=b_p−d4 h⁴>0, onda |B(u)−B(p)|≤d4 t⁴ i |q(u)−q(p)|≤d4 t⁴/b iz ||W−q(p)I||≤1.
Za stvarni NS funkcional stope q'_NS(z)=[<(W−qI)z,N(z)>−ν<∇(W−qI)z,∇z>]/B(z). Ugrad=P1+E4 h⁴, Nu=A0 Ugrad, Np≥sup||N(p)||₂, rateP=(P Np+νP1²)/b_p. ||N(u)−N(p)||₂≤(A0+Pgrad)E4 t⁴. Razlika dvaju brojnikā i nazivnika stoga daje |q'_NS(u)−q'_NS(p)|≤C4 t⁴, gdje
C4=[E4 Nu+P(A0+Pgrad)E4+(d4/b) U Nu+ν((Ugrad+P1)E4+(d4/b)Ugrad²)+rateP d4]/b.
Stvarna derivacija q(p(t)) razlikuje se od q'_NS(p) za doprinos reziduala ≤C3 t³, C3=P Rbar/b_p. Iz egzaktnih polinoma F_p,B_p definiraj H=F'_p B_p−F_p B'_p. Ako H0>0 i Hslope=H1−Σ_{i≥2}|H_i|h^(i−1)>0, uz Bmax=P²/2, slijedi na cijelom [0,h]:
q'_NS(u(t))≥H0/Bmax² + t[Hslope/Bmax²−C3 h²−C4 h³].
Pozitivan koeficijent i konstanta strogo certificiraju kontinuirani rast. Izravna krajnja kontrola q(u(h))−q(u0)≥q(p(h))−q(u0)−(d4/b)h⁴ je dodatni egzaktni test.

## 4. Izvršeni rezultati
A0≈12.96130952381. Za h=.001 r≥.07407738, G≤363.215 (prema gore), Gh<1, B(u)≥1.85924, E_H¹≤9.099e−11, q pogreška ≤9.444e−11. Iz točnog racionalnog pozitivnog donjeg koeficijenta dobivamo konzervativno za cijeli interval:
q'(t) ≥ 2.97e−7 + 1.508 t > 0, 0≤t≤.001.
| h | gornja H¹ pogreška (približno) | donja ograda prirasta q (približno) | cijeli interval rast |
|---:|---:|---:|---|
| .00001 | 5.811455e−19 | 7.8920005e−11 | PASS |
| .0001 | 6.008637e−15 | 7.6222524e−9 | PASS |
| .0002 | 9.990518e−14 | 3.0428718e−8 | PASS |
| .001 | 9.098032e−11 | 7.5936985e−7 | PASS |
Decimalni prikaz približan; odluke koriste racionalne gornje/donje granice iz JSON-a. Sve četiri provjere su isti podatak, ne neovisni slučajevi. PROP25 za odrezani sustav 124 moda dokazao je pad nakon obrata do .0002; ovdje za puni periodički problem na istom podatku imamo strogi rast na [0,.001]. To je jača negativna kontrola prijenosa odrezane dinamike od same razlike q''(0). Nije dokaz singularnosti, eventualnog gašenja ili univerzalne regularnosti.

## 5. Reprodukcija, granice i nastavak
python full27.py u evidence/CORE-GAMMA-FULL27; koristi postojeće PROP25, INTERVAL23, TURN24 candidate.json. Standardna biblioteka, bez DNS ili native Core. Lokalno izvršeno; skripta blob 3992afd42a744031e298457b40830ad1ff7d8c99, SHA256 30452b778a67072ec093d53ff73fbbb747a799ddf1ba1e67cfc98da20795df3a; full27_results.json SHA256 c1828723539c3a7a25263cdd4011f3c2b92d05463bd3f1cfaa2e1f93d89c3e5b. Rezultati regenerabilni. Nema vanjske stručne provjere. Ovaj dokaz upotrebljava eksplicitnu analitičku ogradu lokalne egzistencije i puni periodički rezidual, ali nema R³ adaptera niti dugog vremena. Sljedeća obveza: koraci sa zadržanim punim H¹ rezidualom i kontrolom analitičke norme / obnovom referentnog polja bez resetiranja pogreške, zatim certificirati stvarni obrat i obnovu za puni periodički problem. Za R³ treba zaseban integrabilni Fourierov dokaz i podatak, bez identifikacije diskretnih i kontinuiranih normi. Ne postoji potvrđena jednolika ograda za proizvoljan podatak. PDF nije izmijenjen u ovom ciklusu.
