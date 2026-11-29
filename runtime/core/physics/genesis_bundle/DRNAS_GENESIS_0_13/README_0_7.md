# DRNAS GENESIS 0.7.0 — generiranje akcija i pokušaj opovrgavanja

Izvršni razvojni prototip, nastavak verzije 0.6. Sve prethodne jezgre, katalozi, pokusi i certifikati sačuvani su (README_0_6.md). Novi backend `action` autonomno pretražuje ograničenu klasu lokalnih akcija. To nije opći generator svih fizikalnih teorija niti integracija s C++ CORE-om na GitHubu.

## Pokretanje

Python 3, SymPy 1.14.0 i NumPy 2.3.5. Nakon instalacije ovisnosti rad je offline.

```sh
python -m pip install -r requirements.txt
python run_all.py action examples_0_7/reentrant.json --seconds 60 --budget 10000 > moj_rezultat.json
python audit_action.py examples_0_7/reentrant.json moj_rezultat.json
python run_all.py action examples_0_7/reentrant.json --seconds 60 --budget 10000 --audit moj_rezultat.json
```

`audit_action.py` provjerava potpunu pretragu koeficijenata i sve točne kontraprimjere neovisnim racionalnim Taylorovim jetovima, bez SymPy i NumPy. Ne certificira numerički panel, svaki tekstualni opis ni opći simbolički teorem. `--audit` ponavlja cijeli izračun s istim bibliotekama i provjerava jednakost JSON zapisa (osim trajanja; numerički dio može se razlikovati na drugoj platformi). Obje provjere zahtijevaju potpuni rezultat. Ne koristiti Python -O jer checker koristi assert. Vanjski vremenski limit u run_all uključuje rad i provjeru, pojedina simbolička operacija može prijeći interni limit. Budget broji generirane koeficijentne kombinacije, ne sve operacije.

## Zadatak i matematički model

Dva realna skalara u ravnom prostor-vremenu, signatura (+,-,-,-), prirodne jedinice. U 3+1, za kanonsku dimenziju polja 1, definiramo X=(∂phi)^2/Λ^4, Y=(∂chi)^2/Λ^4, Z=∂phi·∂chi/Λ^4; S=X+Y, D=XY-Z². Lagrangeova gustoća je Λ^4 puta bezdimenzijski L u kodu. Izračun nehomogenih pozadina koristi 1+1 redukciju i normalizirane gradijente (u,v,p,q)=(phi_t,chi_t,phi_x,chi_x)/Λ². To je klasičan matematički model, ne empirijski poznata interakcija. Λ je proizvoljna skala; 0≤S≤1 nije utvrđena domena valjanosti EFT-a.

Odabrani cilj i pravila zadani su od autora prototipa: O(2) simetrija u prostoru polja, shift simetrija, invarijante S,D, težine 1,2, monomi težine 2–4, kanonski član S/2. Kandidat mora na homogenoj pozadini zadržati L=S/2, imati jedan luminalni i drugi promjenjivi mod, s točnim povratkom drugog moda na c pri nekoj unutarnjoj vrijednosti S, te 1/2≤v²/c²≤1 na 0≤S≤1. Konkretni koeficijenti i mjesto povratka nisu zadani pretrazi.

Automat generira 7 monoma, nalazi nulprostor linearnog ograničenja D=0 (4 slobodna monoma D, SD, S²D, D²), enumerira koeficijente u {-4,...,4}/4. Generirano je 6560 nenultih kombinacija; 6552 daju nenulti linearni odziv, 9 imaju traženi unutarnji dvostruki korijen i svih 9 zadovoljava homogenu granicu. Odabir najjednostavnije akcije prema L1 normi koeficijenata, potom leksikografski:

L = S/2 - D(1-2S)²/4.

Za cijelu prihvaćenu obitelj L=S/2+f(S)D+dD², f=-(S-1/2)² i d=-1,-3/4,...,1. Na homogenoj pozadini K=I, B=0, G=I+2f(S) [[v²,-uv],[-uv,u²]]. Stoga c_parallel²=1, c_perp²=1+2S f(S). Lokalni minimum prije povratka na c pri S=1/6 ima c_perp²=26/27; povratak S=1/2; globalni minimum na [0,1] iznosi 1/2 pri S=1. To je simbolički provjereno iz punog Hessiana akcije. Euler–Lagrangeove jednadžbe ∂t J_t+∂x J_x=0 izvedene su iz akcije i uspoređene s glavnim simbolom; rezultati uključuju eksplicitne struje i jednadžbe.

## Kontraprimjer — svih 9 kandidata odbijeno prema zahtjevu globalno subluminalnog širenja

Točan racionalni gradijent (u,v,p,q)=(1/2,0,0,1/16) ima sumu kvadrata 65/256<1 i pozitivne matrice K,G. Za odabranu akciju P(λ)=det(K λ²-B λ-G) gdje je λ=ω/k u jedinicama c. P(1)=-53551875/274877906944<0; P(λ)→+∞ za λ→+∞. Teorem međuvrijednosti daje realnu karakteristiku λ>1. Numerički λ≈1.00246820062. Ovaj zaključak ne zahtijeva numeričke korijene. Svih devet koeficijenata d ima točan kontraprimjer; zasebni Fraction checker ih potvrđuje.

Opća analitička opservacija za f(S)=-a(S-r)², a>0: uvedimo nul-gradijente alpha=U+P, beta=U-P, rotirajmo beta na (b,0), alpha=(A,T). Tada S=bA, D=-b²T²/4. Determinanta Hessiana L po alpha je

3 a b^6 T² [d b² T² - 2a(bA-r)²]/8.

Za b≠0, bA≠r i bilo koji konačan d, dovoljno mali nenulti T daje negativnu determinantu. Možemo odabrati unutarnju homogenu pozadinu s pozitivnim K,G te ostati u njenoj okolini (pozitivnost je otvoren uvjet). Hessian u nul-smjeru je, do pozitivnog faktora, glavni simbol na jednoj od svjetlosnih karakteristika. Negativna determinanta i pozitivan K dokazuju postojanje karakteristike izvan Minkowskijeva svjetlosnog stošca. Opstrukcija vrijedi unutar ove klase akcija i kriterija, ne dokazuje opću nedosljednost superluminalnih EFT-ova. Simbolička identičnost formule provjerena u kodu. Šira fizikalna interpretacija i moguća UV kompletacija nisu istražene.

Numerički panel od 512 slučajnih 1+1 konstantnih gradijenata u normaliziranoj kugli, sjeme 270607: 389 pozitivnih K,G i realnih karakteristika; svih 389 ima barem jednu |λ|>1+1e-8; 123 ne zadovoljavaju zahtjev pozitivnih K,G. Najveći |λ| među pozitivnima 1.4907975663 (nije dokazana globalna granica). Jednostavnija, ručno odabrana kontrola L=S/2-D/4 daje 512/512 pozitivnih K,G i brzina ≤c uz toleranciju 1e-8 na istim pozadinama, ali nema traženi povratak na c. Kontrola nije novo otkriće. Broj uzoraka i domena ne znače empirijski dokaz.

## Provenijencija i ograničenja

- Razvojni test, bez CDCL-a. Cilj, invarijante i pravila pretrage postavio je autor, program bira koeficijente i izračunava provjere. Ne razumije prirodni jezik izravno i ne istražuje samostalno literaturu.
- Prva verzija neovisnog checkera pogrešno je indeksirala transponirani mješoviti Hessian; nakon ispravka prošla je cijeli grid i 9/9 egzaktnih kontraprimjera te 4/4 racionalne homogene kontrole. Krivotvoreni determinant, izmijenjeni koeficijent, lažni status i izmijenjeni hash odbijeni su. `audit_0_7.log` bilježi završni rezultat.
- Srodni determinantni kinetički članovi koji nestaju na homogenoj pozadini, ali djeluju na perturbacije, poznati su u multifield DBI teorijama. Langlois et al., Phys. Rev. D 78, 063523 (2008), https://doi.org/10.1103/PhysRevD.78.063523; Longden, Phys. Rev. D 95, 023511 (2017), https://doi.org/10.1103/PhysRevD.95.023511. Ograničeno pretraživanje literature nije utvrdilo svjetsku novost odabranog polinoma ili opstrukcije. Ne tvrdimo da smo pronašli novi fizikalni zakon.
- Numerički panel i točni kontraprimjeri nalaze se u results_0_7.json. Statični SHA256 novih datoteka nalaze se u release_hashes_0_7.json. Zasebni audit ne dokazuje sve pretpostavke teorije, kvantnu stabilnost, globalnu dobro postavljenost, renormalizaciju ili eksperimentalnu valjanost.
- Sljedeći korak: proširiti katalog akcija, uvesti sustavno generiranje novih f(S,D) uz analitičke uvjete kauzalnosti i pozitivnosti te odvojene generatore kontraprimjera. Novi backend je i dalje zaseban od ranijih grafova operatora; nema automatskog učenja kriterija iz neuspjeha.
