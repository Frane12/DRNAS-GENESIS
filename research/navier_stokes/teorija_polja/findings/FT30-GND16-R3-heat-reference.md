# FT30-GND16 — neperiodički Gaussov odziv na R³
11.12.2026. | nastavak GND15. Analitička ograda punog neforsiranog NS na R³ uz lokalno egzaktni racionalni račun za dva mala amplitudna podatka; odvojene periodičke numeričke kontrole. Globalna regularnost R³ UNKNOWN.

## 1. Podatak i puni rezidual bez periodizacije
U cijelom R³ neka U=curl(sum_j a_j exp(-|x-c_j|²/(2σ_j²))). GND15 parametri (σ,c,a)=(.65,(-.5,0,.2),(0,0,1)),(.75,(.4,.3,-.2),(1,0,.3)),(.85,(0,-.4,.5),(.2,1,0)). u0=A U, A>0. ν=.08, ℓ=.3, X0=(.2,.1,.3). Neforsirani nestlačivi NS, u je glatko rješenje dok postoji ili Leray–Hopfovo rješenje s energetskom nejednakošću. X'=Gℓ*u(X), q(t)=|curl(Gℓ*u)(X)|, T_1%=inf{t≥0: |q(t)-q(0)|≥q(0)/100}. Filtar i putanja su filtrirani, ne nefiltrirana materijalna putanja.

Referenca p=A exp(νtΔ)U, egzaktna toplinska evolucija, nije NS linearizacija koja zanemaruje nelinearnost u dokazu. Puni rezidual R=p_t-νΔp+P((p·∇)p)=P((p·∇)p), P puni Lerayev projektor na R³ (L² kontrakcija). Nema odrezivanja, periodizacije ili rubnog člana. Za gσ=exp(-|x|²/(2σ²)), ||∇gσ||₂=√(3/2)π^(3/4)√σ<4 kad σ<1. ||Hess gσ||∞,F≤(√3+2/e)/σ²<8 za sve tri σ≥.65. Sum |a_j|<4. Stoga ||U||₂<16, ||∇U||∞,F<32. Toplinski semigroup je kontraktivan u L² i L∞ normi gradijenta; ||p||₂≤16A, ||∇p||∞,F≤32A, ||R||₂≤512 A². Iz relativne energetske nejednakosti (GND09-R/GND15, uz glatki brzo opadajući solenoidalni test p):
||u(t)-p(t)||₂≤r=512 A² t exp(32At)≤512 A²t/(1-32At) ako 32At<1.
Slaba energetska verzija slijedi standardnim testiranjem slabog rješenja s p i skalarnom usporedbom; ne tvrdi se da je u globalno glatko.

Za ℓ=.3, C0=(4πℓ²)^(-3/4)<1, C1=C0/ℓ<10/3. Energetska nejednakost daje ||u||₂≤16A; |X-X0|≤16At. Koristimo fiksnu referentnu točku X0, ne pretpostavljamo da je X konstantan. ||∇curl(Gℓ*p)||∞,F≤√2 ||Hess Gℓ||₂,F ||p||₂; ||Hess Gℓ||₂,F=√15 C0/(2ℓ²); zato je konstanta <32*16A=512A. Usporedbom stvarne putanje i fiksne referentne točke:
|q(t)/A-Q(t)|≤ε_A(t)=(10/3)512 A t/(1-32At)+8192 A t,
Q(t)=|curl(Gℓ*exp(νtΔ)U)(X0)|. Sve norme L² su nenormirane na R³. Ova ograda zadržava nelinearnost i puni nelokalni tlak kroz Lerayev projektor, ne treba eksplicitno izračunati tlak. Konzervativna je reda A nakon dijeljenja s A, nije praktična za proizvoljne amplitude.

## 2. Egzaktni racionalni račun praga
Za d_j=X0-c_j, W_j=σ_j²+2νt+ℓ², Q=norm(sum_j (σ_j²/W_j)^(3/2) exp(-|d_j|²/(2W_j)) [(d_j(d_j·a_j)-a_j|d_j|²)/W_j²+2 a_j/W_j]). Formula iz curl curl potencijala i Gaussove konvolucije. Q(0)∈[2.81282377855646,2.8128237785569] (točni racionalni krajevi u cert.json). Provjerivač cert.py: Fraction aritmetika i zaokruživanje prema van na mrežu 10^-14 za sve operacije; sqrt preko integer isqrt, eksponencijalna ograda recipročnim pozitivnim Taylorovim redom do 40 s geometrijskim ostatkom. Za svaki kontinuirani vremenski segment δ=1/10000 izračunava interval Q na cijelom segmentu, uvećava ga za monotonu ε_A na desnom kraju i provjerava strogo q/A između 0.99 Q(0) i 1.01 Q(0), uz sigurnu uporabu suprotnih krajeva Q(0) intervala. Na kasnoj točki provjerava strogo prelazak praga. Kontinuitet filtriranog q daje strog interval prvog odziva; za Leray–Hopf u filtrirana putanja je dobro definirana zbog uniformne prostorne Lipschitzovosti i vremenske kontinuiranosti zaglađenog polja. Ni jedan DNS uzorak nije dokazna premisa.
| A | stroga donja granica | stroga gornja granica | rana rezerva (q/A) | kasna rezerva (q/A) |
|---:|---:|---:|---:|---:|
| 10^-6 | .0219 | .0224 | 2.5908e-5 | 1.0135e-4 |
| 10^-5 | .0204 | .0241 | 1.1711e-4 | 8.1149e-5 |
| .01 | .0002 | nije certificirana do .03 | pozitivna | nije pozitivna |
| 1 | nema uporabive | nije certificirana do .03 | — | nije pozitivna |
Racionalne rezerve iz stvarnog izlaza za A=10^-6: 8096227490497562139/312499781000000000000000, 7422699212798522129/73242135000000000000000. A=10^-5: 914895746394103731/7812449000000000000000, 38039085179652096979/468746385000000000000000. Dakle za ta dva zadana glatka brzo opadajuća podatka na R³, uz gornji relativni energetski okvir, **.0219<T_1%<.0224** i **.0204<T_1%<.0241**. Dva negativna slučaja ograničenja oštrine, ne dokaz nepostojanja odziva. Nije certifikat originalne amplitude GND15, niti nezavisna implementacija checkera ili globalna regularnost. Razlog malih amplituda je konzervativni rezidual toplinske reference; nelinearni doprinos je mali, ali u dokazu nije izostavljen.

## 3. Odvojene numeričke kontrole
Za A=10^-5 izvršena tri puna nelinearna periodička Fourier-Galerkin RK4 pokretanja, analitički Fourierovi koeficijenti periodizacije, 2/3 rez, isti ν,ℓ,X0. H=.03.
|stranica B|N|dt|prvi uzorkovani odziv|q(.03)|
|---:|---:|---:|---:|---:|
|8|32|.001|.023|2.77480569781803e-5|
|12|48|.001|.023|2.77480562313253e-5|
|8|48|.0005|.0225|2.77480576615656e-5|
96 uparenih krajnjih usporedbi q/A s racionalnom ogradom, 0 opaženih povreda (24+24+48). Zadnji par istovremeno mijenja prostor i vrijeme; nije zasebna konvergencijska kontrola. Periodički DNS nije dokaz R³; ovdje dokazna ograda je izravno neperiodička. Ne tvrdi se da je ova mala amplituda turbulentni režim.

## 4. Reprodukcija i kontrolna točka
DRNAS_FT30_GND16_R3_heat_reference.zip, 117798 bytes, CRC PASS, SHA256 6efa9dd3cf28f9d5716efcdb7427da736edf482b172db60a8a1501186be8d63f. Sadrži cert.py, cert.json, audit.json, dns.py i tri DNS JSON traga. python cert.py; OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python dns.py 32 8 .001 loc8_32; analogno 48 12 .001 loc12_48 i 48 8 .0005 loc8_48fine. ZIP lokalno isporučen, binarni GitHub prijenos nije izvršen. Nema nove zasebne CI/native Core provjere, izmjene runtimea ili PDF-a. Paralelni PR #360 za kritični rezidual ne mijenja se. Sljedeće: referenca koja uključuje prvi nelinearni Duhamelov član ili lokalizirani solenoidalni polinom s dokaznim punim rezidualom, kako bi se dobila uporabiva ograda za izvornu amplitudu GND15. Zadržati kontrolu nelokalnog tlaka, ne ponavljati periodičke pokuse bez nove dijagnostike. Globalna regularnost R³ UNKNOWN.
