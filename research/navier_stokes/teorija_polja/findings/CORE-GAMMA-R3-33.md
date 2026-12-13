# GAMMA-R3-33 — zadržana viskozna disipacija i prijelaz u globalni mali podatak
13.12.2026. Nastavak R3-32/SPLIT31. Puni neforsirani nestlačivi NS na R³, nenormirane Lebesgueove norme, unitarni Fourier, početna duljinska širina 1, ν=2/25. Bez periodizacije, spektralnog odrezivanja ili numeričkog integriranja PDE. Dovoljni a posteriori certifikati posebne obitelji i malih perturbacija, ne opća regularnost i ne tvrdnja bibliografske novosti.

## 1. Disipativna razdvojena ograda
Za glatku solenoidalnu referencu p s punim rezidualom R=p_t+P_Leray[(p·∇)p]−νΔp, e=u−p, a=||e||₂, b=||∇e||₂, d=||Δe||₂, s≥sup_x max(0,−λ_min(S_p)), H≥sup_x||∇²p||F, r_j≥||∇^j R||₂. Iz R3-32:
(1/2)(a²)'≤s a²−ν b²+a r_0;
(1/2)(b²)'≤2s b²+Hab−[ν−sqrt(ab/(2π))]d²+b r_1.
Druga nejednakost slijedi iz ||e||∞≤sqrt(bd/(2π)) i b²≤ad, pa je ||e||∞ b d≤sqrt(ab/(2π))d². Poincaré se ne koristi. Dok ab<2πν², imamo a'≤s a+r_0 i, za a,b>0,
b'≤2s b+Ha+r_1−[ν−sqrt(ab/(2π))] b³/a².
Nulti slučajevi tretirani gornjim Dini derivacijama i a=0 ⇒ b=0. Novi korak zadržava preostalu disipaciju, za razliku od R3-32. Jedinice: a b i ν² imaju iste dimenzije L⁴/T².

Na prozoru duljine h s gornjim konstantama s,H,r0,r1, početnim majorantama a_n,b_n, neka A*=exp(sh)(a_n+hr0) i B*=exp(2sh)[b_n+h(H A*+r1)]. Ako A*B*<2πν², prvi-prolazni argument daje cijeloprozorski bootstrap (na prvom mogućem izlazu gruba ograda još je strogo ispod praga). Odaberi θ≥sqrt(A*B*/(2π))/ν, θ<1, d*=ν(1−θ)/A*². Tada b'≤f(b)=k b+c−d* b³, k=2s, c=H A*+r1. f je konkavna na b≥0; tangenta pri b_n daje f(b)≤f(b_n)+L(b−b_n), L=k−3d* b_n². Linearnom usporedbom:
b(t_n+h)≤b_n+f(b_n) ∫₀^h exp(Lτ)dτ.
Ako f(b_n)≥0, gornja integralna ograda h exp(max(L,0)h); ako f(b_n)<0, donja h/(1+max(−L,0)h) (e^x≥1+x). Za A*=0 sve pogreške su nula. Odabire se manja valjana gornja ograda b_nove i B*. A* se prenosi kao a_nove. Gornji kvadratni korijeni i zaokruživanje na 10^-22, exp(x)≤(1−x/16)^(-16) za 0≤x<16. Cijeli prozor, ne samo čvorovi. Dok su ograde konačne, lokalna jaka H¹ egzistencija i kriterij nastavka daju glatki prefiks za glatki podatak.

## 2. Globalni završetak certifikata
Ako se na certificiranom kraju T dobije
(||p(T)||₂+a_T)(||∇p(T)||₂+b_T)<2πν²,
tada ||u(T)||₂||∇u(T)||₂<2πν². Primijeni iste energetske nejednakosti s referencom p=0 i R=0: a_u=||u||₂ ne raste, a b_u=||∇u||₂ ne raste dok je produkt strogo ispod praga, jer ν−sqrt(a_u b_u/(2π))>0. Prvi prolaz drži strogu ogradu; standardni H¹ nastavak daje globalnu glatkoću. Nema potrebe certificirati beskonačno mnogo vremenskih prozora. To je poznati tip dovoljnog malopodatkovnog energetskog argumenta, ovdje s eksplicitnom konstantom izvedenom u R3-32; nije tvrdnja da svaki podatak nužno uđe u taj režim prije mogućeg gubitka regularnosti.

## 3. Dvije referentne putanje i nesimetrične perturbacije
Osnovni podatak U=A Jx exp(−|x|²/2), Jx=(-y,x,0). Dopušteno početno solenoidalno glatko brzo opadajuće perturbacijsko polje δ s ||δ||₂≤2.362 ε, ||∇δ||₂≤3.735 ε. Primjer δ=ε(0,−(z-c_z),y-c_y) exp(−|x-c|²/2), c=(1,0,0); rotacija oko druge osi, narušena osnosimetrija U. Ograde ovise samo o normama δ, stoga pokrivaju i druge perturbacije koje zadovoljavaju te pretpostavke. U kodu početno a,b postavljeni na ove gornje ograde, bez tvrdnje da je referenca točan NS za δ.

Toplinska referenca v=A w^-5/2 Jx exp(−|x|²/(2w)), w=1+2νt; iz R3-32 puni projicirani rezidual PF, F=(v·∇)v, s≤.375 A w^-5/2, H≤4 A w^-3, r0≤.444 A² w^-15/4, r1≤.993 A² w^-17/4. ||v||₂≤2.362 A w^-5/4, ||∇v||₂≤3.735 A w^-7/4, ||v||∞≤.607 A w^-2, ||∇v||∞,F≤1.733 A w^-5/2. Posljednja dva iz maksimuma Gaussa i Hessijana, čije su Frobeniusove norme ≤√3/w prije rotacije i skaliranja.

Nelinearna referenca p=v+d, d(t)=−∫₀^t e^(ν(t−τ)Δ) P_Leray F(τ)dτ. Ovo je točno definiran prvi Duhamelov član na cijelom R³. Fourier integrand ima amplitudni faktor A² 2^-5/2 w(τ)^-5/2 i Gaussian exp(−a(t,τ)|ξ|²/2) uz P_Leray ξ_h, a(t,τ)=w(τ)/2+2ν(t−τ)≥w(t)/2. Označi J_t=∫₀^t w(τ)^-5/2 dτ=(1−w(t)^-3/2)/(3ν).
Za j=0,1,2,
D_j(t)≥||∇^j d||₂ := A² C_j J_t w^(-(5+2j)/4),
M_j(t)≥||∇^j d||∞,F := A² K_j J_t w^(-(4+j)/2),
gdje su C_j racionalne gornje konstante (.444,.993,2.627) i K_j (.377,1,3.01). Točnije C_j≥(π³/800)^(1/4)√m_j, m_j=(1,5,35), iz radijalnog momenta projekcije. K_j≥(2/(3√π),1,16/(3√π)) iz unitarnog Fourier integrala apsolutnih amplituda: kutni prosjek ||P_Leray ξ_h||/|ξ|=1/3, a radijalni integrali su 8,12√π,64 s prefaktorom 1/(12√π). Za j=2 L² norma punog Hessijana jednaka je normi Laplacea. d je realno neparno solenoidalno polje, pa simetrični gradijent ima realne Fourierove koeficijente s operator normom |ξ||dhat|/2; s_p≤s_v+M_1/2, H_p≤H_v+M_2. Puni R=p_t−νΔp+P[(p·∇)p]=P[(v·∇)d+(d·∇)v+(d·∇)d]. Ograde iz Leibnizova pravila, kontrakcije Leraya:
r0≤V D_1+G D_0+M_0 D_1;
r1≤2G D_1+V D_2+H_v D_0+M_1 D_1+M_0 D_2,
V≥||v||∞, G≥||∇v||∞,F.
Svi prozori koriste rastući J na desnom kraju i opadajuće potencije w na lijevom kraju; norme reference na završnoj točki posebno ograđene. Nema zanemarivanja nelokalnog tlaka. π, e, korijeni i racionalne gornje konstante verificirani u skripti. Ne tvrdi se da su dobivene norme reziduala točne niti optimalne za nelinearnu referencu.

## 4. Izvršeni racionalni rezultat
ν=.08, π donja ograda 3.14159, prijelazni prag 2π_lower ν². Adaptivni predloženi h≈.04w, racionalna vremenska mreža 10^-4, do deset polovičenja pri neuspjehu. Sve odluke Fraction; 3366 prihvaćenih prozora, 14 konfiguracija, 12 prijelaza na globalni kriterij. Tablica: T je kraj certificiranog prefiksa (u prolazima trenutak prijelaza), U_ratio gornji omjer cijelog polja pri T prema pragu, peak_err najveći prozorski omjer pogreške prema pragu; približan decimalni prikaz.
| ref | A | eps | T | prozori | U_ratio | peak_err | ishod |
|---|---:|---:|---:|---:|---:|---:|---|
| heat | .23 | 0 | 12.4609 | 172 | .993412 | .119590 | GLOBAL |
| heat | .24 | 0 | 13.6931 | 182 | .994587 | .148099 | GLOBAL |
| heat | .28 | 0 | 20.6633 | 229 | .996641 | .340899 | GLOBAL |
| heat | .30 | 0 | 26.9681 | 262 | .998904 | .533683 | GLOBAL |
| heat | .32 | 0 | 10.85584765625 | 164 | 4.455733 | .999989 | BOUND FAILED |
| heat | .30 | .001 | 28.707 | 270 | .997285 | .593767 | GLOBAL |
| heat | .28 | .005 | 26.1313 | 258 | .991157 | .551601 | GLOBAL |
| picard | .23 | 0 | 16.9914 | 206 | .997568 | .189847 | GLOBAL |
| picard | .25 | 0 | 25.5175 | 255 | .992894 | .397967 | GLOBAL |
| picard | .26 | 0 | 35.2765 | 297 | .998809 | .628378 | GLOBAL |
| picard | .27 | 0 | 12.527787109375 | 177 | 3.957675 | .999981 | BOUND FAILED |
| picard | .25 | .001 | 26.9681 | 262 | .998817 | .444427 | GLOBAL |
| picard | .26 | .001 | 40.9268 | 317 | .996049 | .742191 | GLOBAL |
| picard | .25 | .005 | 40.3287 | 315 | .992554 | .760096 | GLOBAL |

Toplinska referenca u ovom audit-u ima jaču dostatnu ogradu od Picardove; ne tvrdi se da je stvarni Picardov PDE rezidual veći. A=.30 predstavlja +30.43% amplitude i +70.13% E0 osnovnog vrtloga prema prethodnom A=.23. Neuspjeh A=.32/.27 znači neuspjeh izabranih majoranti i koraka, ne blow-up, ne oštri amplitudni prag. Ove su konfiguracije povezane, ne neovisni proizvoljni DNS pokusi. Nema tvrđenja o maksimalnom mogućem A niti o svim amplitudama na cijelom R³.

## 5. Reprodukcija i sljedeći smjer
evidence/CORE-GAMMA-R3-33/r3_33.py; python r3_33.py (standardna biblioteka). Izvršeni lokalni kod Git blob 2a9ee06e4c7b5ae0a21f50c5267d089f372eec48, SHA256 cba6b5ad593a5cb8a2da4ccdc5d42b168eee17ea1ec85c7a2ac4e4a425ea0ed6; JSON SHA256 647fe8c157164148702f197223ab2df47e961e29743d3ad9f6c1ad3c4898b964. Dodatno provjereni racionalni θ<1 svih 3366 prozora i omjer<1 svih 12 globalnih prijelaza. Cijeli JSON lokalno regenerabilan, bez novog DNS-a, native Corea ili vanjske recenzije. PDF nije mijenjan. Sljedeće: zadržati poništavanja u Picardovu punom projiciranom rezidualu (ne samo trokutaste norme); izvesti racionalni ili intervalni Gramov račun za R3-33 te ispitati bitno nesimetrične i veće početne perturbacije. Za opću regularnost nedostaje dokaz ulaska proizvoljnog glatkog podatka u mali režim bez prethodnog gubitka regularnosti. R³ OPEN.
