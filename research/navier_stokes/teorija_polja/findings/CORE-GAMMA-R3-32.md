# GAMMA-R3-32 — viskozna apsorpcija pogreške na R³ i egzaktna početna zakrivljenost koncentracije
13.12.2026. Nastavak CORE-GAMMA-SPLIT31, neperiodičke grane GND16/GND18/GND19. Različit, jednostavniji početni podatak od trostrukog Gaussa iz GND-a i od TURN24 periodičke obitelji. Puni neforsirani nestlačivi NS na R³, ν>0, nenormirane Lebesgueove norme i unitarni Fourier. Odabrana početna prostorna širina 1 (kompatibilne nedimenzionalne jedinice). General R³ regularity OPEN; nema tvrdnje o bibliografskoj novosti.

## 1. Kritična apsorpcija nelinearne samointerakcije pogreške
Neka je p glatka solenoidalna referenca, R=p_t+P_Leray[(p·∇)p]−νΔp, e=u−p, a=||e||₂, b=||∇e||₂, d=||Δe||₂. Definiraj s≥sup_x max(0,−λ_min(S_p)), H≥sup_x||∇²p||F, S_p=sym∇p. Kao u SPLIT31, na glatkom prefiksu vrijedi
(1/2)(a²)'≤s a²−ν b²+a||R||₂,
(1/2)(b²)'≤2s b²+Hab−ν d²+||e||∞ b d+b||∇R||₂.
Na R³ nema periodičke Poincaréove ograde. Fourier Cauchy iz SPLIT31 daje ||e||∞≤sqrt(bd/(2π)), a integracijom po dijelovima b²≤ad. Zato ||e||∞ b d≤sqrt(ab/(2π)) d². Nulti slučajevi trivijalni. Za 0<θ<1 dovoljno je ab<2πθ²ν² kako bi nelinearni rad bio apsorbiran s najviše θν d². Preostaje
a'≤s a+||R||₂,
b'≤2s b+Ha+||∇R||₂,
uz zadržani nepozitivni viskozni doprinos (može se dodatno iskoristiti b' ≤ 2sb+Ha+||∇R||₂−(1−θ)ν b³/a² kad a,b>0).
Nema univerzalnog gašenja pogreške; mali umnožak je dovoljna pretpostavka koju treba zatvoriti bootstrapom. Ako je p(0)=u0, a(0)=b(0)=0, na [0,T] definiraj S_T=∫s, I_j=∫||∇^j R||₂ (j=0,1), A_T=exp(S_T) I_0, B_T=exp(2S_T)[I_1+∫H A(t)dt], gdje je A(t) rigorozna pointwise L² majoranta. Iz Grönwalla i prvog prolaza: ako A_T B_T<2πθ²ν², a≤A_T,b≤B_T cijelim intervalom. Dopušteno je T=∞ kad integrali konvergiraju. Standardna lokalna jaka H¹ egzistencija i kriterij nastavka, uz glatki u0 i konačne H¹ ograde reference i pogreške, daju glatko rješenje na svakom konačnom vremenu. Nema pretpostavke globalne egzistencije u bootstrapu. Ovo je a posteriori dovoljni kriterij, ne opći dokaz za proizvoljne podatke. Umnožak ab ima dimenziju ν² (L⁴/T²).

## 2. Egzaktni neperiodički Gaussov rezidual
Jx=(-y,x,0), x_h=(x,y,0), u0=A Jx exp(−|x|²/2), A≥0. Solenoidalno, Schwartz, E0=A²π^(3/2)/2. Referenca je točna toplinska evolucija p=A w^(-5/2) Jx exp(−|x|²/(2w)), w=1+2νt. Ne tvrdi se da je p NS rješenje. Advekcija (p·∇)p=−A²w^(-5) x_h exp(−|x|²/w). R=P_Leray[(p·∇)p] je puni rezidual s tlakom, bez reza ili zanemarivanja nelinearnosti.
Za X_a=x_h exp(−|x|²/(2a)), Fourier X̂_a=−i a^(5/2) ξ_h exp(−a|ξ|²/2). P_Leray ξ_h ima kvadrat norme |ξ|² z²(1−z²), z=ξ_3/|ξ|. Kutni prosjek je 2/15, naspram 2/3 prije projekcije, pa je ||P X_a||²=||X_a||²/5. Radijalna Gaussova integracija daje egzaktno
||R||₂=(π³/800)^(1/4) A² w^(-15/4),
||∇R||₂=(π³/32)^(1/4) A² w^(-17/4).
S_p ima eigenvalues ±A w^(-5/2) exp(−|x|²/(2w)) |Jx||x|/(2w),0 (Jx⊥x). Stoga s≤(3/8)A w^(-5/2), jer 1/e<3/8. Hessijan se razvija po komponentama: ∂jk p=A w^(-5/2)e^(-|x|²/(2w)) [−(J e_j x_k+J e_k x_j+Jx δ_jk)/w+(Jx x_j x_k)/w²]. Frobeniusova trokutasta ograda s ||J||F=√2 i |Jx|≤|x| daje H≤A w^(-3)[(2√2+√3)e^(-1/2)+3√3 e^(-3/2)]<4A w^(-3). Sve četiri vremenske majorante integrabilne na [0,∞).

## 3. Racionalna evaluacija i strogo zatvaranje posebne obitelji
ν=2/25, θ=99/100. U kodu C0=444/1000 i C1=993/1000 su prema gore omeđene dvije konstante reziduala (provjerene četvrtim potencijama s π<22/7). π∈(314159/100000,22/7) provjerena Machinovom formulom i alternirajućim redom. e>2.718, √2<1.415, √3<1.733, exp(−1/2)<.607 verificirani racionalno. Za J_p(T)=∫_0^T w^(-p)dt, p>1, koristi se točna integralna formula [1−w(T)^(1−p)]/[2ν(p−1)], odnosno 1/[2ν(p−1)] za T=∞, s racionalnim korijenima prema van.
S_T=(3/8)A J_(5/2)(T), A_T=exp(S_T) C0 A² J_(15/4)(T). Oštrija integrirana ograda koristi A(t)≤A_pref[1−w(t)^(-11/4)] gdje A_pref=exp(S_T) C0 A²/[2ν(11/4)]. Time
B_T≤exp(2S_T)[C1 A² J_(17/4)(T)+4A A_pref (J_3(T)−J_(23/4)(T))].
U implementaciji B_T je manja od dviju valjanih gornjih ograda (ova i grublja s A_T ∫H). Za T=∞ faktor uz integral H u oštrijoj ogradi je 11/19 grublje ograde. Eksponencijal se ograđuje (1−x/256)^(-256) i zaokružuje prema gore na mrežu 10^-22; sve odluke Fraction. Prag se s donjim π krajem konzervativno postavlja na 0.0394121261952.
|A| A_T za T=∞ | B_T za T=∞ | gornji omjer prema donjem pragu | odluka |
|---:|---:|---:|---:|---|
|.01|.0001024982|.0002046768|.0000005323|PASS|
|.05|.0027277511|.0067356754|.0004661826|PASS|
|.10|.0117980307|.0377786872|.0113090603|PASS|
|.15|.0287043161|.1185033375|.0863073780|PASS|
|.20|.0551810821|.2921402769|.4090268193|PASS|
|.22|.0688913513|.4023109819|.7032289267|PASS|
|.23|.0764839303|.4689645502|.9100816282|PASS|
|.24|.0845926455|.5444942699|1.1686811951|UNKNOWN|
|.25|.0932365413|.6298793151|1.4900938988|UNKNOWN|
|.5|.5516728884|11.8574676459|165.9754003886|UNKNOWN|
|1|4.8372080200|856.5115326143|105123.0891288441|UNKNOWN|
Monotonost gornjih izraza u A daje isti globalni zaključak za 0≤A≤.23, a A=0 trivijalan. A=.23: A_T B_T≤.03586825197949257 (približno), strict pass. Ovo nije optimalni amplitudni prag, niti neuspjeh metode pri .24 znači blow-up. Za A=.5 dodatno konačni T=1 prolazi (omjer .9024684192); A=1,T=.1 prolazi (.1279332052), T=.5 ne prolazi (5.1148007744). Ukupno 11 amplituda × 4 horizonta (.1,.5,1,∞) =44 racionalne evaluacije; 38 prolaza, 7 globalnih redaka. Nisu neovisne geometrije ili vremenske integracije. Globalni rezultat za konkretnu obitelj; nema certifikata globalne regularnosti proizvoljnog glatkog podatka.

## 4. Početna druga derivacija koncentracije iz punog NS na R³
Ovdje NAMJERNO drugi, glatki filtar, ne dosadašnji oštri/ramp donor: C=e^(LΔ), W=I−C, L>0 kvadrat filtracijske duljine, B=||u||²/2, q=1−<u,Cu>/||u||². Za toplinsku referencu q_p=1−[w/(w+L)]^(5/2). Puni početni n=N(u0,u0)=P_Leray[A² x_h e^(−|x|²)] je osnosimetričan poloidni član (bez azimutalne komponente); u0, Δu0 i njihove radijalno filtrirane verzije azimutalni su. Zato su miješani viskozno-nelinearni članovi u početnim kvadratnim derivacijama ortogonalni; q'_full(0)=q'_p(0)<0 i nelinearni doprinos E'' se poništava. Iz punog diferenciranog operatora N(a,b)=−P_Leray[(a·∇)b] slijedi
q''_full(0)−q''_p(0)=−[<n,Cn>+<Cu0,N(n,u0)+N(u0,n)>]/B0.
Za u0=f Jx i Cu0=g Jx, f=A exp(−|x|²/2), g=A v^(-5/2) exp(−|x|²/(2v)), v=1+2L, integracijom transporta po dijelovima miješani član postaje <n,fg(|x_h|² x−2 x_h)>. Uklanjanje gradijenta ∇(fg |x_h|²) i solenoidalnost n daju točno −2/(v+1)<n,fg x_h>. Za projicirane X_a,X_b vrijedi <P X_a,e^(LΔ)P X_b>=π^(3/2)(ab)^(5/2)/[5((a+b)/2+L)^(5/2)].
Stoga egzaktna korekcija glasi:
Δq''=(2/5) A² [ (2/(v+1))(2/(3v+1))^(5/2)−(1/(2v))^(5/2) ].
Toplinski q''(0)=(2ν)² (5/2)L(2−(3/2)L)(1+L)^(-9/2). Sve formule u skripti intervalno evaluirane racionalnim korijenima. Nelinearna korekcija nema fiksan znak; npr. A=1,L=.09: +.00051835230796, L=.5: −.00086413640653. A=2,L=1: q'(0)≈−.03535533906, q''_p≈+.00141421356237, Δq''≈−.00383353340906, q''_full≈−.00241931984669 (strogo negativno). Ovo je početni derivacijski test na glatkom podatku; A=2 nije globalno certificiran gornjom metodom. Ne dokazuje obrat ili trajni pad. 15 intervalnih jet evaluacija (tri amplitude .22,1,2 × pet L=.09,.25,.5,1,2).

## 5. Reprodukcija i granice
evidence/CORE-GAMMA-R3-32/r3_32.py (standardna biblioteka), quadrature_audit.py (SciPy). Pokrenuti python r3_32.py; zatim python quadrature_audit.py. Izvršeno lokalno, 25 dodatnih plivajućih radijalno-kutnih kvadratura: deset normi punog reziduala i 15 korekcija zakrivljenosti, max apsolutni defekt 1.20997e-16. To provjerava Gaussove integrale, ne certifikaciju cijelog rješenja. Git blobovi 6231f4692850a5d465471ab3a13a0f2d578626d4, 1fa300322abac21307549893703b1f0883565960; SHA256 r3_32_results.json 8d28d374318629e9a2b63619243ef81841755b3324def5006022f6d7559da4b0; quadrature_audit.json 27f48aca0432e1c686e8995c3d0e5f80b6a5461f4b237f1e50fb82a6b5c926c4. Sirovi JSON lokalno regenerabilni. Nema novog DNS-a, native Corea, izmjene PDF-a ili vanjske recenzije. Posebna Gaussova obitelj i početna zakrivljenost, bez tvrdnje o bibliografskoj novosti. Sljedeće: primijeniti apsorpcijski kriterij na postojeću GND19 nelinearnu Duhamelovu referencu uz puni gradijentni rezidual; uspostaviti rigoroznu vremensku ogradu q' i q'' (H¹ nije sam dovoljan za točnu q''), potom napasti jače i nesimetrične početne podatke. General R³ OPEN.
