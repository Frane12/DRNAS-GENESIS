# Troosni kumulativni saldo: egzaktna ponderirana ograda i preostali koncentracijski faktor

2027-01-01. Nastavak `4088b62a0c2243eb1f00750af746061dbb3cfcc2`, istog pozitivnog polinomskog traga F i punog simetričnog tenzora 𝓕 koji uključuje sve tri osi. **GLOBAL REGULARITY OPEN. ¾D₃ netaknuto.** Dva nova odvojena rezultata: (i) apsolutna prostorno-vremenska ograda punog normaliziranog reakcijskog tenzora s težinom reda R_j², uključujući skokove skale, (ii) apsolutna kumulativna ograda cijelog niskofrekvencijskog sektora u L∞, dakle i duž proizvoljne materijalne putanje. Prvi rezultat nije ograda po sve manjem prirodnom volumenu. Drugi ne zatvara preostali visoki sektor.

## 1. Definicije i egzaktni normalizirani tenzor (nema podjele s vrtložnošću)

Za glatki, neforsirani inkompresibilni NS na R³, ν>0, na proizvoljnom glatkom konačnom prefiksu, uz dovoljan pad/regularnost za uobičajenu energijsku identitetu:

```
A=∇u, S=sym A, w=curl u, m=|w|², q=tr(A²)=|S|²−m/2,
P=w·Sw,
𝓕(A)=P sym(w⊗Sw)+(2/9)q² w⊗w,
tr 𝓕=P²+(2/9)m q²≥0,
D_t A=−A²−H+νΔA, H=∇²p, −Δp=q,
E=||u||²₂/2, Z=||A||²₂/2, E' = −2νZ.
```

Za λ>0, r=|A|_F i s²=r²+λ², definiraj **isti** tenzor s regularnom, pozitivnom skalom veličine gradijenta

`Φ_λ(A)=𝓕(A)/(r²+λ²)^3`.

Nije nova fizikalna energija, nije promjena NS evolucije. Φ je glatka kroz A=0, simetrična, kovarijantna u svim rotiranim koordinatnim sustavima. Sve norme tenzora su Frobeniusove. Za fiksni λ egzaktno vrijedi

```
(D_t−νΔ)Φ_λ(A) = 𝓡_λ
 = DΦ_λ(A)[−A²−H] − ν Σ_{i=1}^3 D²Φ_λ(A)[∂_i A,∂_i A].              (1)
```

Finite Galerkin e dodatno daje `DΦ_λ[∇e]` i provjerava se odvojeno; u pravom neforsiranom PDE nema e. Svaki od tri prostorna smjera difuzije zadržan je, kao i svih devet komponenti H. Pri prostornom integriranju advekcija i Laplacian Φ nestaju za puni prostor (uz cutoff argument na glatkom prefiksu), ne za izolirane zone. H nije zamijenjen s tri odvojena skalara.

## 2. Egzaktne uniformne derivacijske ograde

Iz |w|≤√2 r, |S|≤r, |q|≤r², |P|≤2r³ i product rule, za svaki B,C:

```
||𝓕|| ≤ c0 r^6,                   c0=40/9,
||D𝓕[B]|| ≤ c1 r^5||B||,          c1=80/3=6c0,
||D²𝓕[B,C]|| ≤ c2 r^4||B||||C||,  c2=400/3=30c0.
```

Za prvi produkt P·sym(w⊗Sw) koeficijenti 4,24,120; za drugi (2/9)q²w⊗w koeficijenti 4/9,8/3,40/3. To se dobiva kao produkt šest linearnih faktora s multilinearnim Frobeniusovim/vektorskim kontrakcijama; derivirati svaki faktor i sve parove. Derivacije nazivnika `(r²+λ²)^(-3)` daju zatim, bez izuzimanja smjerova:

```
||DΦ_λ[B]|| ≤ C1 ||B||/s,          C1=160/3,
||D²Φ_λ[B,C]|| ≤ C2 ||B||||C||/s², C2=2080/3.
```

Drugi konstantni zbroj je c2+12c1+54c0; koriste se samo r≤s. Konstante su konzervativne. U prvoj nejednakosti sup je također ≤C1/λ.

## 3. Puni tlak je energijski plaćen u prostornoj L¹ normi

Na jednoj istoj fizici `q = Σ_i (∂_i u)·∇u_i`. Svaki ∂_i u je bez divergencije, svaki ∇u_i bez curla. CLMS div-curl za L²×L² daje `||q||_{H^1(R³)} ≤ C ||A||₂²`. Dvostruke Rieszove transformacije H omeđene su iz realnog Hardyjeva prostora u L¹, pa postoji univerzalni C_H s `||H||_{L¹,F} ≤ 2 C_H Z`. To je puni Hessian, uključujući trag; ne samo devijatorski dio. Za referencu: Coifman–Lions–Meyer–Semmes, *Compensated compactness and Hardy spaces*, J. Math. Pures Appl. 72 (1993), 247–286; precizna div-curl izjava i pojačanja u P.-G. Lemarié-Rieusset, [A remark on the div-curl lemma](https://math.maths.univ-evry.fr/lemarie/publi/112_divcurl.pdf). Funkcionalna ograda H¹ rabi se na R³, ne poistovjećuje se s numeričkim periodičkim testom.

Budući da |A²|_F≤r², za puni geometrijski i tlačni član (zbroj zasebnih normi još prije bilo kakve koristi od poništavanja) slijedi

`λ ∫ (||DΦ[−A²]|| + ||DΦ[−H]||) dx ≤ 2 C1(1+C_H) Z.`              (2)

Nema potrebe trošiti ¾D₃ ili uzeti sup tlaka na koncentriranom vrhu da se dobije ova **prostorna** ograda.

## 4. Jedan konveksni analog gradijentnog računa plaća sve tri difuzijske osi i skokove skale

Pomoćna konveksna testna funkcija iste matrice A (nije samostalni fizikalni spremnik) neka je

```
ψ_λ(A) = r arctan(r/λ) − (λ/2) log(1+r²/λ²).
0≤ψ_λ≤r²/(2λ),  ||Dψ_λ||≤π/2,
D²ψ_λ[B,B] ≥ λ ||B||²/(λ²+r²),  ∂_λψ_λ = −(1/2)log(1+r²/λ²)≤0.
```

Radijalni drugi izvod je λ/(λ²+r²); tangencijalni `atan(r/λ)/r` je ≥ radijalnog, iz atan x≥x/(1+x²). Vrijedi i u ishodištu. Chain rule kroz tri osi na **istoj** PDE daje

```
(D_t−νΔ)ψ_λ=Dψ_λ[−A²−H]−ν Σ_i D²ψ_λ[∂_iA,∂_iA].
```

Integriraj (ne uvodi dodatnu disipaciju):

`d/dt ∫ψ_λ + ν Σ_i∫D²ψ_λ[∂_iA,∂_iA] ≤ π(1+C_H) Z.`              (3)

Iz derivacijske ograde Φ slijedi za svaki i pojedinačno

`λ ν ||D²Φ_λ[∂_iA,∂_iA]|| ≤ C2 ν D²ψ_λ[∂_iA,∂_iA]`.               (4)

Sumom sve tri osi uzima se jedna ista disipacijska bilanca. Ne računaju se tri zasebna spremnika.

Neka λ_j tvori bilo koju nenazadujuću, dio-po-dio konstantnu skalu, izbor stvarnih rekordnih intervala je jedan slučaj. Pri skoku λ→λ'≥λ, Φ se mijenja samo kao opservabla, ne kao stvarni fluid. Za a∈[λ,λ'] vrijedi

```
a ||∂_a Φ_a|| ≤ 6 c0 (r/a)^6 /(1+(r/a)²)^4
 ≤ C_J [−∂_a ψ_a],  C_J=(16/9)c0=640/81.
```

Dokaz: log(1+x²)≥x²/(1+x²), max x⁴/(1+x²)^3=4/27. Prema tome

`λ ||Φ_λ'−Φ_λ|| ≤ C_J(ψ_λ−ψ_λ')` .                               (5)

Skokovi τ uključuju sve normirane komponentne promjene, bilo kojeg predznaka. Sama skala nije fizički član energije; bijeg normiranja nije gubitak informacija nego točno rezervirana promjena opservable. Sumiranjem (3) preko svih intervala i skokova dobiva se **jedan** konveksni račun (svi skokovi ψ su nenegativni gubici):

```
ν Σ_j ∫_{I_j} Σ_i ∫ D²ψ_λj[∂_iA,∂_iA]
+ Σ_j ∫(ψ_λj(A(t_{j+1}))−ψ_λj+1(A(t_{j+1})))
≤ Z(0)/λ0 + π(1+C_H) ∫_0^T Z(t)dt.                         (6)
```

Konačna ψ≥0 ispuštena na desnoj strani. Nema ponovnog troška početnog stanja po rekordu, upravo jer je skala nenazadujuća. Odvojeno korištenje obaju članova nije dvostruko računanje: (4) i (5) zbrojeni su unutar istog lijevog troška (6) s max(C2,C_J)=C2.

## 5. Glavni kumulativni teorem, uključujući sve osi i sve skokove

Definiraj

```
J = Σ_j λ_j ∫_{I_j} ∫ [||DΦ[−A²]||+||DΦ[−H]||
                      +ν Σ_i ||D²Φ[∂_iA,∂_iA]||] dxdt
  + Σ_j λ_j ∫ ||Φ_λj+1(A(t_{j+1}))−Φ_λj(A(t_{j+1}))|| dx.
```

Iz (2), (4), (5), (6), ∫Z≤E0/(2ν):

```
J ≤ C2 Z0/λ0 + (C1+(π/2) C2)(1+C_H) E0/ν.                    (7)
```

Ograda je uniformna u broju rekorda i konačnom glatkom prefiksu. Zaista ograđuje apsolutne reakcije prije bilo kakva poništenja i sve tri prostorne difuzijske osi. Za svih devet odvojenih komponenti može se koristiti ∑_ab |R_ab|≤3||R||_F. Ponderirana ukupna varijacija prostorno integriranog normaliziranog tenzora, uključujući dijagonale i off-diagonale, također je ≤J. Puna PDE, isti tlak, ista evolucija, bez ¾D₃. Ne treba pretpostaviti monotoni rast ili pad Z na cijelom intervalu.

Za potpuni niz prvih udvostručenja R_j=2^jZ0, I_j=[t_j,t_{j+1}], Z≤2R_j uključujući sve povrate, definiramo λ_j=(2R_j)²/ν³ prirodnu gradijentnu skalu i ℓ_j=√(ν/λ_j)=ν²/(2R_j). Tada (7) daje J≤C(ν³/Z0+E0/ν), dakle težinu reda R_j². Nije samo neponderirani prostorni integral. Formalno dokazana i u hipotetskom konačnom singularnom vremenu preko svih glatkih prefiksa. Ne znači da ∇u ostaje ograničen.

## 6. Gdje je točno preostali koncentracijski jaz

Prirodni volumen ℓ_j³=ν⁶/(8R_j³). Ako a_j označi bezdimenzionalnu reakcijsku akciju `ℓ_j^{-3}∫_{I_j}∫ ||𝓡_j||`, naš dokaz daje

`Σ_j (ν³/(2R_j)) a_j < ∞`, tj. a_j/R_j→0,

ali ne Σ_j a_j<∞. Čak a_j≡1 zadovoljava našu nužnu seriju; stoga se ne smije proglasiti da je beskonačna regeneracija isključena. Jedan faktor R_j razlikuje dokazanu težinu λ_j~R_j² od težine prirodnog volumena ℓ_j^{-3}~R_j³. Na pojedinačnom rekordu s X_j=R_j∫_{I_j}Z/ν³, isti račun prije sumiranja daje `a_j ≤ C(1+X_j)` (R_j/λ_j²/ℓ_j³=1/2, 1/(λ_j ℓ_j³)=2R_j/ν³). Bounded X_j daje samo per-record ogradu, ne sumabilnost. Ovo je precizna veza s postojećom A/B klasifikacijom. Prostorna masa ∫||Φ||≤2c0 Z/λ_j² može se smanjivati kao R_j^-3, upravo prirodni volumen; nema kontradikcije s koncentracijom. Fubini i det∇X=1 daju konačnu ponderiranu reakcijsku akciju duž gotovo svake materijalne putanje (za reakciju `(D_t−νΔ)Φ`, ne puni D_tΦ). Iznimni singularni kandidat može živjeti na skupu mjere nula. Ne poistovjetiti s dokazom svake putanje.

## 7. Jača putanjska ograda niskog sektora (svi povrati, bez ograničenja omjera S/w)

Isti Φ_λ i prirodni λ_j. U svakom trenutku uzimamo stvarni `κ(t)=κ0 (Z(t)/Z0)^(2/5)`, `A_l=∇P_{≤κ}u`, `A_h=A−A_l`, `H_l=P_{≤κ}H` (puni tlak, **ne** tlak od samog u_l), H_h=H−H_l. Ovo je trenutačna podjela RHS; ne diferencira se κ jer se ne evoluira zasebna filtrirana jednadžba. Nema brisanja povrata. Fourier na R³ unitarno normaliziran:

```
||A_l||∞ ≤ [1/(π√10)] κ^(5/2) √(2E0) = L_A Z,
||H_l||∞ ≤ [1/(10π²)] κ^5 (2E0) = L_H Z²,
||ΔA_l||∞ ≤ [1/(3π√2)] κ^(9/2) √(2E0) = L_V Z^(9/5).
```

Drugi se dobiva iz punog Poissona `H_hat=Riesz tensor(∂i∂j(u_i u_j)_hat)` i točne L¹ ograde u⊗u; ||k⊗k/|k|²||_F=1. Prvi i treći Cauchy–Schwarz na kugli. Svi smjerovi, ne jedna os. Definicije L_A,L_H,L_V uključuju odgovarajuće potencije κ0 i Z0. Za Z=0 polje je trivijalno u R³. 

Materijalni RHS ima egzaktni split (ovo nije difuzijski chain-rule RHS (1), ne zbrajaju se kao dva neovisna računa):

```
D_t Φ = L_geo+L_Hpress+L_visc + DΦ[−A_h²−H_h+νΔA_h],
L_geo=DΦ[−(A_l A + A_h A_l)],
L_Hpress=DΦ[−H_l],  L_visc=DΦ[νΔA_l].
```

Zbog ||A_h||≤r+||A_l||, derivacijska ograda daje:

```
||L_geo||∞ ≤ C1 (2L_A Z + L_A² Z²/λ_j),
||L_Hpress||∞ ≤ C1 L_H Z²/λ_j,
||L_visc||∞ ≤ C1 ν L_V Z^(9/5)/λ_j.
```

Kako λ_j≥max(Z,2Z0)^2/ν³: `Z²/λ_j ≤ (ν³/(2Z0)) Z` i `Z^(9/5)/λ_j ≤ (ν³/(2Z0)^(6/5)) Z`. Stoga

```
Σ_j ∫_{I_j} sup_x (||L_geo||+||L_Hpress||+||L_visc||)dt
 ≤ C1 [2L_A+(L_A²+L_H)ν³/(2Z0)+ν⁴ L_V/(2Z0)^(6/5)] E0/(2ν).    (8)
```

Ovo je stvarna **putanjska** ograda: vrijedi duž bilo koje slijeđene čestice ili za sredinu bilo koje pokretne zone normiranu njezinim volumenom, bez gubitka faktora ℓ_j³. Uključuje povrate, ne računa tlak iz izdvojenog u_l, ne uvjetuje ograničen omjer S/ω, ne troši rezervu ¾D₃. Niski i miješani lokalni geometrijski sektor, niski izlaz punog tlaka i niski dio viskoznog materijalnog RHS-a ne mogu davati beskonačno ukupno novo normirano djelovanje. **Preostala visokofrekvencijska zajednička kompenzacija DΦ[−A_h²−H_h+νΔA_h]** nije zatvorena. Točno su razdvojene prostorna ograda cijele reakcije (7) i L∞ putanjska ograda niskog sektora (8); ne kombinirati kao navodno rješenje visokog sektora.

## 8. Puni periodički 3DNS kontrolni test

Neovisni numerički chain-rule račun iz istog stvarnog NS solvera, bez promjene evolucije. Racionalna Φ i atan/log ψ nisu polinomi, zato se provjeravaju oversampling (ne tvrdi egzaktna prostorna kvadratura). Svi 
D²Φ[∂_i A,∂_i A] i D²ψ[∂_i A,∂_i A] zasebno u x,y,z, puni Poisson i Galerkin rezidual ∇e. Direktni Eulerov ∂_t(A) se uspoređuje s izračunatim reakcijama i difuzijskim lančanim pravilom. Isti stvarni početni točkasti polinom iz prethodnog egzakt­nog kontratesta (sedam Fourierovih parova, znak −1, bez povećavanja amplitude) na ν=.02 do .16 daje pravi enstrofijski udvostručeni rekord. λ₀=50, λ se množi s 4 pri stvarnom diskretnom prvom hitu – praktična dijagnostička baza, ne tvrdnja da je numerička λ₀ identična teorijskoj R0²/ν³ pri torusnom normiranju. Drugi test zadržava prije istraženo irregular polje s λ₀=2 i jednim izričito označenim **dijagnostičkim skokom opservable**, bez ikakva resetiranja ili skaliranja dinamike. Kod i sirovi zapisi u `cumulative_tensor_control`. Kontrole N32/N48, dt i oversampling; rezultati ispod / u JSON-u. Globalni dokazi (7),(8) analitički su nezavisni od ove numerike. Nema konačnog globalnog zaključka.

### Stvarni rezultati (periodički srednji integrali, ne tvrdi se R³ dokaz iz numerike)

| kontrola | podloga kvadrature | t prvog diskretnog udara 2Z0 | Z(T)/Z0 | max komponentni prostorni rezidual | max komponentni vremenski endpoint rezidual |
|---|---:|---:|---:|---:|---:|
| irregular N32, dt=.0025 |63³| nema | .977683 |4,04e−9|1,35e−8|
| irregular N32, dt=.00125 |81³| nema | .977683 |7,55e−11|1,34e−8|
| irregular N48, dt=.00125 |96³| nema | .977682 |2,36e−12|1,34e−8|
| exact 3D N32, dt=.0005 |63³| .14200 |2,28011|2,81e−8|4,51e−7|
| exact 3D N32, dt=.00025 |81³| .14175 |2,28011|2,15e−9|4,51e−7|
| exact 3D N48, dt=.0005 |96³| .14150 |2,287674|5,06e−10|3,96e−7|

Prvi glatki nepravilni slučaj do .12 uglavnom ima pad ukupnog Z i kontrolni skok λ=2→4 na .06; drugi stvarni 3D slučaj do .16 počinje sa Z0=151, bez promjene polja pri udvostručenju; λ=50→200 na diskretnom prvom hitu, završni Z≈345,4387 na N48. Ovaj stvarni rekord nije proizvod promjene skale u jednadžbi. Na skoku su spremljene obje lijeva i desna opservabla, vremensko integriranje po segmentima (dvije vremenski jednake dijagnostike, bez interpoliranja preko skoka).

N48 stvarni rekord (normalizirani periodički srednji integrali): ponderirana konveksna ψ početak 2,9490788879, kraj 1,7168576505, tri-osna viskozna disipacija 0,1330741194, pad ψ na skoku 4,1662258798, i puni potpisani izvor 3,0671233964. Rezidual ponderirane entropijske bilance −4,46e−5. Množenje λ u običnim apsolutnim reakcijama: geometrija .04083117012, puni tlak .03089364616, viskozna reakcija .00118979067, Galerkin rezidual .00235105795, ponderirana tensor promjena zbog skoka .03226206628. Per-axis viskozna apsolutna reakcija [.00049811939,.00042394897,.00039745199] približno (norma zbroja manja od zbroja normi). Maksimalni izmjereni omjer ||D²Φ[B,B]|| / D²𝓔[B,B] ≈.37263, daleko ispod teorijskog C2; omjer ponderirane promjene tenzora i pada ψ na skoku .00774372, daleko ispod C_J. Niski kumulativni L∞ dijelovi: geometrija .0305047513, tlak .0133787392, viskoznost .0003111735; njihovo simultano spajanje .0270018207 (manje od zbroja apsolutnih maksimuma). N32 s pola dt približno isti niski spoj .0269629712; bez proglašenja rigorozne prostorne/parametarske konvergencije. Kontrola energijske trapezoidne krajnje greške u stvarnom brzom pokusu ~.003 na velikim stvarnim normama, a Galerkin rezidual se eksplicitno ne poistovjećuje s čistom PDE. Glatka kontrola na N48 daje ponderiranu entropijsku krajnju grešku 4,39e−7. Sve su to konačne numeričke provjere chain-rule računa, a dokaz (7),(8) dolazi neovisno iz PDE.
