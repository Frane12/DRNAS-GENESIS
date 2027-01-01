# Neovisni audit stvarnih miješanih stupaca, solenoidalnog kvocijenta i završnog ranga

Nastavak `873d7262dd131ee760eb07c9b3ad7ca1ae6892b3`. Izvorni kod `tristanbuckmaster/navier-stokes` na `04d6f97e4a3092e2ab0f210a319eb97b551068ee`; sirovi certifikat HF `83451ddb400ab4fa43494dfa4ab9b722d8b0a8d6`. SHA-256 manifesta `3f7a335b84b6c7631742cacc5343dfcd11cf72f5221ff79b2b9268790b4b22c5`. Pri novom cloud računalu ponovljen je rasponski dohvat stvarnih ulaza; 10 hold datoteka, 103 644 808 bajtova, SHA-256 svake prema istom manifestu. Nije izvršavan autorski verifikator. Ne objavljujemo sirove podatke.

## 1. Egzaktni rang pohranjenih miješanih stupaca

Na ćeliji `11_0_7`, svaki `b`, `Xb`, `Xc` polinom ima 48 redaka, complex64 podatke (realni i imaginarni dijelovi egzaktno dyadički). Razdvojeni Fourierovi i polinomski koordinatni smjerovi, poravnati isti harmonik i ista tensor-komponenta. U polju F_65537 (nazivnici su potencije 2) nezavisno eliminirani stupci:

| mapa | modularni rang | gornja granica dimenzije |
|---|---:|---:|
| b | 48 | 48 |
| Xb | 48 | 48 |
| Xc | 48 | 48 |
| [Xb; Xc] | 96 | 96 |

Puni modularni rang dokazuje puni rang izvornih *pohranjenih* realnih koeficijenata nad Q, a ne samo numeričku detekciju. Ne dokazuje neovisnost na solenoidalnim gradijentima. Lokalna kondicija 11_0_7 za spojenu mapu ~3,72e10, a druge krajnje rubne ćelije mogu biti znatno lošije. To nije globalna degeneracija.

## 2. Stvarne dopuštene perturbacije: egzaktni miješani rang 96/96

Napad na prethodni nedostatak. Na svakoj ćeliji uzimamo testno polje `v=f(r,z)e_phi` s n=0 i temporalnim harmonicima `cos(4πlθ)`, `sin(4πlθ)`; f je produkcija `((1-x²)^3 x^i)((1-y²)^3 y^j)`, i,j=0..10 u referentnim koordinatama ćelije. Izvan ćelije nula; na negativnom z odd-refleksija. Vrijedi div v=0, Γ simetrija (R* okreće e_phi), C² rubno spajanje; na osi bubble iščezava barem kubično. Dopuštene su i glatke kompaktne aproksimacije uz kontinuitet u H¹. Nema umjetne sile ili extra energije.

U ortonormalnom cilindričnom okviru jedine nenulte gradijentne komponente su `∂r v_phi=f_r`, `∂phi v_r=-f/r`, `∂z v_phi=f_z`. Zato je meridijanski integrand gradijentne pin/force veze egzaktno `X[phi,r] r f_r - X[r,phi] f + X[phi,z] r f_z`; nema singularnog dijeljenja na osi, a polinomski integrali su racionalni pomnoženi korijenima iz normalizacije Legendreove baze. Zajednički pozitivni faktor Jacobiana/normalizacije ćelije i Fourierove konvencije može se izostaviti za rang, ali ne za normu.

Svaki pohranjeni float32 prebačen je egzaktno modulo prostog broja. Normalizacije `sqrt(2p+1)` za p=0..10 leže u multikvadratičkom polju. Odabrana su dva prosta broja 10559 i 15791 u kojima su svi radikandi 2,3,5,7,11,13,17,19 kvadratni ostaci; konzistentno specijaliziramo korijene prostih faktora i racionalne momente. Nenulti 96×96 minor nakon redukcije znači nenulti minor nad izvornim algebarskim brojevima. Oba neovisna prosta broja reproduciraju:

| ćelija | Xb rang | Xc rang | joint modularni rang | kumulativni rang |
|---|---:|---:|---:|---:|
| 11_5_0 | 48 | 47 | 95 | 95 |
| 11_6_0 | 47 | 47 | 94 | 95 |
| 11_7_0 | 38 | 46 | 84 | 95 |
| 11_7_1 | 12 | 46 | 57 | 95 |
| 12_0_10 | 27 | 48 | 75 | **96** |

Ukupno 3 751 eksplicitna solenoidalna testna stupca. To je egzaktan dokaz da je spojeni linearni funkcional 48 pohranjenih `Xb` i 48 `Xc` redaka neovisan već na toj podklasi. Rani nedostatak ranga nije dokaz degeneracije; druga prostor­na ćelija zatvara posljednji smjer. Odbacuje se prigovor da *pohranjeni* miješani stupci automatski gube smjer nakon nametanja div=0. **Ne tvrdi se** da je `Xb` točni ∇b bez ostatka, da je tangentna pin matrica C4 identična ovoj niti da je to rang konačne slobodne matrice Y_f. Razlike polinoma i punih polja i dalje moraju biti plaćene autorovim B.34 budgetima.

## 3. Kvantitativna pozitivnost stvarnog pohranjenog miješanog Grama

Na `11_5_0` (r∈[100,120],z∈[0,20]) spojena matrica 96×69 696. Izborom 96 stvarnih stupaca (QR samo bira stupce, nije dokaz) dobiva se numerički σ_min 2,499565e-10. Svi odabrani koeficijenti kvantizirani su u cijele brojeve s faktorom 2^60. Egzaktna entrywise granica pogreške ≤ 1/(2·2^60), pa operatorska pogreška ≤ 9/2251799813685248. Nad cijelim brojevima formirano je `B B^T - 2^54 I`: svih 96 vodećih glavnih minora egzaktno je pozitivno frakcijski slobodnom Bareiss eliminacijom (svi dijelovi točno djeljivi). Slijedi stroga donja ograda za puni pohranjeni neponderirani koeficijentni operator:

`σ_min > 262135/2251799813685248 = 1,1641132502404616e-10`.

Budući da r≥100, za odgovarajući meridijanski r-ponderirani normni integral dobiva se donji singularni prag >1,1641132502404616e-9 uz istu konvenciju normiranih polinoma. To nije ovisno o numeričkoj eigensolver toleranciji. Ovaj izvod ne kvantificira solenoidalni funkcionalni rang iz odjeljka 2 i ne dokazuje NS koercitivnost. Na istoj ćeliji pohranjeni eX budget iznosi 1,5125130776183607e-8 (sqrt≈1,22984e-4); to je dopuštena gornja ograda, ne izmjerena pogreška. Naš lokalni strogi prag je znatno manji od te skale, stoga se ne može iz njega samog zaključiti robustan rang punog fizikalnog operatora. Potrebne su stvarne intervalne ograde, ne samo rang.

## 4. Egzaktni globalni algebarski uvjet (B.41)–(B.44)

Nakon montiranja `x=(x_p,x_f)`, neka `Y=[Y_p;Y_f]` bude stvarna spojena matrica svih negativnih stupaca iz B.41; `b=dim F` slobodnih i `k=#Y` stupaca. B.44 za nulto fizičko polje daje `N_ff ≤ 0`, dok B.41 daje `x^T N x>0` za svaki nenulti x s `Y^T x=0`. Pretpostavimo `k≤b`. Ako `Y_f^T x_f=0` za neki nenulti x_f, vektor `(0,x_f)` proturječi tim dvjema ogradama. Stoga je `Y_f^T` injektivna, `k≥b`; zajedno `k=b` i `Y_f` je kvadratna invertibilna. Za svaki stvarni x_p jedinstveno se bira `x_f=−(Y_f^T)^{-1}Y_p^T x_p`. Na toj *istoj* kompletiranoj konfiguraciji B.41 daje potrebni nenegativni N-račun, bez pretpostavke pozitivnosti cijele indefinite matrice. Ovo je koristan neovisni rank-replay uvjet i točno objašnjava zašto sam broj pivota nije dovoljan. Obrnuto, rang sam ne dokazuje B.41, N_ff≤0, točnost montaže ili B.34. Izvorni `count/count.py` zahtijeva n_neg=b, PASS indeksa i finalnog sweepa, pa nedostajući podaci ne smiju biti zamijenjeni sintetičkim pivotima.

Na objavljenom manifestu nema imenovanih generiranih `DONE`, `global_leaf`, `Schur`, `negative_pivots` ili count index.json izlaza. Ulazne datoteke i kod omogućuju ponovno generiranje, ali nisu sami objavljeni završni Y_f. Za neovisni ciljani test treba stvarni konformni indeks x_f, sve negativne stupce Y (ili provjerljiv ekvivalent eliminacije), mapu realnih/kompleksnih kopija i potpise pivota, s hash vezom na ulaze. Bez njih je stvarni globalni rang i potpuna koercitivnost OPEN. Ne miješati naš 96-dimenzionalni funkcionalni rang s dimenzijom globalnog slobodnog prostora koja uključuje portove i njihove kopije.

## 5. Rep: točna geometrijska kontrola (usp. upstream issue #30)

Neovisni egzaktni racionalni test R=165 na svih 2 548 ćelija i svih 75 799 port path imena daje 1 334 unutarnjih, 32 granične i 1 182 strogo vanjske ćelije. Portovi: 75 022 / 210 / 567 u tim sektorima. Samo 27 strogo vanjskih ćelija ima portove (830 unutarnjih, 10 graničnih); svi 1 334 hold file-a su unutra. 119 mapa portova. Svi ID-evi pripadaju točno navedenim ćelijama. To je potvrda popisa i geometrije, **ne** dokaz da su B.29/B.30 i M3 za beskonačne harmonike pokrili sve preostale režime. Nije primijenjena nikakva neautorizirana izmjena izvornog certifikata.

## Zaključak

DOKAZANO za stvarne pohranjene podatke: puni rang spojene gradijentne mape, kvantitativna pozitivna donja ograda odabranog koeficijentnog Grama i puni rang spojene pin/force mape na stvarnim solenoidalnim testnim poljima. NUMERIČKI: kondicija deset ćelija, iznimno loši rubni lokalni omjeri. OPEN: puni fizikalni ostatak B.34, stvarni globalni Y_f i B.41/B.42, konformni indeksi, rep B.29/B.30 i konačni globalni dokaz. Dosad nije pronađen stvarni kontraprimjer; certifikat nije u cijelosti neovisno potvrđen. DRNAS GLOBAL REGULARITY — OPEN; ¾D₃ netaknuto.
