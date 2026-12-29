# DRNAS — certifikat cijele klase početnih stanja do sigurnog bazena
30.12.2026. Nastavak STATE_GRAPH_SAFE_BASIN.md. **Egzaktne dovoljne hipoteze na R³, bez pretpostavke postojanja stvarne buduće putanje. Globalna regularnost svih konfiguracija OTVORENA.**

## 1. Referentni razvoj i puni rezidual

Neka je w(t) proizvoljna dovoljno regularna solenoidalna referenca na [0,T], ne nužno egzaktno rješenje, s punim rezidualom
r=w_t+νLw−N(w), N(w)=−Π[(w·∇)w], L=−Δ.
Pretpostavljamo w je kontinuiran u potrebnom H^s i da su integrali dolje konačni; nema budućih podataka o stvarnoj putanji u. Referenca može biti polinomski jet, PDE približna putanja ili točno posebno rješenje. Galerkinov rezidual sam nije kontinuumski rezidual; pri korištenju numerike treba uključiti i izvanrezne modove i pogreške.

Za svaki u₀∈H^s_σ(R³), s>5/2, lokalna NS daje maksimalnu putanju u. Stavimo h=u−w, U_h=||h||₂², Z_h=||∇h||₂², A_h=||Lh||₂². Točna razlika:
h_t+νLh=−Π[(w·∇)h+(h·∇)w+(h·∇)h]−r.

Uvedi poznate nenegativne funkcije
b(t)=||S(w)||_{∞,op},
B(t)=2||∇w||_{∞,op}+C_S||∇²w||₃,
ρ(t)=||r||₂,
K=C_S^(3/2), gdje je C_S Sobolevljeva konstanta iz sigurnog bazena. Sve su iz reference, ne iz stvarne budućnosti.

## 2. Dvije kompatibilne ograde, isti h

Kinetička razlika ima puni potpisani zakon
U_h'/2+ν Z_h=−⟨h,S(w)h⟩−⟨h,r⟩.
Zadržavanje svih članova je egzaktno. Za neovisne promjene početnog stanja s ||h(0)||₂≤d, ||∇h(0)||₂≤e slijedi
sqrt(U_h)≤D(t)=exp(∫₀ᵗ b)[d+∫₀ᵗ exp(−∫₀ˢ b)ρ(s)ds].
Korijen na nuli provjerava se regularizacijom sqrt(U_h+ε²) i ε↓0. Nema dijeljenja s nestajućom fizičkom veličinom.

Puna enstrofijska diferencijacija:
Z_h'/2+ν A_h=⟨Lh,DN(w)[h]+N(h)−r⟩.
Integracija po dijelovima u DN daje egzaktno tri preostale kontrakcije:
-∫ ∂_k h_i ∂_k w_j ∂_j h_i
-∫ ∂_k h_i ∂_k h_j ∂_j w_i
-∫ ∂_k h_i h_j ∂_k∂_j w_i .
Transportna kontrakcija s w_j ∂_j∂_k h_i egzaktno se anulira inkompresibilnošću. Nije pretpostavljeno da je individualni transport svugdje prigušujući. Ove tri kontrakcije zajedno su odozgo ≤B Z_h, primjenom operator-norme ∇w i ||h||₆≤C_S sqrt(Z_h). 
Samonelinearni član ≤K(U_h Z_h)^(1/4) A_h, kao u STATE_GRAPH_SAFE_BASIN.md, a rezidual ≤(ν/4)A_h+ρ²/ν.

Na sektoru K(U_h Z_h)^(1/4)≤ν/2 dobivamo
Z_h'/2+(ν/4)A_h≤B Z_h+ρ²/ν.
Odatle uz početnu ogradu e:
Z_h≤E(t)=exp(2∫₀ᵗ B)[e²+(2/ν)∫₀ᵗ exp(−2∫₀ˢ B)ρ(s)² ds].

D i E su nenegativni i nerastući unatrag (monotono nerastući nije pretpostavka o stvarnom h). Iz građenja su neopadajući. Uvedi dva stroga testa:

**(I) K[D(T)²E(T)]^(1/4)<ν/2.**

Na stvarnom lokalnom prefiksu početni produkt je ispod praga. Pretpostavimo prvi izlazak do T. Do tog trenutka vrijede obje gore izvedene ograde, pa se produkt ne može približiti pragu zbog (I), kontradikcija. H¹ norma h je omeđena do T, referenca w je regularna na [0,T], stoga H¹ kriterij nastavka daje postojanje u i kroz T. Ne pretpostavljamo glatkoću do T. 
Zatim

**(II) (||w(T)||₂+D(T))(||∇w(T)||₂+sqrt(E(T))) < ν²/(4K²).**

Trokutna nejednakost daje ||u(T)||₂||∇u(T)||₂<ν²/(4K²), tj. ulazak u prethodni sigurni bazen UZ<(ν/(2K))⁴. Globalna regularnost slijedi za svaki u₀ iz opisane klase (d,e), čak ako su stvarne perturbacije međusobno neovisne u fazama i geometriji. Test (I) sam jamči zajednički glatki prefiks; (II) dodaje budući globalni zakon. Ako test ne prođe, klasifikacija je neodređena, ne singularna.

Ovo je a posteriori certifikat na osnovi **punog** kontinuumskog reziduala i dvaju početnih normi; razlikuje se od ograničenog Galerkinova usporednog testa. Svi dokazi koriste običnu energiju, ne dodatnu rezervu ¾D₃.

## 3. Jača obitelj oko stvarnog globalno regularnog razvoja, čak s golemom početnom enstrofijom promjene

Ako je w egzaktno glatko NS rješenje, ρ=0. Stavimo b_T=∫₀ᵀ b, B_T=∫₀ᵀ B. Tada D(t)=d exp(∫b), E(t)=e² exp(2∫B). Test (I) je ekvivalentan

d e < [ν²/(4K²)] exp(−b_T−B_T).

To nije uvjet male početne H¹ ili H^s norme perturbacije: radi se o zajedničkom kritičnom produktu. Može pokriti vrlo mali L² i proizvoljno velik gradijent. 
Zadržimo sada stvarnu viskoznu cijenu kad r=0:
Z_h'+ν A_h≤2B Z_h.
Cauchy daje Z_h²≤U_h A_h (ne koristiti novi dissipacijski budžet). Za d>0, e>0, G(t)=exp(2∫₀ᵗ B), ar U=d²exp(2∫b),
Z_h'/2 ili logističku formu direktno: (Z_h/G)'≤−ν(G/ar U)(Z_h/G)².
Rješavanjem skalarne nejednakosti uz dokazani prefiks,
Z_h(T)≤G(T)/[e⁻²+ν∫₀ᵀ G(s)/ar U(s) ds]
≤ d² exp(2b_T+2B_T)/(ν T).
Ako h=0, to je trivijalno; kod eventualnih nula Z_h, usporedba s nenegativnim logističkim rješenjem nastavlja bez dijeljenja.

Dakle završna ograda gradijenta **ne mora ovisiti o ogromnoj početnoj e**, a dovoljni krajnji test glasi
(||w(T)||₂+d exp(b_T)) (||∇w(T)||₂+d exp(b_T+B_T)/sqrt(νT)) < ν²/(4K²).

Za svaku globalno regularnu referencu w na R³ znamo iz prethodnog teorema da u nekom konačnom T>0 ulazi strogo u sigurni bazen. Na tom glatkom prefiksu b_T,B_T su konačni (za dovoljno regularnu referencu, npr. s≥4; lokalni H^s stabilnost za s>5/2 zasebno je dovoljna za običnu otvorenost). Stoga postoje pozitivne konstante d_* i M_* ovisne samo o referenci, ν,T, za koje su sva glatka solenoidalna početna polja
u₀=w(0)+h₀,
||h₀||₂<d_*,   ||h₀||₂||∇h₀||₂<M_*
globalno regularna. Ovo je eksplicitno dokaziv širi tip susjedstva, ne samo mala H^s kugla. 

Na primjer uz bilo koji nenulti χ∈C_c^∞(R³), 
h_n=n^(−α) curl[n⁻¹ χ(x)sin(nx₁)e₃], 1/2<α<1.
Ova su polja solenoidalna glatka kompaktna. ||h_n||₂=O(n^−α)→0, ||∇h_n||₂∼c n^(1−α)→∞, ||h_n||₂||∇h_n||₂=O(n^(1−2α))→0. Dominantna oscilirajuća komponenta u gradijentu ima nenulti normirani L² limes po Riemann–Lebesgue. Za sve dovoljno velike n gornji certifikat vrijedi oko bilo koje opisane regularne reference: početna enstrofija i H^s norma mogu biti proizvoljno velike, a buduća putanja ipak dokazivo ulazi u sigurnu klasu. Ne pripisuje se to samoj maloj L² normi; nužan je i zajednički produkt.

## 4. Egzaktni primjer obitelji izvan početnog sigurnog bazena (odvojeni torus)

Na 2π T³ sa srednje-nultom volumenskom normom i važećom periodičkom Sobolevljevom konstantom C_T, uzmi točno smično rješenje w=A e^(−νt)sin y e_x, A može biti proizvoljno velik. N(w)=0, r=0.
b≤A e^(−νt)/2, B≤(2+C_T)A e^(−νt),
b_∞+B_∞≤(5/2+C_T)A/ν. K_T=C_T^(3/2).

Za svaku srednje-nultu glatku solenoidalnu perturbaciju h₀ s
||h₀||₂ ||∇h₀||₂ < [ν²/(4K_T²)] exp[−(5/2+C_T)A/ν]
test (I) vrijedi za svako konačno vrijeme, bez obzira na geometriju i individualni gradijent. Zato su svi članovi te klase globalno glatki. Ovo je matematički potpun budući razvoj klase u smislu postojanja, ne tvrdnja da su im funkcionalne putanje identične. Provjera ne prenosi torus u R³.

## 5. Veza s cjelovitim grafom

Svaki certifikat opisuje otvorenu obitelj početnih polja i dokazivi ulazak u sigurni bazen. Uvjeti zavise samo o fiksnoj referenci, njezinu punom rezidualu i početnim normama promjene. Kod sukcesivnih certifikata početna pogreška idućeg prefiksa mora biti stvarna krajnja ograda prethodnog, ne resetirana na nulu.

Ostaje dokaz da neka takva obitelj ili opći fizikalni kriterij pokrije cijeli X, uključujući putanje koje nisu poznate kao regularne i potencijalni gubitak lokalizacije. Ovaj rezultat ne tvrdi da su sve perturbacije male u traženom produktu niti rješava globalnu regularnost. FIZIKA FIRST. ¾D₃ netaknuto.
