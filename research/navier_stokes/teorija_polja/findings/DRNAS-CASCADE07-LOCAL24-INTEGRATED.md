# DRNAS PHASE07–LOCAL-EVOLUTION24 — integrirani istraživački zapis
13.12.2026. R³ UNKNOWN. Nije dokaz globalne regularnosti. Egzaktni identiteti, uvjetni kriteriji i periodički numerički piloti odvojeni su. Raniji brojevi iz razgovora nisu neovisno ponovno certificirani.

## 07–12: energetska memorija i geometrija kaskade
Za K≤|k|<2K: E_K=||Q_K u||₂²/2, G_K=||∇Q_Ku||₂², E'_K=J_K−νG_K, 2K²E_K≤G_K≤8K²E_K. Za τ=(νK²)^−1, M_K=sup pozitivnog potpisanog rada ∫J na intervalima duljine ≤τ: E_K(t)≤E_K(0)+M_K/(1−e^(−2)). Dokaz: integrirajući faktor, podjela intervala na dijelove duljine τ i integracija po dijelovima pomoću integrala od promjenjivog donjeg kraja do desnog kraja. Pozitivni prijenos može trajati cijeli viskozni interval (PHASE08); ne pretpostaviti obveznu dekoherenciju. J(-u)=-J(u); kvadratni energetski i fazni pokazatelji ne određuju potpisani prijenos.
CASCADE09/10: F_m=||P_{≥m}u||₂²/2, D_m=||∇P_{≥m}u||₂², F'_m=Π_m−νD_m. Prazan rep na K može se naknadno napuniti preko međuskala, pa F_{2K}(t+τ)≤qF_K(t) nije univerzalno. Za kritični mF_m/ν² potrebna bi bila kontrakcija q<1/2 uz kontrolu ostatka i međuvremena. Pilot 48³: F_4(0)=0, F_8(τ_4)≈0.002728019; na 32³ 0.002740726. 
TENSOR11/GEOMETRY12: L=P_{<K}u, H=P_{≥K}u; S=P_{≥2K}(L⊗H+H⊗L+H⊗H). P_{≥2K}(L⊗L)=0. Q=||(-Δ)^(-1/2) P div S||₂²≤||S||₂²/2 jer S je simetričan (u bazi k/|k|, samo off-diagonal elementi prvog stupca ulaze u P, a Frobeniusova norma broji ih dvaput). c=Π_{2K}/sqrt(D_{2K}Q), uz c=0 ako nazivnik nula. F'_{2K}+4νK²F_{2K}≤(c_+)² Q/(2ν). Mali empirijski χ=Q/||S||² nije univerzalan (konstruirane konfiguracije blizu 1/2, pilot 64³ ~.4911). Ograda koristi dijagnosticirani izvor, ne zatvoren apriorni model.

## 13–15: deformacija, momenti, regeneracija
STRAIN13: za L=P_{<m}u, H=P_{≥m}u, Π=−<H,(L·∇)L>−<H,(H·∇)L>. Transport H energijski je antisimetričan. Drugi član =−∫ H^T sym(∇L)H. Exact slack: F'+νm²F=(c_+)²Q/(2ν)−(ν√D−c_+√Q)²/(2ν)−ν(D−2m²F)/2−(-Π)_+, uz Q za isti projicirani operator. Svi gubici nenegativni. Pilot 48³ potpisani rad stvaranja +.021446, deformacije −.000531; nije univerzalni znak.
MOMENT14: μ=D/(2F), P=||ΔH||₂², V=P/(2F)−μ²≥0. Za F>0, F'=J−2νμF; μ'=(J₂−μJ)/F−2νV, J₂=<−ΔH,B>. W_s=2F μ^s, 0<s<1, kontrolira ||H||_{Ḣ^s}² Jensenom. Uniformna kontrola W_s za s>1/2 uz ukupnu energiju dovoljna za subkritični Serrinov nastavak; nije dokazana. Pilot viskozni član poništava ~83–98% integriranog potpisanog spektralnog pomaka u odabranim slučajevima, povezani scaling pokusi nisu neovisni.
FEEDBACK15: B=−P(u·∇u), Aop=−Δ; DB(u)[v]=−P(v·∇u+u·∇v). J=<H,B>. J'=||QB||₂²+<H,DB(u)[B]>−ν(<Aop H,B>+<H,DB(u)[Aop u]>). Za cijeli sustav <u,B>=0 i ||B||²+<u,DB[B]>=0; ne vrijedi pojedinačno za rep. Viskozna korekcija J' nema zajamčen znak. Raniji pilot 32³: +1023.196−959.405−8.820≈54.971; energija repa istodobno pada. Nije prostorno konvergiran.

## 16–19: trijadna i potpisana memorija
TRIAD16: T_kp=−Re[i(p·û_{k−p})(conj(û_k)·û_p)] antisimetričan za realno solenoidalno polje. J_m=Σ_{|k|≥m,|p|<m} T_kp. T' +νwT=N, w=|k|²+|p|²+|k−p|²≥3m²/2. Na R³ zamijeniti sume integralima i opravdati Fubini, konvergenciju i normiranje. Ispravljeno maskiranje rubnih modova od TRIAD16; stariji pokusi zahtijevaju ponovni audit.
QUARTIC17: N_m=−<QB,(u·∇)L>−<H,(B·∇)L>−<H,(u·∇)(I−Q)B>. Ako H(0)=0, F(0)=F'(0)=0 i F''(0)=||QB(u0)||². Dvostruka memorija za apsolutne aktivnosti daje jezgru (e^(−bt)−e^(−at))/(a−b), a=2νm²,b=1.5νm², integral 1/(3ν²m⁴). Ograda regeneracije O(m^(3−ε)) bila bi dovoljna uz odgovarajući početni rep, nije dokazana. Pilot prazan rep 24³/32³ F(T) .236176/.236028.
SIGNED18: grupirati T,N u X_w,Y_w; X'_w+νwX_w=Y_w. Exact formula F(t)=e^(−at)F(0)+Σ h_w(t)X_w(0)+∫Σ h_w(t−s)Y_w(s)ds−ν∫e^(−a(t−s))(D−2m²F)ds, h_w=(e^(−νwt)−e^(−at))/(a−νw), kontinuirani limit za jednake stope. h_w pada s w, parcijalne sume potpisanog Y čuvaju poništavanja. Pilot 16³ pojačan: stara ograda 5.573822, grupirana 2.602196, stvarna 2.565130. MEMORY19 predlaže supremum pozitivne vremenske primitive kumulativnog Y kroz prozore ≤τ_m i kritični Θ=M/(ν³m) uz punu R³ integralnu konvenciju. Konstanta iz razgovora zahtijeva neovisnu provjeru; diskretni uzorci nisu certifikat. Ne miješati normiranje prostornim prosjekom T³ s integralnim R³ normiranjem. Nema univerzalnog pada Θ.

## 20–23: lokalna i relativna energija te tlak
LOCAL20: e=|u|²/2, ∂t e+div((e+p)u−ν∇e)=−ν|∇u|².
COMOVING21: za fiksni prozor φ, b=∫φu/∫φ, w=u−b, E=∫φ|w|²/2; E'=∫|w|²u·∇φ/2+∫p w·∇φ+ν∫|w|²Δφ/2−ν∫φ|∇u|². Za pomični X'=b u transportnom članu zamijeniti u s w. ∫φw=0 poništava ubrzanje referentnog sustava i jednoliku tlačnu silu. Tlak ostaje nelokalan; −Δp=∂ij(w_iw_j) za prostorno konstantni b. Pilot uniformnog boosta (8,−4,3) razlika E(T) ~9.1e−9; to nije R³ certifikat.
PRESSURE22: za izvor u_i u_j izvan B_R, R≥2r, prozor u B_r: ||H_far||∞≤C E0/R⁵ i |J_far|≤C r^(5/2)√E_r E0/R⁵. Uz τ_r=r²/ν, kritični integrirani rad ≤ C E0^(3/2)r^(7/2)/(ν³R⁵), nestaje za fiksni R. Nije dokaz za R~r. Za alternativni izvor g=tr((∇u)²)=|S|²−|ω|²/2, |g|≤|∇u|², Hessian Newtonove jezgre opada kao R^−3.
PRESSURE-SHELL23: za fiksno središte, R_j=2^j R, R≥2r, prstenovi R_j≤|y−X|<2R_j i isti završni trenutak t, integrirani relativni rad/(ν²r)≤C√A_r Σ_j(r/R_j)² d_{2R_j}; A_r=sup E/(ν²r), d_l=(νl)^−1 ∫_{max(0,t−l²/ν)}^t ∫_{B_l}|∇u|². Dokaz: ||H_j||∞≤C R_j^−3 ∫shell |∇u|², |∇p_j(x)−∇p_j(X)|≤r||H_j||∞, ||w||_{L¹(φ)}≤C r^(3/2)√E. Dvije dekompozicije tlaka nisu iste po pojedinim ljuskama. Periodički pilot ne certificira R³ Newtonovu ogradu. Pomični prozor zahtijeva zasebnu kontrolu geometrije. Pozitivan ili negativan rad obje su moguće opcije. Pilot jakog polja r=.65: +.0717381−.1371981+.0223097≈−.0431503. Za relativnu brzinu na B_r Poincare/interpolacija daju ∫∫|w|³/(ν²r²)≤C A_r^(3/4)d_r^(3/4) uz neponderirani prostorni prosjek i odgovarajuće definicije.

## 24: zajednička evolucija energije i gradijenata
A=∇u (A_ij=∂j u_i), H=Hess p. D_t A=−A²−H+νΔA.
G_r=∫φ|A|²/2, E_r=∫φ|u−b|²/2. Za fiksni prozor:
G'_r=−∫φ A:A²−∫φ A:H+∫(|A|²/2)u·∇φ+ν∫(|A|²/2)Δφ−ν∫φ|∇A|².
Pressure boundary: −∫φ A:H=∫∂iφ A_ij ∂j p, jer ∂i A_ij=0. Globalni tlak ne doprinosi kvadratu gradijenta; lokalni rubni član nije nužno malen. Za pomični prozor X'=b zamijeni u sa w u konvektivnom transportu i koristi istu φ u svim članovima.
D_r=2G_r, d_r^φ(t)=(νr)^−1∫_{max(0,t−τ_r)}^t D_r(s)ds. Za fiksni prozor, d'_r=(D_r(t)−1_{t>τ_r}D_r(t−τ_r))/(νr). Jednadžba E_r'+νD_r=transport+tlak+difuzija zatvara knjigovodstvo (E,G,d), ne nelinearnu apriornu ogradu. Znak −∫φ A:A² nije određen.

Negativna kontrola kontrakcije po radijusu: glatko solenoidalno neparno početno polje u=curl parnog kompaktnog vektorskog potencijala, skalirano i podržano u B_δ s δ≪r/2, ima b=0 u radijalnom prozoru. Za φ_r(x)=φ(x/r), φ(0)=1, E_{r/2}/E_r→1 kad δ/r→0, pa (E_{r/2}/(ν²r/2))/(E_r/(ν²r))→2. Trenutna univerzalna kontrakcija po radijusu nije moguća. Ovo nije singularnost ni isključenje vremenski odgođenog kriterija.

### Izvršeni LOCAL24 pilot, T³ 2π, T=.06
Četiri Fourier-Galerkin RK4 proračuna, seed42, iste početne niske Fourierove frekvencije, strogi mask |k_i|<N/3, dvostruka dijagnostička mreža, prozor (1−|x−X|²/r²)_+^5, X=(1.2,2.1,3), r=.65/1.3/2.6. Jedinice integralne (ne prostorni prosjek). 9 vremenskih uzoraka po prozoru. Računat rezidual Galerkinova odsijecanja. d_partial je integral samo dostupnog T=.06, nije puni viskozni prozor ni CKN kriterij.

|N|amp|ν|steps|r|E0→E(T)|G0→G(T)|d_partial|
|---|---|---|---|---|---|---|---|
|24|6|.4|16|.65|.287724→.169120|11.442536→6.814201|4.097632|
|32|6|.4|16|.65|.287753→.172585|11.442751→6.943988|4.128559|
|32|6|.4|32|.65|.287753→.172585|11.442751→6.943986|4.128559|
|24|12|.2|32|.65|1.150895→1.035134|45.770143→43.176044|38.953663|
|24|12|.2|32|1.3|24.871863→20.076663|373.058133→356.902073|163.646980|
|24|12|.2|32|2.6|362.069304→284.681888|3701.514074→3770.152820|842.873166|

E pada u svih 12 prozora; G raste u jakom slučaju r=2.6. Najveći apsolutni defekti diferencijalne bilance nakon dodavanja Galerkinova reziduala: E .0561711, G .4088042; rubnog tlačnog identiteta .0334243. Nisu strojna preciznost zbog prostorne kvadrature kompaktnog prozora. Na N32 r=.65, E(T) razlika dt/2 3.95e−8; prostorna razlika 24→32 ~2%. Najjači slučaj nema prostornu konvergenciju, veliki integrirani Galerkinov ostatak u G (+84.0077 za r=2.6); rast G ne proglašavati pouzdanim kontinuumskim rezultatom bez dodatne provjere. Egzaktna PDE formula ne ovisi o pilotu.

## Sljedeća meta
Zasebna kontrola kvadrature prozora, N48/64 za isti najjači ulaz, puni viskozni intervali, više centara i neovisni ulazi. Analitički: vremenski odgođena lokalna kontrakcija s kontroliranim ulaznim radom, rubnim tlakom, kumulativnom disipacijom i gibajućim sredinama; ne pretpostavljati uniformnu malu koncentraciju. CKN/Serrin most samo uvjetan. R³ UNKNOWN. EXIT71 posebna grana, nije izmijenjena. Nema native Core/runtime ili automatika promjene. Sirovi kodovi i JSON 07–24 te binarni objedinjeni PDF ostaju lokalni; ovaj zapis integrira nalaze, ne zamjenjuje sirove priloge.
