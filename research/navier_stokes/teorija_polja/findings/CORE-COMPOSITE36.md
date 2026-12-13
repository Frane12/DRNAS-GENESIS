# COMPOSITE36 — dva razmaknuta Gaussova vrtloga oko okomitih osi
13.12.2026. Nastavak CORE-COMPOSITE35, R3-33/34, BRIDGE31/32 i SIGNED30. Pregledani noviji COMPOSITE43/44 i TAIL30. Neforsirani puni NS na R³, ν=.08, fizičke Lebesgueove norme i unitarni Fourier. Dovoljni certifikati konkretne obitelji prema analitičkim premisama roditeljskog SIGNED30 teorema; bez neovisne stručne recenzije ili tvrdnje o bibliografskoj novosti. Opći R³ OPEN.

## 1. Geometrijski različiti početni podatak i referenca
J1 x=e_z×x, J2 x=e_x×x, c1=D e_y, c2=−D e_y, D>0. U početku u0=A J1(x−c1)e^(−|x−c1|²/2)+B J2(x−c2)e^(−|x−c2|²/2), A,B>0. Solenoidalno, Schwartz, različite osi i središta; puna referenca nije osnosimetrična. Razmak je 2D (u jedinicama početne širine 1). v_i su točne toplinske evolucije, w=1+2νt; n_i=N(v_i,v_i), N(a,b)=−P_Leray[(a·∇)b]. Dvije reference: p=v1+v2 (heat), ili p=p1+p2, p_i=v_i+d_i, d_i=t n_i (tangent). Tangent nije puni prvi Duhamelov integral niti NS rješenje. Svi međucentarski nelinearni članovi ostaju u punom rezidualu.
Fourierovi tragovi v_i su azimutalni (J_i ξ) s radijalnom amplitudom i translacijskom fazom e^(−ic_i·ξ). n_i su poloidni, smjer P_ξ ξ_{h,i} s ξ_{h,i}=ξ−e_i(e_i·ξ), e_1=e_z,e_2=e_x. Unutar svakog para v_i,n_i ortogonalni za sve radijalne Fourierove težine. Između centara v1·v2 u Fourierovu integrandu proporcionalan je −ξ_x ξ_z, dok v1·n2 i v2·n1 imaju faktore ξ_x ξ_y odnosno ξ_z ξ_y, pomnožene radijalnim funkcijama i fazom koja ovisi samo o ξ_y. Zato se i ti integrali egzaktno poništavaju parnošću. Ne pretpostavljamo ortogonalnost n1,n2. Posebno je E0=(A²+B²)π^(3/2)/2, a za Fσ(p)=<p,(I−exp(σΔ))p>/2 vrijedi Fσ(p)=Fσ(v1)+Fσ(v2)+Fσ(d1+d2). Ovo nije opća tvrdnja za proizvoljne osi i smjerove translacije.

## 2. Egzaktni međuvrtložni Gaussovi momenti
U skaliranim koordinatama X=(x,y,z)=x_phys/sqrt(w), d=D/sqrt(w), q=d², r1=X−d e_y, r2=X+d e_y, a=J1 r1, b=J2 r2. Izravno diferenciranje u tim koordinatama daje neprojicirani zbroj advekcije
F=(J2−b r2ᵀ)a+(J1−a r1ᵀ)b
=(z(1−2d²+2dy),0,x(1−2d²−2dy)).
F_phys=(v1·∇)v2+(v2·∇)v1=AB w^(−9/2)e^(−|X|²−d²) F.
Gradijent ima polinomski faktor ∇_X F−2F Xᵀ, dodatni w^−1/2. Križni tenzor T_phys=v1⊗v2+v2⊗v1=AB w^−4 e^(−|X|²−d²)(a bᵀ+b aᵀ).
Gaussova mjera s gustoćom proporcionalnom e^(−2|X|²) ima nezavisne komponente, parne momente (2k−1)!!/4^k, neparne nula. Iz egzaktne simboličke polinomske ekspanzije (derive_cross.py) slijedi:
||F_phys||₂²=A²B²(π/2)^(3/2) w^(−15/2)e^(−2q) (2q²−3q/2+1/2);
||∇F_phys||₂²=A²B²(π/2)^(3/2) w^(−17/2)e^(−2q) (10q²−13q/2+5/2);
||T_phys||₂²=A²B²(π/2)^(3/2) w^(−13/2)e^(−2q) (2q²+7/8).
To su norme neprojiciranog advekcijskog polja i tenzora, a gornje ograde projiciranog reziduala u L², gradijentu i homogenom H^-1 (Leray kontrakcija, ||Λ^-1 P_Leray div T||₂≤||T||₂). Nema zanemarivanja tlaka. Na cijelom prozoru uzima se maksimum konveksnih kvadratnih polinoma na krajevima q-intervala, opadajuće potencije w na lijevom, rastući e^-q na desnom kraju. Za e^-q racionalna gornja ograda recipročni pozitivni Taylorov red do stupnja 47. Pri A=B=.62, D=2, t=0: gornje norme međuvrtložnog doprinosa .0508532011, .1154148482, .0566406515; prema početnoj grubljoj radijalnoj trokutastoj ogradi oko 11.01, 38.11, 2.94 puta uže. Nisu to omjeri stvarnog PDE reziduala ili stvarne pogreške.

## 3. Puni rezidual i geometrijski strain
R=p_t−νΔp−N(p,p) = R1+R2−N(p1,p2)−N(p2,p1). Za R_i vrijede pojedinačne COMPOSITE35 ograde. Križni v1,v2 točno integrirani gore. Za preostale križne članove iz koda, X,Y=(1,2),(2,1), V_X≥||v_X||∞, G_X≥||∇v_X||∞,F, H_X≥||∇²v_X||∞,F, D_Yj≥||∇^j d_Y||₂, M_Xj≥||∇^j d_X||∞,F:
r0 dodatno ≤Σ(V_X D_Y1+G_X D_Y0+M_X0 D_Y1);
r1 dodatno ≤Σ(2G_X D_Y1+V_X D_Y2+H_X D_Y0+M_X1 D_Y1+M_X0 D_Y2);
r_-1 dodatno ≤Σ(2V_X D_Y0+M_X0 D_Y0).
Leibniz, trokut i dualni tensor estimate; križni nelinearni korekcijski doprinosi nisu zanemareni, niti im pripisana Gaussova lokalnost (Leray daje nelokalne repove).
Za svaku točku barem jedan centar udaljen je ≥D. Toplinska strain norma pojedinačno ≤A_i w^−5/2 (r/2)e^−r/2 s r=|x−c_i|²/w; funkcija pada za r≥2. Ako D²/w_right≥2, jednu od dviju strain normi smanjujemo ovim repnim faktorom; uzima se maksimum dviju mogućnosti i minimum s običnim zbrojem. Korekcije dodaju (M_11+M_21)/2 kao u COMPOSITE35, Hessijani se zbrajaju. Ove ograde vrijede prostorno i vremenski, ne samo u čvorovima.

## 4. A posteriori prijelaz u kritičnu zonu
R3-33/34 i COMPOSITE35 daju zasebne prenesene a=||u−p||₂,b=||∇(u−p)||₂ s punim rezidualom. Prvi prolaz ab<2πν², dualna L² apsorpcija, disipativna b' ograda i konkavna tangenta kao u roditeljskom izvodu. Nema resetiranja pogreške, niti pretpostavljene egzistencije preko mogućeg kraja: stroga cijeloprozorska majoranta i standardna H¹ teorija daju glatki prefiks.
Acal(u)=sup_{σ>0} Fσ(u)/(ν² sqrt σ), Acal(p)≤π^(3/2)(A²+B²)g_*/(2ν² w³)+m_* (D_10+D_20)(D_11+D_21)/(2ν²). BRIDGE31 transfer i SIGNED30 gate: (sqrt(Acal_p,upper)+sqrt(m_*ab/(2ν²)))²<294.8679 dovoljan za globalni nastavak (analitičke premise roditeljskog SIGNED30, ne neovisna recenzija). Konstante ponovno provjerava uvoz composite35. Na početku Acal je neovisan o D u ovoj posebnoj geometriji; racionalna donja ograda pri σ=.46 pokazuje da su svi sedam netrivijalnih prolaza započeli izvan SIGNED30 dovoljne zone (gornja granica praga 294.8685762839 iz BRIDGE31).

## 5. Izvršeni rezultati
22 konfiguracije, 11 početnih parova × 2 reference, 1143 prihvaćena racionalna prozora, 9 ENTRY od toga 7 stvarnih prijelaza i 2 već pri t=0. Svaki prozor ima θ<1 i window_ratio<1; svaki ENTRY gate<294.8679. Ovo nisu 22 neovisna PDE pokusa. h=.005, polovičenje do deset puta, T_cap=.6. Rezultati (decimalni prikazi, odluke racionalne):
|A|B|2D|ref|T entry|donji početni kritični izraz|gornji završni izraz|
|---:|---:|---:|---|---:|---:|---:|
|.62|.62|8|tangent|.055|301.661035|294.719171|
|.62|.62|4|tangent|.070|301.661035|294.515819|
|.62|.62|5|tangent|.060|301.661035|294.383826|
|.62|.62|6|tangent|.055|301.661035|294.737526|
|.63|.63|6|tangent|.185|311.470512|294.715525|
|.63|.63|8|tangent|.180|311.470512|294.825981|
|.70|.55|8|tangent|.170|310.960419|294.678324|
|.60|.60|2|obje|0|282.512936|282.513019|
Za .63,.63,2D=6: a≤.018750010455,b≤.074112161943, peak error ratio .0347132434. Heat-only za svih sedam netrivijalnih ulaza ne uspijeva zatvoriti korištene ograde. .64+.64 i .65+.65 na razmaku 8 te .62+.62 na razmaku 2 ne prolaze ni s tangent. Nisu dokazi singularnosti ili neulaska drugom metodom. Preliminarna gruba trokutasta radijalna ograda imala je neuspjeh tangent pri .62+.62, 2D=4; egzaktni polinomski momenti taj isti primjer zatvaraju. Ovdje nije poboljšan maksimalni ukupni intenzitet jednovrtložnog COMPOSITE35 (.91), nego proširena geometrija na dva usporediva vrtloga. Nema tvrdnje o optimalnom pragu.

## 6. Most prema paralelnim COMPOSITE44 i TAIL30
Ovo je analitička posljedica, ne novi zasebni numerički test. Na već certificiranom prefiksu izračunaj M≥sup||∇u||₂ iz reference i b_window; npr. .63+.63, razmak 6, t≤.185 daje M<3.328 u racionalnom postprocessingu (koristi ortogonalnost toplinskog dijela i korekcija pod gradijentnom Fourierovom težinom i trokut za d1,d2). Za bilo koje solenoidalno polje z=u ili z=P_{≥Q}u, ||∇z||₂≤M. TAIL30 s w_K=P_{≥K/4}z daje ||w_K||₂≤4M/K i D,D_w≤M², pa |J_K(z)|≤4sqrt(10)c M³ K^-1/2, gdje c=c_B C_S iz TAIL30. Za potpisani eksponencijalni impuls iz COMPOSITE44, duljine τ≤1/(νK²), 0≤weight≤1 i R≥0, slijedi
(K/ν²)[∫ weight(J_K(z)−νR)]_+ ≤ 4sqrt(10)c M³/(ν³ K^(3/2)).
Dakle na već certificiranom prefiksu moguće je ograničiti sve dovoljno visoke skale tim jednim H¹ budžetom. Ne dokazuje se jednoliki M preko potencijalnog singularnog vremena, ne pretpostavlja se uniformna koherencija χ, i ne zatvara se opća kritična rekurzija. COMPOSITE44/TAIL30 ostaju zasebni uvjetni mehanizmi i nisu premise globalnog ulaza u odjeljku 4.

## 7. Reprodukcija
Iz evidence/CORE-COMPOSITE36: PYTHONPATH=../CORE-COMPOSITE35:../CORE-GAMMA-R3-33:../CORE-GAMMA-R3-34 python composite36.py; python derive_cross.py (SymPy samo za simboličke momente). Izvršena glavna racionalna skripta blob f716c6fc8307e35873563b0ab475a51d0a687c96, SHA256 4d796725f745eef71c4b61447aec7c894c3dfd4b8528b85f9dd19f4c01ebc9b1; derive_cross.py blob 94d7380917bff4050873ff8ccd67ce2a3473a330, SHA256 e2b0e059dfb325858a29658ea2b0415dbf648740a9fd094128319295425da4cb; JSON SHA256 e40c674b0e41e6c03e52d80e03f41130218e7f0ac689d65763d2825e481e0b74. Preliminarna coarse skripta i JSON ostaju u lokalnom reprodukcijskom paketu. Nema novog DNS-a, native Corea, izmjene PDF-a ili neovisne recenzije. Sljedeće: egzaktne Gramove ograde za proizvoljne orijentacije/središta, uključiti puni križni Duhamelov član (sada je križna interakcija u rezidualu), kontrolirati sve relevantne kritične prozore iz COMPOSITE44 s novim referencama. Opći R³ OPEN.
