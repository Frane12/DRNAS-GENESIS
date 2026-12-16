# TRANSFER-PHASE / P0 — prostorni tok, fazno napajanje i viskozna memorija
16.12.2026. Sinteza FIELD-TRANSFER01, FIELD-SCALE-FEEDING-CAPACITY, FIELD-SCALE-AVERAGE-BUDGET, RAW08/TAIL-GAP01 i HARMONIC-COST07 6.48R. EGZAKTNI identiteti, UVJETNI most do P0. Global R³ OPEN. Bez tvrdnje bibliografske novosti, novog DNS-a ili certificirane univerzalne premise.

## 1. Isti fizički prijenos u prostoru i spektru
Na glatkom opadajućem nestlačivom neforsiranom NS prefiksu R³, ν>0, e=|u|²/2:
∂t e + div[(e+p)u−ν∇e]=−ν|∇u|². Za fiksni volumen V integral daje potpisani rubni tok i unutarnju disipaciju. Za fiksni oštar Fourierov rez K>0, L=P_{<K}, l=Lu, h=(I−L)u, τ=L(u⊗u)−l⊗l. Lokalna bilanca l glasi
∂t(|l|²/2)+div[(|l|²/2+Lp)l+τ l−ν∇(|l|²/2)]=−π_K−ν|∇l|²,
π_K=−τ:∇l. Ortogonalnost i ukupna bilanca daju F_K'=∫π_K−νG_K, F_K=||h||₂²/2, G_K=||∇h||₂². Oštri filter nije pozitivan prostorni prosjek; π_K nije putanja pojedinačnog paketa. Ukupni tlak nema neto globalni rad na solenoidalnoj l ili h, ali lokalni tok tlaka ostaje.

Neka f_K=−P_{≥K}Π div(l⊗l), J_K=<h,f_K>, H_K=−∫h·(h·∇)l. Π je Leray. Puni transport h po l i po h daje nulu integracijom po dijelovima. Zato ∫π_K=J_K+H_K. Za C_K=||(-Δ)^(-1/2)f_K||₂, definiraj α_K=J_K/(C_K sqrt(G_K)) kad nazivnik >0, inače 0. Parseval/Cauchy daje |α_K|≤1 i egzaktno
F_K'=α_K C_K sqrt(G_K)+H_K−νG_K.
α_K je normirana realna korelacija izravnog izvora, ne samo faza jednog moda niti ukupni prijenos. H_K zadržava predznak; ne oduzimati njegovo pozitivno napajanje niti ga dvaput brojiti.

## 2. Egzaktna viskozna memorija
μ_K=2νK², G_K≥2K² F_K, R_K=ν(G_K−2K²F_K)≥0. Neka B_K=α_K C_K sqrt(G_K)+H_K−R_K. Tada
F_K(t)=e^(−μ_K t)F_K(0)+∫₀ᵗ e^(−μ_K(t−s))B_K(s)ds.
Nema zamjene potpisanog integrala integralom apsolutnih vrijednosti. Karakteristično vrijeme kernel-a je 1/(2νK²), ne život materijalnog vrtloga, ne stroga konačna memorija. Definiraj F_K*=sup_{t<T} F_K(t) i
M_K = sup_{t<T} [∫₀ᵗ exp(−μ_K(t−s)) B_K(s)ds]_+ / F_{K/2}*
ako je nazivnik nenula, inače M_K=0 (h=0 cijelim intervalom). Egzaktno F_K*≤F_K(0)+M_K F_{K/2}*. M_K nije izmjereni omjer integriranih tokova F12/F8 iz starije kampanje. Nije identičan RAW08 S_K (drugi funkcional, drugi prozor); ne prenositi njegove pragove. Potrebna kontrola M_K ili postojećeg RAW08 ekvivalenta iz dinamike, ne tvrditi da je već dostupna.

## 3. UVJETNI most do iste P0
K_j=2^j K_0, j≥0, u0∈H¹. Pretpostavimo na jednoj istoj putanji da za sve dovoljno velike j vrijedi M_{K_j}≤ρ<2^(−4/3), uniformno do hipotetskog T. Tada F_{K_j}(0)≤Y0/(2K_j²), pa indukcijom iz gornje rekurzije F_{K_j}*≤C 2^(−4j/3). Dokaz: umnožiti s 2^(4j/3); faktor prethodnog člana je ρ2^(4/3)<1, početni član je omeđen. Konačne niske skale apsorbiraju se u C. Za dyadičke ljuske u_j na K_j≤|ξ|<2K_j vrijedi ||u_j||₂≤C 2^(−2j/3), i ||u_j||₂≤K_j^(−1) sqrt(Y(t)). Bernstein (glatki reprodukcijski cutoff za band-limited u_j) daje ||u_j||₄≤C min(2^(j/12), sqrt(Y(t)/Y0)2^(−j/4)), uz dimenzijske konstante ovisne o K0,Y0,C. Niska kugla je ograničena preko E0. Za y=1+Y/Y0 odaberi cijeli n≥0 tako da 2^n≈y^(3/2); geometrijski zbrojevi do i iznad n daju ||u||₄≤C y^(1/8). Dakle Q=∫e²≤C y^(1/2). Za A=log[(Q+Q0)/(2Q0)] slijedi A(t)≤C+(1/2)log(1+Y/Y0)≤C'+r(t)/2, r=log(running max Y/Y0). Na dosegnutim blokovima [L,2L], Abar_L≤C'+3L/4. Umetanjem u 6.37R–6.40R D(L)≥(c0/4)L exp(3L/2−2 Abar_L) slijedi D(L)≥c L, kontradikcija pri hipotetskom konačnom H¹ slomu gdje blokovski trošak teži nuli.
Ovo je dovoljni (ne nužni) most prema postojećem P0, ne nova nezavisna obveza. Zapravo već slabiji uniformni rep F_K*≤C K^(−β), β>1, daje uniformni H^s za 1/2<s<β/2 i standardni subkritični Serrin nastavak; 4/3 je ovdje odabran samo radi izravne log-Q veze. Ne tvrditi da taj jači prag mora vrijediti. M_K uniformna ograda OTVORENA, nije izvedena iz E' ili Cauchy. α_K može biti pozitivan i obnoviti se; samo raspad u jednoj putanji nije dovoljan.

## 4. Numerička provjera koju treba napraviti, bez širokog reruna
Postojeći FIELD-SCALE-FEEDING-CAPACITY N48 K16 umjetno pojačani omjer dotok/disipacija 2.016644→.897675, zaliha fazno/prirodno .999256 na kraju; N32/N48 predznak završnog K12 omjera se razlikuje. FIELD-SCALE-AVERAGE-BUDGET: integrirani F12/F8=.768, F16/F8=.40046, omjeri nisu M_K niti certifikat. SLOW-HIGH32 skalarne arhive ne daju sve potrebne pune Fourierove koeficijente. Prioritet provjeriti postojeće pune checkpointove, računati J,H,C,α,G,R i potpisanu eksponencijalnu memoriju s istim fiksnim fizičkim rezovima daleko od truncation granice; odvojiti padding, prostorno i vremensko rafiniranje. Provjera M_K>ρ na konačnim skalama nije protuprimjer regularnosti; M_K<ρ na konačnom uzorku nije dokaz univerzalnog asimptotskog uvjeta. Ne duplicirati kampanje; RAW08 ostaje postojeći prioritet ako ima potpune podatke. Ovdje nije pokrenut novi worker, nije mijenjan runtime, globalna mapa, PDF, raspored ili proof memory.
