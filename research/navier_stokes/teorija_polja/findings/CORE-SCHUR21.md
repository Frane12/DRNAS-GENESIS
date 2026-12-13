# CORE-SCHUR21 — stvarna sprežna sila i prag apsorpcije visokih modova
13.12.2026. Nastavak CORE-LOCALITY18, CORE-ANGLE14, CORE-SMOOTH10 i LIFETIME19. Main pregledan na 41da5e5f54801cf124b3d931dbd2a0159c8b2065; paralelni TURN20 #420 zaseban je posao (run 49127599540 SUCCESS), nije izvršenje SCHUR21. General R³ regularity OPEN.

## 1. Egzaktni izvod
Pretpostavke kao LOCALITY18: glatki realni solenoidalni neforsirani NS na R³, ν>0, unitarni Fourier, fizički L²; periodička Galerkinova verzija s odgovarajućim projekcijama i normiranjem. Neka su K, ρ=1/16, x0=19/16, V=W−ρU, Z i R iz SMOOTH10. Za Q≤K/4, b=P_≥Q u, J_b=<Vb,N(b)>. Za H≥4K, c=P_<H b, h=P_≥H b, z=P_[H−2K,H) b, ℓ=(1−ρ−V)c, S=sym∇ℓ. ℓ ima frekvencijsku potporu ispod 2K. Egzaktno J_b−J_c=−<h,Sh>−2<h,Sz>; J_c=<Vc,N(c)>. Uvedi stvarnu sprežnu silu g=P_≥H P_Leray(Sz)=P_≥H P_Leray(Sc), i L≥||S||∞,op. Izostanak niske frekvencije u g slijedi iz Fourierove potpore. Na Galerkinovoj mreži g se dodatno projicira na zadržane modove. R=R_low+R_z+R_h s R_low na |ξ|<H−2K, a na z,h simbol R iznosi (1−ρ)(|ξ|²−x0K²).
Neka je a(ξ)=ν(1−ρ)(|ξ|²−x0K²)−L, a0=νr_h−L, r_h=(1−ρ)(H²−x0K²). Ako a0>0, C_H=∫_{|ξ|≥H}|ĝ|²/a(ξ). Dovršenjem kvadrata slijedi:
J_b−νR ≤ J_c−νR_low −νR_z+C_H−∫_{|ξ|≥H}a(ξ)|ĥ+ĝ/a(ξ)|².
Ova ograda zadržava nenegativan gubitak i vrijedi bez poznavanja orijentacije h. Dovoljan uvjet za apsorpciju z,h je C_H≤νR_z. Slabija, jednostavnija provjera je ||g||²≤(νr_h−L)νR_z. Kako ||g||≤L||z|| i R_z≥r_z||z||², r_z=(1−ρ)((H−2K)²−x0K²)>0, nova provjera nije slabija od stare LOCALITY18 (νr_h−L)νr_z≥L², uz strogu pozitivnost a0. Točna izostavljena granična situacija a0=0 zahtijeva zaseban tretman, ne dijeliti nulom.
Za R_z>0, fiksno polje daje dovoljan prag
ν_crit=(L+sqrt(L²+4r_h ||g||²/R_z))/(2r_h).
Za g=0 ili R_z=0 (tada g=0), koristi strogi νr_h>L. Za polje αb i fiksne K,Q,H, L→αL, g→α²g, R_z→α²R_z, pa ν_crit(αb)=α ν_crit(b). Ako je L izračunan homogenom Fourier L¹ ogradom, ovo je egzaktno skaliranje praga za fiksni oblik. Uz A=||b||₂>0, ν_crit(b)=A ν_crit(b/A). Ne tvrdi se da je ν_crit konstantan kroz vrijeme niti da numerički prag pri jednom ν predviđa evoluciju pri drugom ν. Dimenzije L=T⁻¹, r_h=L_phys⁻², g=ubrzanje, C_H=energija/vrijeme.
Ako se odabere H(t) koji zadovoljava novu apsorpciju, preostaje isti LOCALITY18 potpisani impuls konačnog pojasa; Z i multipleri ostaju fiksni, pa nema deriviranja H. Ova lokalizacija ne uspostavlja jednolik M* niti kap bliskog rada.

## 2. Stvarno izvršeni lokalni pokusi
Puni periodički Fourier–Galerkin RK4, strict 3|k_i|<N s valnim brojem .75 puta cjelobrojni mod, srednje prostorne norme, K4 Q1 H16. Nova neovisna porodica prepunjenih modova, seed217, E0=1 s energijama .04/.25/.52/.19 u pojasevima [.01,1),[1,8),[8,16),[16,18). Isti analitički Fourierovi koeficijenti preko mreža, ne iste proširene Galerkinove nelinearnosti. Tri osnovna testa, pilot i drugi seed229 za malu ν. Pet integracija, 27 dijagnostika, sve s T≤.04, bez punog viskoznog prozora (τ≥1.04167).
| N | dt | ν | T | seed | E(T) | nova provjera | stara PSD |
|---:|---:|---:|---:|---:|---:|---:|---:|
|48|.005|.06|.04|217|.6067528276609|5/5|0/5|
|64|.005|.06|.04|217|.6057519347675|5/5|0/5|
|48|.0025|.06|.04|217|.6067528069878|9/9|0/9|
|48|.005|.03|.02|217|.8695831403982|0/3|0/3|
|48|.005|.006|.04|229|.9388368345399|0/5|0/5|
Svih 19 stanja ν=.06: a0>0 i C_H≤||g||²/a0≤νR_z, actual margin≥νR_z−C_H. Minimum slack posljednje nejednakosti 1.428814654. Osam niskih-ν uzoraka: a0≤0, nova provjera nije primjenjiva; stvarna margin ostaje pozitivna, dakle nije protuprimjer apsorpciji. Max split defect 8.913e−17, neovisna advekcija naspram rotacijske RHS L² 4.569e−15, R split 4.264e−14. Max stage energy residual N64 .06=4.352e−7, N48 fine=1.464e−8.
Na N64 t=.04, νcrit=.04607304197580788, νcrit_PSD=.131204070629837 (oko 2.848 puta niži prag), C_H=.00176448251459071 i ||g||²/a0=.00270259931965753. Iako amplituda b opada s 1.385640646 na 1.063774606, νcrit/A raste s .02609201835 na .04331090601: normalizirana učinkovitost oblika može nadoknaditi dio gubitka. Na N48 t=.04 νcrit=.04593782372556505, N48 fine .04593782302217739. Sam g² nije prostorno konvergiran: N48 .0004918132, N64 .0083727987 na t=.04. Stoga ne tvrditi konvergenciju sprege ili opću primjenjivost. Povezani uzorci, ne neovisni statistički eksperimenti. Nema intervalne provjere, R³ ekstrapolacije ili dokaza globalne regularnosti.
Reproducibilni lokalni kod DRNAS_CORE_SCHUR21.py, SHA256 fa0d69fc395d5c6554a276f6ef6bb910e6c68b3832fc6c3d4d0a21af47211773; JSON-i i manifest u DRNAS_CORE_SCHUR21.zip (CRC PASS). Pokreni python DRNAS_CORE_SCHUR21.py --n N --dt dt --nu nu --T T --seed seed --out file.json, uz jedan BLAS/OMP thread. Ovaj commit čuva izvod i sažetak; kod i JSON ostaju u lokalnom paketu. Native provjera novih skalarnih implikacija odvojena od ovog lokalnog DNS-a. Sljedeće: testirati H(t) kroz pune aktivne prozore, ograditi potpisani bliski impuls; zadržati adverse NEAR16 i nisko-ν kontrolu.
