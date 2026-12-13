# RAW-ANGULAR34 — tenzorska kutna ograda i uži neriješeni spektralni pojas
13.12.2026. Nastavak RAW08/#416, TAIL-POOL09, LOCALITY18, COMPOSITE46, RAW32/FRACTION33 i MINIMAL08. Analitički dio R³, numerika periodički Fourier–Galerkin; opća regularnost OPEN. Nema tvrdnje o bibliografskoj novosti niti novog native proof admissiona.

## 1. Iz punog operatora
Neforsirani nestlačivi glatki NS, ν>0, fizičke L² norme, unitarni Fourier i radijanski valni brojevi na R³. K i Q=2^(-m)K, m≥2, dyadički; a=P_<Q u, b=u−a. W=clip((r²/K²−1)/3,0,1), U=W_{K/2}, ρ=1/16, V=W−ρU, Z=<u,Vu>/2, λ=19νK²/8, R=<u,(r²−19K²/16)Vu>≥0. N(u)=−P_Leray[(u·∇)u]. Kao RAW32, Z′+λZ=J_a+J_b−νR, J_b=<Vb,N(b)>. Definiraj ℓ=L(r)b, L=1−ρ−V (0≤L≤1, L=0 za r≥2K), S_ℓ=sym∇ℓ. Egzaktno J_b=−∫ bᵀS_ℓ b jer ukupni nelinearni rad nestaje. Leray/gradijent tlaka ne doprinosi ovom solenoidalnom skalarnom produktu, ali ostaje u PDE evoluciji. Zadržava se predznak.

## 2. Pooled kutna deformacija, samo niže skale
Za svaki trenutak i dyadički r_j=Q,2Q,…,K pretpostavi r_j F_{r_j}/ν²≤M, F_r=||P_≥r u||²/2. Ne pretpostavlja se M na skalama iznad K; ova lokalna premisa uključuje stvarni rep iznad r_j. Može koristiti sup nižih skala na provjeravanom prefiksu, ali nije dokazana za proizvoljan tok.
Za jedinicu n, nᵀS_ℓ n ima Fourierov simbol i(n·ξ)(n·û)L. Solenoidnost daje n·û=P_{ξ⊥}n·û. Kutni prosjek (n·ξ/r)²(1−(n·ξ/r)²)=2/15, pa Cauchy u ljusci [r_j,2r_j) daje |nᵀS_{ℓ,j}n|≤d_j sqrt(e_j), e_j=∫ljuska |û|², d_j²≤(1/(15π²))∫ljuska r⁴ L² dr. Na nižim ljuskama dovoljno L≤1; d_j=√(31/75) r_j^(5/2)/π kao gornja konstanta. Na posljednjoj [K,2K] L=(4−(r/K)²)/3; egzaktni moment m=(1/9)∫_1^2 y⁴(4−y²)²dy=3413/2835. Daj d_last=√(m/15)K^(5/2)/π.
Pooled kapaciteti Σ_{i≥j}e_i≤2ν²M/r_j; e*_j=ν²M/r_j osim e*_last=2ν²M/K. Oni saturiraju sve repne kapacitete. Za M>0, q_j=d_j/√e*_j raste: omjer 8 među donjim ljuskama; posljednja i pretposljednja referentna energija jednake, a m>31/160 daje veći d_last. Iz konkavnosti korijena i Abelova sumiranja kao TAIL-POOL09/FRACTION33 slijedi Σd_j√e_j≤Σd_j√e*_j. Zbroj kvadrata nižih r_j≤K²/3. Sup preko x,n daje
||S_ℓ||_{∞,op} ≤ c_ang ν K² √M,
c_ang=(√(31/75)/3+√(2m/15))/π ≈ .195744507510 < 923/4710 < 1/5.
M=0 je trivijalan. Racionalna ograda koristi sqrt(31/75)<643/1000, sqrt(2m/15)<401/1000, π>157/50. Dimenzije: M,c_ang bezdimenzijski, νK² i S_ℓ [1/T]; J,νR [L^5/T³]. Ograda koristi solenoidnost i puni radijalni ponder, ne poistovjećuje strain s punim gradijentom. Nije nužno uža od točno izmjerenog Fourier L1 za svako stanje; uzeti minimum valjanih ograda. R³ kutnu konstantu ne prenositi na periodičke prosjeke.

## 3. Smanjenje gornjeg ruba bliskog kanala, uključujući novi buffer
Za H>2K, c=P_<H b, h=P_≥H b, z=P_[H−2K,H) b. ℓ od c je isto ℓ od b. Po Fourierovoj potpori ∫hᵀS_ℓ(c−z)=0. Egzaktno
J_b−J_c=−∫hᵀS_ℓ h−2∫hᵀS_ℓ z, J_c=<Vc,N(c)>.
Neka H=18K/5, pa H−2K=8K/5<2K. To je razlika prema staroj LOCALITY18 ogradi koja je uzimala H≥4K. Na z je r≥8K/5 i V≥0, oba faktora (r²−19K²/16), V monotono rastu. Stoga R_h≥r_h||h||², R_z≥r_z||z||², gdje r_h=(15/16)(H²−19K²/16) i r_z=(100467/160000)K². Postavi L_s=||S_ℓ||∞,op, A=νr_h−L_s, D=νr_z. Tada
J_b−νR ≤ J_c−νR_<H−2K − A||h||²+2L_s||h||||z||−D||z||².
Ako M≤120 na nižim dyadičkim repovima, L_s/(νK²)<11/5 jer sqrt(120)<11. Racionalno A/(νK²)>11311/1280, D/(νK²)=100467/160000 i (AD−L_s²)/(ν²K⁴)>145150237/204800000≈.70874139. Kvadratni ostatak nepozitivan:
Z′+λZ≤J_a+J_c−νR_<8K/5.
Pri Q=K/64 neriješeni bliski operator koristi samo b u [K/64,3.6K), umjesto prethodne dovoljne [K/64,5.5K) iz LOCALITY18 (34.55% manji gornji radijus; nije benchmark ubrzanja). Ostatak R_<8K/5 ostaje; ne ponovno oduzeti već potrošenu viskoznost h,z. U RAW32/FRACTION33 smije se ograničiti S_b integralom J_c−νR_<8K/5 na istim pozitivnim izletima i istom satu. Nije dokazana uniformna malost tog potpisanog impulsa. Za cilj prvog prolaza repnog praga M mora biti stvarno kontroliran na nižim skalama; 120 nije nastavak sam po sebi (TAIL-POOL09 prag ~119.509). Pri M>120 ne koristiti fiksni H bez novog PSD računa.

Minimalni egzaktni racionalni verifier:
```python
from fractions import Fraction as F
m=(16*F(2**5-1,5)-8*F(2**7-1,7)+F(2**9-1,9))/9
assert m==F(3413,2835) and m>F(31,160)
assert F(401,1000)**2>2*m/15 and F(643,1000)**2>F(31,75)
assert (F(401,1000)+F(643,3000))/F(157,50)==F(923,4710)<F(1,5)
H=F(18,5); x=(H-2)**2; x0=F(19,16)
D=(x-x0)*((x-1)/3-F(1,16))
A=F(15,16)*(H**2-x0)-F(11,5)
assert A==F(11311,1280) and D==F(100467,160000)
assert A*D-F(11,5)**2==F(145150237,204800000)>0
```

## 4. Nova egzaktna negativna kontrola i sirovi RHS
Na T³ K=4,Q=1,H=72/5, tri pozitivna Fourierova vektora p=(7,2,1), q=(7,3,1), k=p+q=(14,5,2). Koeficijenti (2,−7,0), (1,0,−7), ±i(5,−14,0), plus konjugirani parovi. Realno solenoidalno polje. p,q leže unutar novog buffera ispod 2K, k iznad H. Egzaktna cijelobrojna advektivna konvolucija (Leray nestaje u radu) daje modalne radove ±(14,−49,35), zbroj nula, J_c=0, J_b=±35/8, R=R_h+R_z=2193595/24. Za ν=1e−5 visokobufferski neto rad za dvije faze je +1661281/480000≈3.46100208 i −2538719/480000≈−5.28899792. Dakle univerzalna apsorpcija bez premise je netočna već za glatki početni periodički podatak (i kratak interval kontinuitetom). Nema singularnosti u ovom zaključku, nema tvrdnje da je protuprimjer uvjetnoj PSD lemi.
Tri nova početna seeda 8431/32/33 (iso/helical/aniso) s dodatnim kosim visokim modovima, ista Fourierova potpora na N48/64, K2/4, ν=.005,.05,.25: 36 povezanih dijagnostika, šest polje–mreža parova. Puni dealiased rotacijski operator nasuprot fizikalnom tenzoru, max |J_b−stress|=6.4185e−17 i split defekt 2.51535e−17. Diskretna kutna Cauchy ograda iz dviju svojstvenih vrijednosti kubno simetrične traceless forme, ne R³ konstanta. Omjer angular_cap/stari stvarni Fourier L1=.827069–1.563006; dakle do 17.29% uži, nekad širi, uzeti min. Svih 36 PSD testova na ν≤.25 ne prolaze (iako stvarni ostatak negativan), 36 algebraičkih viskoznih replaya na istim stanjima ν=1,2,4 prolaze uz min. Bez tvrdnje o temporalnoj dinamici replaya.
Tri nove pune 3D RK4 integracije istog seed8431, ν=2,K4,T=.032>τ=.03125, strogi 2/3 rez. 27 spremljenih stanja, na svih 27 kutna PSD kontrola i negativni stvarni ostatak. Nije certifikat svih kontinuiranih trenutaka.
|N|dt|E(T)|uzorkovani integral visokog ostatka|max energetski defekt|
|---:|---:|---:|---:|---:|
|48|.001|.220136391727|−.453851319961|6.92559e−5|
|64|.001|.220136394111|−.453850772029|6.93735e−5|
|48|.0005|.220136389093|−.453838112599|3.89136e−6|
Najveći uzorkovani ostatak −.0216075. Integral trapezni na 9 snimaka, bez intervalnog zaokruživanja; različite N i dt odvojeno. Visoka ν namjerna pozitivna kontrola, ne turbulentni univerzalni holdout. Ne tvrditi konvergenciju svih visokih modova ili stvarni R³ prijelaz.

## 5. Stvarni arhivski CI: geometrijski energetski sat MINIMAL08
Run 49148990371: tri završena uspješna DNS joba 151191258759, 151191259008, 151191259142; fine 151191259206 još u tijeku pri pregledu. Preuzeti ZIP artefakti 16691566463,16691223109,16690593973; CRC svi PASS, SHA256 jednaki CI digestima:
forward48 d3cb6b7ae4d99e1ff04ac56e31a3af0f19fd32b361744ab9a5cf3ddb0ea1938f; reverse48 dbe21d327d622a051164be39f9739cf8d5e4c989a94d1904f0e6c920dee888ee; reverse32long 44d9139ffec1ca28ccefa57b7d68f8c371573c380b8409bca8f1624c948d0e86. Neovisno iz 3003 spremljene snimke izračunat D_gamma=∫gamma_+^4 Z_enstrophy dt i ∫gamma_+^4(−dE)/(2ν). Z ovdje enstrofija, ne spektralni kontrast §1. Max razlika dviju trapeznih kvadratura 7.126e−5, max defekt neponderiranog energetskog sata 2.360e−5.
|polje, T|K2|K4|K6|K8|
|---|---:|---:|---:|---:|
|reverse32,7|5.40501455|2.17674773|.0519450160|.000177785549|
|forward48,4|12.62611044|6.84102967|1.17881619|.0923369227|
|reverse48,4|12.63372348|6.94353862|1.24777321|.0866192457|
Na zajedničkom [0,4], reverse32 K8=.000149644088 prema reverse48=.0866192457; faktor ~579, prostorna konvergencija nije zatvorena. Smanjenje s K unutar jedne mreže ne znači univerzalnu ogradu. Na 48³ reverse K2/K8 udjeli u ∫Z su .0610875 i .000418828. Ne ubacivati periodičke vrijednosti u R³ Riccatijevu konstantu. COMPOSITE01 run 49150761526 u tijeku (HEAD 1c17376f), već radi srodni energy-clock panel; ne duplicirati. Izvor: https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49148990371 .

## 6. Kontrolna točka, reproducibilnost i otvoreno
Na početku HEAD bb9dc652159f182848a605b11e496a20905c6239, prije upisa 1c17376fa90525f7206b0eb107ceacdaf7169376. Pregledani README/STATUS/INDEX, issue416, 25 otvorenih PR-ova, zadnjih 15 Actions runova, workflow direktorij, ns-sat-orchestrator, ns-lemma-continuation, core-composite01 i 66 registriranih workera (ns_sat_workers.json blob 8867cd7c65fd777660d6fd48865bd8631f92c9c7); nema dispatch alata, nije pokrenut novi native worker, nema izmjene runtimea ili dokazne memorije. Push pravo true, branch protection GET 403; bez force-pusha/zaobilaženja.
Pronađen i pročitan dokument plana 11.12. (14 str.); P0 ostaje PDE adapter i sve obnove. Polazni 2.6 pronađen s relevantnim sažetkom, ne potpuna neovisna revizija svake stranice. Stariji razgovori daju prijavljenu genealogiju EXIT02 (2.03/2.22) i EXIT03 (2.25/2.48), datoteke DRNAS_CORE_EXIT02_reprodukcija.zip i DRNAS_CORE_EXIT03_reprodukcija.zip te EXIT32S; izvorni ZIP bytes nisu pronađeni u ovom ciklusu. Ne recertificirati iz izvještaja. EXIT63_PENDING blob d385df44d79f0f28a01dc6b661ab0232333f791d još partial, bez novog R³ terminalnog certifikata. FT31-J ne ponavljati; otvoreni uniformni integral i PDE rezidual ostaju.
Lokalna reprodukcija: check.py (SHA256 2ea39ac4940501239da2ae3674c5e2bc409bde2df87187b95c85d83e23aa09cb), dns.py (6bd87b3a1051ab016c310dce286932fb204c6e7c210a65329de6eaa922dea2ec), replay.py (a2c7467e4cc711230d9f07bd4eb945ff1146dd5f1f01d3da105b6975e1ebcb4f), timecheck.py (5bdb122de0a00a3cf2b181b7cf4b194ba28e1bbe286682304a45852ed40c355d), raw.csv (2e8b0ccaf4ebf8ae504e298fc0f4462f0baae3574828b82dfc1da2368028914d), time.json (e1e5f36d70c4e04e8ae3a4539abaa45fdd0a9c3e518cfc533130ca7d3e8013dd), replay.json (63cb2d27b3d0f4813abdaf82bd4cbcd7e84ddb2fcdedffd3fe65105045651efe). Python/NumPy/SciPy, OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; replay.py očekuje tri navedena ZIP-a u roditeljskoj mapi. Lokalni nasljednik iz RAW_FRACTION33, 445 str., SHA256 02de92baf568a540156ab1fe070042657645bc75c6eb63296b9b0a62e3d13b31. Binarni prilozi nisu ovim tekstualnim upisom postali GitHub datoteke.
Dalje: (A) neovisno pribaviti EXIT ZIP/JSON i puni rezidual, (B) obraditi fine 151191259206 i COMPOSITE01 nakon stvarnog završetka, (C) primijeniti uži bliski pojas na signed lifetime i odvojiti donju ogradu viskozne rezerve od uzorkovane koherencije; (D) zadržati oblični trojni protuprimjer pri maloj ν. Odabir pondera, H=18K/5, tri seeda i visoke ν za pozitivnu kontrolu samostalan. Bez neovisne stručne recenzije. Globalni R³ OPEN.
