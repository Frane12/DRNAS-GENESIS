# DRNAS — teorija polja fluida: dopuna 2.7 i registar provjera

11.12.2026. | Glavna referenca: [objedinjena sinteza 2.6](DRNAS_Objedinjena_sinteza_teorije_fluida_2_6.pdf).
Ovo je istraživački dodatak na mainu, ne certifikat globalne regularnosti, ne nova konstitutivna jednadžba i ne admission u dokaznu memoriju. Izvodi vrijede pod navedenim pretpostavkama. Numerička potpora znači konačan test na navedenom ulazu, ne univerzalnu potvrdu. Native Core nije izvršen za kampanje 11–18.

## Redoslijed i trajno pravilo upisa
Na temelju izričite upute Frane: nastaviti korak po korak, koristiti postojeće arhive prije ponavljanja DNS-a, u ovu dokumentacijsku granu maina evidentirati svaku novu potkrijepljenu relaciju, parametre, sirove izvore, konvergenciju i negativne kontrole. Opažanje i kandidat moraju biti jasno označeni. Bez automatskog prijema u dokaznu memoriju, izmjene izvršnog solvera ili tvrdnje o globalnom dokazu. Nedovršene pokuse evidentirati kao takve, ne kao PASS. Pri novoj izmjeni provjeriti aktualnu verziju datoteke i sačuvati prethodne zapise.

## A. Potkrijepljene relacije nakon sinteze 2.6

**FT27-01 — odvojeni početni izvori, egzaktan kratkovremenski izvod.** Za glatka kompaktna solenoidalna polja a,b disjunktnih početnih potpora, u, a(t), b(t) tri pune putanje istog ν; Z=||curl u||₂²/2. ΔZ=Z(u)−Z(a)−Z(b), ΔZ(0)=ΔZ'(0)=0. ΔZ''(0)=−∫[ω_Aᵀ H_B ω_A+ω_Bᵀ H_A ω_B]dx=:C₀. Vodeći red ΔZ=t² C₀/2+O(t³). FT26-01 daje za jedan smjer sprege |C_ij|≤(24/π) Z_i E_j/d_ij⁵, gdje d_ij jest najmanji razmak potpora; ne primjenjivati na preklop. ΔE=−ν C₀t³/3+O(t⁴) (energetski signal nije razlučen). COUPLING11: početni C₀ −0.01356751819 i +0.06733774015 u dvije geometrije jednake kontinuumske E₀, N80 prvi uzorak odstupa 1.16% odnosno 2.39%. Učinak može imati oba predznaka. [Dnevnik](https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7611289295).

**FT27-02 — izravna sprega i puna razlika triju putanja.** r=curl(u−a−b), w=u−a−b, s=a+b, η=curl s, Q=curl(a×curl b+b×curl a). Egzaktno r_t=curl(s×r+w×η+w×r)+νΔr+Q. J=||r||₂²/2. Ako su početne potpore odvojene, Q₀=0 i J=O(t⁴); ako Q₀≠0, J=t²||Q₀||₂²/2+O(t³). Nema univerzalnog nenultog vodećeg koeficijenta. OVERLAP12: N80 G₀ iz početne kvadrature 48.698623, J/t²=47.267232 pri t=.0025 (2.94% razlike); odvojeni N64 J(.01)/J(.005)=15.3615 prema 16. Razlika potpisanih enstrofija nije J. [Dnevnik](https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7612282665).

**FT27-03 — geometrijski difuzijski sat, uvjetni model.** Θ=νt/ℓ², T_half=ℓ²/ν F(Re, normalizirani oblik i položaj). Za heat kontrolu a_h=e^{νtΔ}a₀, b_h analogno, Q_h dobiven bilinearno iz tih polja; nije autonomna heat jednadžba za Q. CYCLE13: N48 kalibracija ν=.04/.16 daje T_half .2291164/.0510774; predikcija .1083565 za ν=.08, mjerenje .1048897 (3.31%). CYCLE14: na ν=.16 i s=.25/.35/.45, odstupanja heat predikcije 3.14/2.59/.89%; pri ν=.04 odstupanje 13.14%. Omjer vremena maksimuma J nije univerzalno potvrđen. [CYCLE13](https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7612482944) · [CYCLE14](https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7612616934).

**FT27-04 — četiri predznaka, analitička dekompozicija.** Za bilinearni Q=B(a,b), N(a)=P(a×curl a) (P Lerayev projektor), D=B(Δa,b)+B(a,Δb), N_A=B(N(a),b), N_B=B(a,N(b)), pri Q≠0 i ulazima cσa,cτb, σ,τ=±1, početni logaritamski nagib norme Q jest Lστ=ν<Q,D>/||Q||²+c(σ<Q,N_A>+τ<Q,N_B>)/||Q||². Četiri kombinacije daju sredinu, dva zasebna nelinearna doprinosa i nulti mješoviti član. ORIENTATION15: lokalna simbolička provjera, puni četverostruki vremenski test još otvoren. [Dnevnik](https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7612772182).

**FT27-05 — egzaktna posebna Gaussova heat kontrola.** a=curl(n_A f_A), b=curl(n_B f_B), f_A/B=exp(−|x±d e_x/2|²/2), n_A=e_z, n_B=(nx,ny,nz), |n_B|=1; jedinična duljina i amplitude. s=1+2Θ, k=d/√s. ||Q_h||²=(π/2)^(3/2) s^(−17/2) exp(−d²/(2s)) [nx²(7k²+6)/4+ny²(3k⁴−5k²+12)/8+nz²(k⁴−2k²+4)/2]. Pojedinačna energija opada kao s^(−5/2). Pri d=4, Θ_half za n_B=z/x/y iznosi .214060736/.291183818/.215654473; međusobni kut nije dovoljan. Pri d=5 i n_B=x, maksimum normirane sprege 1.22345788. 54 kvadraturne kontrole, prijavljeni najveći defekt 4.17e−15. Ovaj je protuprimjer monotonog slabljenja norme Q u heat sustavu, ne dokaz energetskog izvora ni opći NS zakon. [ANGLE16](https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7612913729).

## B. ACTIVE17 — vremenska validacija FT26-02/03/04/09

Ponovno otvoreni lokalni ZIP i sirovi JSON; SHA256 7ba7f48178d9b24d5daffef016d8a1e43160fcdb17c53c3215df9de0caaf2ed4, 17 stavki, CRC bez pogreške. Izvor: [dnevnik ACTIVE17](https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7613189549). Kod i puni ZIP iz prethodnog razgovora nisu dosad uploadani na GitHub; ovdje su javno zabilježeni parametri i rezultati.

Kompaktne sferne brzine f(|r|²)n×r, f=exp(−1/(1−|r|²)) unutar jedinične kugle, izvan nula. Središta ±1.25 e_x, n_P=e_z, n_Q=e_z ili e_x. Iste 216 Gaussove materijalne oznake prijamnika, kocka polustranice .18. Uparene pune NS putanje s Q i Q+P, ista ν. C=integral |ω|^(3/2), β=D_t log|ω|, μ normalizirana kritična gustoća, V=Var_μ β. Izvod FT26-02 δ(log C)''(0)=−1.5<ξᵀH_Pξ>_μ; FT26-03 δV'(0)=2Cov_μ(β,−ξᵀH_Pξ). Prvi koeficijent nije univerzalno pozitivan. Početne vrijednosti oduzete prije formiranja sekanti. Volumni konstantni faktor C poništava se u logaritmu. N64 L6 ν=.04 dt=.005 t=.005:

| Mjera | Neovisna 32³ kvadratura | Mjerenje | Rel. odstupanje |
|---|---:|---:|---:|
| 2δlog C/t², os z | 9.15295607e−5 | 9.12693209e−5 | .2843% |
| 2δlog C/t², os x | −1.21849445e−4 | −1.21579644e−4 | .2214% |
| δV/t, os z | −2.53482021e−8 | −2.51611273e−8 | .7380% |
| δV/t, os x | −5.22309915e−8 | −5.25566385e−8 | .6235% |

ν=.08 pogreške prva dva koeficijenta .6365/.5754%, varijance 1.2605/1.1732%. N64 z dt=.0025 i L7.5 N80 istog h potvrđuju kratki log koeficijent. FT26-04 osnovni log C identitet integriran na pojedinačnim putanjama do .00194% relativnog defekta, ne za razliku dviju putanja. Najveći curl mismatch 1.35%, energetski rezidual do 2.32% viskoznog gubitka. Nema stroge ograde diskretizacije.

FT26-09, U7: χ∂ij Uij = ∂ij(χUij)−2∂i[(∂jχ)Uij]+(∂ijχ)Uij, Uij=uiuj. Sirovi commutator.json: N32/48/64/96 defekt bez korekcije 30.8852/31.0995/31.1244/31.1300%; s korekcijom 1.450397/.182345/.0368488/.00354276%. Početna diferencijalna kontrola, ne vremenski DNS.

Anizotropne Gaussove heat kontrole (16 konfiguracija, pojedinačne energije 1): d=5, n_B=x, normirani maksimum Q za sferu 1.22346, izduženu x 1, izduženu y 1.39579, spljoštenu x 3.59158. Dvije konfiguracije punih triju putanja na 48³/64³, L20, ν=1, dt=.01, T=.03, pojedinačne E=.174. N64 Q/Q₀=1.3626829476 prema heat 1.3595064383, zajednička E .348→.2972293295, J=1.91577331e−11, curl mismatch .4452%. Mali apsolutni učinak; nije dokaz velikog energetskog napajanja. Nema punog preokreta.

## C. ACTIVE18 — novi vremenski horizont i test korekcije

11.12.2026. Stvarno izvedeno lokalno s istim izvornim active.py iz ACTIVE17: sedam dovršenih konfiguracija (14 putanja), jedna nedovršena konfiguracija (dvije putanje). ν=.04, L6; slobodnoprostorna linearna Newtonova konvolucija na konačnom prozoru, stencil šestog reda, RK4, materijalna interpolacija 5. stupnja; u=u₀+BS(ω−ω₀). Bez periodičkih kopija, ali nije egzaktna evolucija na beskonačnoj domeni. T=.04 za dovršene. N48/64/80 za oba smjera, N64 z dodatno dt=.0025 umjesto .005.

A(t)=2[δlog C(t)−δlog C(0)]/t²; B(t)=[δV(t)−δV(0)]/t. Ove su sekante, ne izravne derivacije pri t>0.

| os/N | A(.04) | B(.04) | curl mismatch kraj |
|---|---:|---:|---:|
| z/48 | 8.9064592803e−5 | −2.9867927413e−8 | 2.4130% |
| z/64 | 8.9064024369e−5 | −2.4315130459e−8 | 2.2440% |
| z/80 | 8.9012152533e−5 | −2.4412664858e−8 | 1.9086% |
| x/48 | −1.1881276444e−4 | −5.0957410204e−8 | 2.4152% |
| x/64 | −1.1863047108e−4 | −5.5256175444e−8 | 2.2444% |
| x/80 | −1.1851937979e−4 | −5.5162385499e−8 | 1.9085% |
| z/64 dt=.0025 | 8.9064023814e−5 | −2.4315121341e−8 | 2.2440% |

N64→80 razlika A oko .058% z i .094% x; nije stroga ograda. B kasnije nije jednako stabilan. N80 odstupanje od početnog Taylorova koeficijenta na .04 2.7504/2.7329% za A, 3.6907/5.6124% za B; dio odstupanja je stvarna evolucija, dio numerika. Energetski rezidual zajedničkih putanja na N80 .83% viskoznog gubitka.

**FT27-N01 — kandidat vremenske korekcije, vremenski holdout iste obitelji.** Zamrznut model A_pred(t)=A_ref + t[A_old(.01)−A_ref]/.01, samo početna neovisna kvadratura i postojeći ACTIVE17 N64 uzorak .01. Za z: A_ref=9.152956071890726e−5, nagib −5.8259541154174165e−5; za x: −.00012184944531632314, nagib +7.011935186757262e−5. Na N80 t=.04 pogreške prema izmjerenom A iznose .2101/.4432%. Ovo je vremenski holdout iste geometrije, ne slijepi prostorni holdout. Model za z zamrznut prije novog N80 pokušaja do .08. Taj pokušaj prekinut timeoutom na .065 (NEPOTPUNO). Pri zadnjem dovršenom t=.065: A_pred=8.774269054388594e−5, A_meas=8.750153086619688e−5, relativna pogreška .275606%; početna formula odstupa 4.4008% prema ref, B=−2.3671061371705474e−8; curl mismatch 2.4284%, energetski rezidual .7395% gubitka, rubna ω≈3.03e−9. Nema uzorka na .08. Oba C opadaju (b prijamnika s izvorom na .065 −.490297); pozitivna razlika nije apsolutni rast. Model nije analitički zatvorena treća derivacija niti univerzalni zakon.

**Reprodukcija:** active.py iz ACTIVE17; pokretanje `python active.py N 6 .04 .005 .04 z tag`, analogno x i N48/64/80; dodatno N64 z dt=.0025, te N80 z T=.08. Redove s complete=false označiti nedovršenima. Nova evidencija/skripte u arhivu ACTIVE18 korisniku; bez tvrdnje da je arhiv učitan na GitHub ako nije.

## D. Sljedeće redom
1. Završiti t=.08 za oba smjera i neovisnu promjenu ν, razmaka i oblika; predikcije zamrznuti prije pokusa. Derivirati stvarni kubni član FT26-02, uključiti promjenu težina, prostorne gradijente, tlačni p_t i viskoznost; odvojiti od empirijskog nagiba.
2. Pratiti pune cikluse Q i J, zasebne i zajedničke putanje; varijancu i geometriju istih oznaka. Upariti mrežu, vremenski korak, prozor i kvadraturu. Mjeriti potpisane izvore i rezidual. Ne koristiti Q kao energiju.
3. Provjeriti četverostruke predznake i negativne kontrole; Core formalizira samo podržane implikacije. Čista difuzija i Galerkinov račun zasebni statusi.
4. Odvojiti pune pokretne površine, stvarne rubne tokove, gauge-invarijantnu zatvorenu bilancu i deformabilnu memoriju. Zatim tražiti kumulativni kritični budžet na svim skalama; globalni R³ UNKNOWN.

### Audit arhivskih izvora (lokalna provjera ZIP CRC i SHA256, ne ponovno izvršavanje svakog pokusa)
COUPLING11 abfe38a2fb85aa27604606996d80752481da798ddeb094cb744cf073c73ad83c; OVERLAP12 32e1be844f152089a1e6472d4a68f899c44a03f2e760f501e2245dda53da2b3d; CYCLE13 42cc7d416386a4786dd39c0169be2bcfbb8d0a0d6056a267f2649eca45ab9070; CYCLE14 db6c03600e286ba41b97e6ce379be4b6fa76580fbdb5adafa2550dd3cafb6c62; ORIENTATION15 c8378a6abaaa1cb7888cf5134da05733f8fb37553619c49bca15587ae500d553; ANGLE16 740eb55afcd22592f2f49ae8e458b8cd610b94074337c6c00a1f64bb3ce94f48; ACTIVE17 gore. Povijesne brojke A potječu iz navedenih zapisa, nisu svi pojedinačno revidirani u ovom koraku. Neovisna vanjska recenzija i potvrda originalnosti ostaju otvorene.

ACTIVE18 lokalni reprodukcijski arhiv: DRNAS_R3_ACTIVE18.zip, 20 stavki, ZIP CRC PASS, SHA256 74833e3a25bff89b9f7d344abf219ea15776236c96c18b82101b17a6da1ab1e8. Isporučen u razgovoru; ZIP nije učitan na GitHub. Sadrži izvorni active.py, potpune i djelomične JSON tragove, logove i dva izvorna kalibracijska traga ACTIVE17.
