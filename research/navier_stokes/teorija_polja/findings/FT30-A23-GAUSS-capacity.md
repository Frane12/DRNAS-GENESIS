# FT30-A23-GAUSS — promjenjiva viskozna rezerva i regularnost posebne obitelji na R³
11.12.2026. | nastavak A22 i GND11-CRITICAL (#360), različito od GND17/GND18 trostrukog Gaussa. Analitički argument lokalno pregledan, racionalne usporedbe egzaktne; neovisna PDE recenzija i admission PENDING. Globalna regularnost za proizvoljan podatak UNKNOWN.

## 1. Puni kritični rezidual
Na R³, ν>0, neforsirani nestlačivi 3D NS, u0∈H^m, m>5/2. Za solenoidalni glatki v, R=v_t+P div(v⊗v)-νΔv, e=u-v. Fourierova konvencija s (2π)^(-3) u direktnom transformatu; χ^j(f)=∫|ξ|^j|f̂| dξ, euklidska vektorska norma. X=χ^-1(e), D=χ^1(e), M=χ^0(v), F=χ^-1(R). Na glatkom lokalnom prefiksu Fourierova konvolucija i Lerayev projektor (kontrakcija) daju X'+νD ≤ χ^0(e)^2+2Mχ^0(e)+F ≤ XD+2M√(XD)+F. Nule Fourierova modula tretiraju se regularizacijom ili Dini derivacijom. Sve norme su pune, bez cutoffa. Young s b=(1-δ)ν-X>0 daje
X' + δν D ≤ M² X/((1-δ)ν-X)+F,  0<δ<1, X<(1-δ)ν.
X i ν jedinica L²/T, D T^-1, F L²/T². Za razliku od fiksnog GND11 praga ν/4, koristi se trenutna raspoloživa viskozna rezerva. χ^-1 i χ^1 konačne su na glatkim H^m prefiksima po Cauchy–Schwarzu na niskim i visokim frekvencijama. ∫D i ∫χ^1(v) kontroliraju ∫||∇u||∞; standardni H^m energijski komparator i lokalna egzistencija tada isključuju konačno maksimalno glatko vrijeme.

## 2. Egzaktni Gauss i dovoljan skalarni kapacitet
Neka u0=a curl(e_z exp(-|x|²/2))+w0, a≥0, w0∈H^m solenoidalno, χ^-1(w0)≤ν x0. Jedinična širina bez gubitka općenitosti: NS skaliranje prenosi rezultat na svaku pozitivnu širinu σ, translaciju i rotaciju potencijala; a ima jedinicu ν. Za v=a b^-5/2 exp(-|x|²/(2b))(-y,x,0), b=1+2νt, toplinska referenca nije stvarni NS jer R=P((v·∇)v). Fizički (v·∇)v=-a² b^-5 exp(-|x|²/b)(x,y,0). Fourierov modulus punog R ima faktor |k|sinθ|cosθ| nakon Lerayevog projektora. Kutni integral za M je π², za R 4π/3; radijalni integrali su 2b^-2 i 2√π b^-3/2. S pripadnim koeficijentima Gaussova transformata dobivamo A22 formule M=a√(π/2)b^-2, F=a²b^-4/6, χ^1(v)=3πa b^-5/2/4, χ^-1(v(0))=πa/4. Neovisna plivajuća radijalno-kutna kvadratura daje 1.2533141373155001 i .16666666666666657 za prve dvije konstante; nije dokaz, integralni izvod jest.

Neka x=X/ν, s=(a/ν)²(1-b^-3)/6. Gornja ograda daje x'≤s' fδ(x), fδ=1/6+(π/2)x/(1-δ-x), uz rezervu δD. Definiramo gδ=1/fδ=6(1-δ-x)/(1-δ+(3π-1)x). Ako 0≤x0<c<1-δ i
∫_(x0)^c gδ(y)dy > (a/ν)²/6,
integracija do hipotetskog prvog dodira s c daje proturječje jer s(t)≤(a/ν)²/6. Dakle X(t)<νc na cijelom glatkom prefiksu. Za skalarni komparator y(s), y(0)=x0 i dy/ds=fδ(y), x≤y<c; desna strana nejednakosti monotona je u x. Integriranje daje δν∫D ≤ X(0)-X(T)+ν(y(s(T))-x0)≤νc, tj. ∫D≤c/δ. Ako a=0, izravno se primjenjuje kritična ograda bez promjene vremena. Dodatno ∫χ^1(v)=πa/(4ν). Stoga ∫_0^∞||∇u||∞≤c/δ+πa/(4ν), a H^m norma uniformno omeđena standardnim Gronwallom. Iz toga i energije slijedi uniformna Hdot^1/2 norma interpolacijom, pa je i sve-skalna paketna mjera sinteze 2.6 S5 uniformna ZA OVU OBITELJ, ne za proizvoljne početne podatke. Ograda koristi puni neperiodički rezidual i nema DNS premisu.

## 3. Racionalna provjera i negativna kontrola
π<22/7 daje donji g; g je monoton padajući na [0,c]. Desna Riemannova suma s 2000 jednakih segmenata, svaki doprinos zaokružen prema dolje na 10^-14, daje strogu donju ogradu kapaciteta. Za perturbaciju oduzimamo najviše 6x0, jer g≤6. Za negativnu kontrolu δ=0,c=1, lijeva suma i π>3.14 daju gornju ogradu svih kapaciteta ove metode (gδ≤g0).
|a/ν|δ|c|x0 max|donji kapacitet|proračun|rezerva|
|---:|---:|---:|---:|---:|---:|---:|
|2.5|.01|.8|0|1.04983466704041|1.041666666667|.008168000374|
|2.5|.01|.8|.001|1.04383466704041|1.041666666667|.002168000374|
|2.4|.01|.8|.01|.98983466704041|.96|.02983466704041|
|2|.1|.5|.03|.70855378514655|.666666666667|.04188711848|
|2.6|najbolji δ=0|1|0|gornja 1.07694419388443|1.126666666667|ne prolazi|

Prva rezerva točno 2450400112123/300000000000000, za perturbaciju .001 točno 650400112123/300000000000000. Dovoljan uvjet globalne glatkoće za eksplicitnu familiju s a/ν≤2.5 i njenu malu H^m solenoidalnu perturbaciju χ^-1≤.001ν (za a≤2.4 dopušteno .01ν). Lokalno provjeren analitički argument, nije neovisno recenziran teorem. Čisti Gauss pri a/ν=2.5 ima početnu χ^-1/ν=5π/8≈1.9635, iznad klasičnog dovoljnog praga χ^-1<ν u Lei–Lin (2011), DOI 10.1002/cpa.20361. Ne tvrdi se da ostali poznati kriteriji ne pokrivaju obitelj niti nova norma. Ispravak bibliografske oznake GND11-CRITICAL: točan DOI Lei–Lin je navedeni, ne 10.1515/math-2021-0060. Za 2.6 ova skalarna metoda ne može održati pozitivnu rezervu čak ni u graničnom optimiziranom kapacitetu. To NIJE protuprimjer regularnosti.

## 4. Odvojene periodičke kontrole
Puna nelinearna 3D periodička Fourier–Galerkin NS, strogi 2/3 rez, projekcija i RK4, B=12, analitički Fourierovi koeficijenti periodiziranog Gaussa. Referenca je točna toplinska evolucija istog konačnog Gaussa. Šest novih pokretanja; 466 krajnjih uzoraka uključujući početne i preklapanje, nisu neovisni. Za perturbaciju a=1.92, ν=.8, dodan je .008 curl(e_x exp(-|x-c|²/(2*.7²))), c=(.9,-.6,.4), χ^-1/ν=π*.01/4<.01 na R³. Nije simetrična početna geometrija. Za ν=.5,a=1.25 riječ je o amplitudno-vremenski skaliranom istom toku, ne neovisnom testu.
|N|dt|a|ν|T|max X|integral D (trapez)|
|---:|---:|---:|---:|---:|---:|---:|
|32|.02|2.5|1|1|.0630263441|.1348754793|
|32|.01|2.5|1|1|.0630503588|.1350340118|
|48|.01|2.5|1|1|.0630508455|.1350507468|
|32|.02|2.6|1|1|.0682022021|.1460258347|
|32|.02|1.25|.5|2|.0315251794|.1350340118|
|32|.02|1.92 + perturbacija|.8|1.2|.0465850253|.1229986390|
Pozitivni slučajevi: najveći uzorkovani omjer X_periodic/y_R3 ≤.885514 (ilustrativna međudomenski usporedba, ne matematička T³ ograda). Na N32 dt .02→.01 maksimalna razlika zajedničkih uzoraka X=1.14701e-6; N32→48 uz isti dt=.01: 3.18016e-6. Max razlika D redom 1.81459e-5 i 1.28104e-4. Max modalna divergencija 1.98e-18; energija monoton pada u svim pokretanjima. Max relativni spektralni rep N32 oko 1.01e-7, N48 2.97e-14 (metrika vanjskih radijalnih modova, ne strogi bound nerazlučenog repa). Negativni 2.6 tok i dalje gladak u numerici kroz T=1. Nema odvojenog sweepa veličine domene, intervalne prostorno-vremenske konvergencije ni novog neperiodičkog numeričkog rješenja. Analitički zaključak na R³ ne ovisi o periodičkoj numerici.

## 5. Provenance i sljedeći napad
Pregledani oba PDF-a 2.6 (Library izvadci S4/S5 i N4/N5), kanonski main README/STATUS/DOCUMENTS/INDEX/PROTOCOL, stari 2.7 registar, v2 README i inventar 333 blokova, A22, GND17 i GND18, zadnji PR-ovi i 15 runova; popis 81 workflowa i runtime/genesis strukture, komentari #291/#153 i lokalni GND09/GND11/GND16 artefakti. Središnji 2.8 blob e68f1c2dadea37d0b63f65a6d8e8c34344e12c90 dostupan kao base64 kroz GitHub, ali prijenos u lokalni PDF alat nije uspio; puni dokument 2.8 nije ponovno pregledan ni zamijenjen. GND18 sačuvan. GND11-CRITICAL #360 exact run 48772820723 SUCCESS, svih pet ishoda iz loga provjereno, bez neovisne recenzije. GND09-R #359 exact SUCCESS/Core FAILURE: originalni artefakt 16516557365 core.json stvarno preuzet, poruka 'Use homogeneous premises and a homogeneous <= conclusion.' Ispravljen samo istraživački ulaz homogenizacijom i konzervativnim skaliranjem 10^-6, commit ff4ef8087065bc5a581dc84e871346fadc85b6ed. Novi run 48779110624 2/2 SUCCESS, log Corea potvrđuje 3 IMPLICATION_PROVED, 1 IMPLICATION_REFUTED, 1 OPEN_ANALYTIC. Ne tvrdi se Core dokaz PDE. Nisu ponavljane stare DNS putanje ni mijenjani runtime, raspored ili dokazna memorija.
Lokalna PDF dopuna DRNAS_Sinteza_2_8_A23_Gauss.pdf, 3 str., render pregledan, 158256 bytes, SHA256 d69f01ea8cbaca3a6e568fa96b2ca000a99523ce5c710b8bc456fb04ea1d87b3. ZIP DRNAS_FT30_A23_Gauss_reprodukcija.zip 154444 bytes, CRC PASS, 15 stavki, SHA256 7c36d65831a81c3f51cf2ca18fe984655a1e26b5b6f082c7b1b3f101090a0ed2. check.py, cert.json, dns.py, 6 DNS tragova, audit.json, reproduce.txt, render i izvor. Binarni prijenos nije potvrđen. Egzaktna lokalna provjera u evidence/FT30-A23/check.py; CI zasebno. Sljedeće generalizirati kapacitet na stvarne višekomponentne neperiodičke reziduale s različitim profilima M²/F, vezati uz χ¹ i degeneraciju gradijenta A22. Globalna regularnost za proizvoljan podatak UNKNOWN.
