# FT30-GND06 — karakteristično vrijeme dinamičkog odziva
11.12.2026. | nastavak FT30-GND05 (06485dccb2a846646070066519b97dbfd3a5c1e6). Egzaktni identitet, uvjetna ograda i reanaliza arhivskih periodičkih Fourier-Galerkin putanja. R³ UNKNOWN.

## 1. Definicija i ograničenje jednostavnog modela
Na putanji filtrirane brzine v=G_l*u, q=|curl v|>0, m=tr tau>0, beta_v=D_v log q. Definiramo vrijeme odziva T_eta kao prvi h>=0 za koji |log(q(t+h)/q(t))|>=eta, uz q>0 tijekom intervala; ako takvog h nema, T_eta=∞. Ovo je promjena amplitude filtrirane vrtložnosti, ne vrijeme propagacije tlaka niti vrijeme obrata predznaka beta. η=.1 je odabrani bezdimenzionalni prag (rast oko 10.52% ili pad oko 9.52%).
Kandidati: 1/q, l/sqrt(m), l²/ν i 1/(q+sqrt(m)/l+ν/l²). Jedinice T; sqrt(m) je subfilterska RMS brzina. Koeficijenti 1 odabrani kao jednostavan dimenzijski model, ne izvedeni zakon. U arhivama l=.30, ne tvrdi se univerzalnost u l. |beta_v| je lokalna stvarna relativna stopa, pa T_eta≈eta/|beta_v| ako je dovoljno postojana i nenulta.

Egzaktna negativna kontrola univerzalne relacije T_eta=f(S,omega,ν,l) iz samo točkastog trenutnog S i omega: periodičko viskozno smicanje u_k=(A_k exp(-ν k²t) sin(ky),0,0), cijeli k>0. Na y=0 izaberemo A_k=q0/k. Za svaki k početni ∇u, S, omega na toj čestici isti, kao i ν i zadani vanjski l; ali T_eta=eta/(ν k²). Za filtrirane S_v,w, pri fiksnom Gaussovu l biramo A_k=(q0/k) exp(l²k²/2), pa su filtrirani gradijenti opet isti i isti zaključak vrijedi. Svaki pojedini tok gladak i konačnoenergetski na torusu, ne tvrdi se ista ukupna energija svih k niti primjer konačne energije na R³. Ne opovrgava model s dodatnim lokalnim spektralnim/derivacijskim informacijama. U nestlačivom modelu tlak nema akustično vrijeme propagacije.

## 2. Egzaktna uvjetna ograda odziva
D_v log q=beta_v implicira log(q(t+h)/q(t))=integral_0^h beta_v(t+s) ds. Ako |D_v beta_v|<=M na cijelom promatranom intervalu i q ostaje pozitivan, onda
|log(q(t+h)/q(t))-h beta_v(t)|<=M h²/2.
Zato je prag η nemoguć dok |beta_v(t)| h+M h²/2<η. Kada M>0 i interval pokriva potrebnu duljinu, donja ograda prvog odziva je 2η/(|beta_v(t)|+sqrt(beta_v(t)^2+2Mη)); ekvivalentno ne može nastupiti prije te vrijednosti unutar intervala. Ako |beta_v(t)|h-M h²/2>=η, odziv je nastupio do h. Za M=0 i beta_v≠0 obje ograde daju η/|beta_v|; za M=0,beta_v=0 nema odziva na tom intervalu. Potreban je nezavisan supremum M, ne izmjereni maksimum iz budućih snimki; ovdje M nije certificiran. Ograda za bilo koju glatku putanju, ne dokaz globalne regularnosti.
Numerički kandidat koristi samo prošlost: d=(beta_v(t)-beta_v(t-δ))/δ, predviđa log omjer q≈h beta_v(t)+h²d/2. δ=.05 je korak izlazne dijagnostike, ne RK4 dt. To nije egzaktna ograda i može pogriješiti na dužem horizontu.

## 3. Audit bez ponavljanja DNS
Izvori: GND04 ZIP SHA256 1a26b4b38a296a5a6c362722cb2e16b42afceb1fffba30c76ac3312fad1cf3ab i GND03 ZIP SHA256 f4711194c679533b840afac9dc4f9725d8d60a0d299a19bc1a784c3a72b900f7; CRC PASS. Pet prethodno izvedenih putanja: TG24/32, random24 ν=.02, random24/32 ν=.08. N24 dt=.01, N32 dt=.005; usporedba istovremeno mijenja N i dt; oba random toka ista obitelj početnog seeda. Podaci filtrirani l=.30, uzorci .05, valjani samo kad q>=.2 i m>0 u svim relevantnim uzorcima. Događaj: barem jedan uzorkovani |log(q_future/q_now)|>=.1 unutar h=.1,.2,.3. Ne računaju se neopaženi međuužorački ekstremi; preklapajući prozori nisu neovisni. AUC je deskriptivan. Izostavljen shear iz empirijskog AUC jer kratki trag i nema odgovarajućih pozitivnih događaja.

Nekalibrirani AUC za h=.2, bez uvjeta prethodnog uzorka (audit.py):
| polje | N | ν | |β| | q | sqrt(m)/l | q+sqrt(m)/l+ν/l² |
|---|---:|---:|---:|---:|---:|---:|
|TG|24|.02|.997|.705|.777|.760|
|TG|32|.02|.995|.705|.778|.762|
|random|24|.02|.959|.286|.548|.367|
|random|24|.08|.967|.552|.526|.545|
|random|32|.08|.968|.548|.523|.541|
Jednostavna skala |β| bolja je u svim 13 usporedbi s definiranim AUC (2 TG na h=.1 nemaju pozitivne događaje). Dodavanje konstante ν/l² ne mijenja rang u jednom slučaju, ali mijenja kalibraciju među slučajevima. Jedan faktor iz TG24, posebno po h, regresija bez presjeka na maksimalni apsolutni log pomak; h=.2 MAE |β| vs kombinirani model: random24 .02 (.0228,.0741), random24 .08 (.0212,.1321), random32 .08 (.0213,.1313). To je prijenos kalibracije na drugu obitelj polja, ne prospektivna slijepa validacija.

Zasebna uparena usporedba s prethodnim uzorkom (curvature.py): 7126 preklapajućih prozora, 2761 pozitivni prozor, 15 kombinacija putanja/h. Prognozira se maksimum apsolutnog log pomaka na istoj diskretnoj vremenskoj mreži kao meta. Kvadratna prognoza koristi samo sadašnji i prethodni β. MAE manji u svih 15/15, AUC bolji u 11/13, pogoršan na random .08 na h=.3 za obje mreže. Nema budućih podataka u prediktoru.
| polje | N | ν | h | uzorci | događaji | linear MAE | quadratic MAE | linear AUC | quadratic AUC |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|TG|24|.02|.2|480|35|.009139|.002360|.996726|.999936|
|TG|32|.02|.2|480|35|.009189|.002304|.995185|.999872|
|random|24|.02|.2|472|185|.022569|.012361|.956211|.994952|
|random|24|.08|.2|472|403|.017792|.008373|.966843|.994642|
|random|32|.08|.2|471|404|.017886|.008312|.967231|.997414|
Na random32 .08, h=.3 AUC .950052→.914076 usprkos MAE .039800→.024827; negativna kontrola univerzalnog poboljšanja. Srednja apsolutna razlika trapeznog integrala β i stvarnog log omjera q u 15 audit usporedbi najviše .00034245; to nije egzaktna vremenska kvadratura. Prijašnji random24 .02 ima velik spektralni rep .135819, ovdje nije razlučen. Nema novih DNS, neovisne Core provjere, nove mreže ni PDF-a.

## 4. Reprodukcija i kontrolna točka
DRNAS_FT30_GND06_response_audit.zip SHA256 cde261fcb852876a7b3e26296f19e55afc948292c73a01118b5044692688bba0, CRC PASS, sadrži audit.py, curvature.py i dva JSON rezultata. Pokrenuti python audit.py GND04.zip GND03.zip i python curvature.py GND04.zip GND03.zip. Binarni ZIP lokalno isporučen, nije prenesen u GitHub. Ovo je tekstualna dopuna teorije bez izmjene izvornog PDF-a ili drugih grana. Sljedeće: iz egzaktne filtrirane beta dinamike izvesti D_v beta i uporabivu neovisnu ogradu M, uključujući subfilterske i projekcijske članove te donju ogradu q; provjeriti na novim neovisnim poljima, istoj ν, različitim l, uz odvojene prostorne/vremenske kontrole. Nije dokazano da je lokalni odziv ograničen uniformno u svim skalama ili na R³.
