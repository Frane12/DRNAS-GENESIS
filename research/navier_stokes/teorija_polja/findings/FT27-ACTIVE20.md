# FT27-07 / ACTIVE20 — nesimetrični kubni odziv

11.12.2026. Nastavak FT27-06 / ACTIVE19 iz DOPUNA_2_7_REGISTAR.md. Pregled aktualnog maina i #291: FT28-A02 (#355) već je spojen; FT29 materijalni obrat i projekcijska korekcija (#356–357) zasebna aktivna istraživanja, nisu ponovljena. Cilj je ukloniti refleksijsku simetriju ACTIVE19 i provjeriti nelinearni član kubne predikcije na novom ulazu.

## Postav i izvod
Isti glatki kompaktni sferni profili brzine u=f(|x-c|²)n×(x-c) iz ACTIVE19, f(s)=exp(-1/(1-s)) za s<1, izvan nula. Izvor c=(-1.25,0,0), prijamnik c=(1.25,0,0), jedinične osi dobivene normiranjem n_P=(.2,.7,.68), n_Q=(.4,-.3,.866) (slabiji signal) ili (.15,.12,.98) (jači signal). Materijalna kocka polustranice .18 pomaknuta u odnosu na prijamnik za (.12,.08,-.06), 216 Gaussovih oznaka. Uparene putanje Q i Q+P, ista viskoznost. Slobodnoprostorna linearna Newtonova konvolucija na konačnom prozoru L=6, stencil 6. reda, RK4, materijalna interpolacija 5. stupnja; u=u₀+BS(ω−ω₀). Nema periodičkih kopija, nije certificirana kontinuumska evolucija.

f(t)=δlog C(t), C=∫_V |ω|^(3/2), f(0)=f'(0)=0. A₀=f''(0), A₁=f'''(0)/3, f=A₀t²/2+A₁t³/2+O(t⁴). FT27-06 izvod daje A₁=K_N+νK_V uz disjunktne početne potpore i glatkoću. Za obje početne brzine obrnute, formalna reverzija u(t)→−u(−t), ν→−ν, daje A₁(−u₀,ν)=−A₁(u₀,−ν)=−K_N+νK_V; A₀ je nepromijenjen. Ovo je identitet početnih derivacija, ne tvrdnja o dobro postavljenom problemu za negativnu viskoznost. Poluzbroj i polurazlika kubnih koeficijenata odvajaju doprinos. Jedinice A₀ T⁻², A₁ i K_N T⁻³, K_V L⁻²T⁻².

## Stvarno izvedeni početni računi
7 jet konfiguracija za slabiji signal (N64 ν=0/.04/.08, N80 i N96 ν=0/.04); 6 za jači signal (N64 ν=0/.04/.08, N80 ν=0/.04 i N64 obrnute obje osi ν=.04). N96 samo početne derivacije. Na lokalnim uzorcima početne vrijednosti i zajednički prvi jetovi jednaki u diskretnoj aritmetici. Bez vremenskog fita.

| signal | N | K_N | K_V iz (A₁(.04)−A₁(0))/.04 |
|---|---:|---:|---:|
| slabiji |64|−7.8919932532e−7|−2.0648994542e−5|
| slabiji |80|−7.7407122538e−7|−3.2224322716e−5|
| slabiji |96|−7.7534076039e−7|−2.9600186788e−5|
| jači |64|3.9056482916e−7|−6.4199956450e−4|
| jači |80|4.0754361894e−7|−6.6174599024e−4|

Na N64 afini defekt A₁(.08)−2A₁(.04)+A₁(0) = −4.3656e−11 i +2.2929e−11. Jači signal: A₁(.04) prije/poslije obrata obje osi = −2.5289417751e−5 / −2.6070529102e−5; polurazlika = +3.9055567547e−7, u skladu s izravnim ν=0 jetom +3.9056482916e−7. A₀ se razlikuje za oko 4.25e−14. Slabiji signal blizu poništenja: neovisna kvadratura A₀=8.7597785e−7 (N24); N96 diskretno 8.8640748e−7, oko 1.19% odstupanje. K_V N80→96 mijenja se oko 8.1% prema N80; nije dostatna konvergencija. Nelinearni član nije općenito nula niti fiksnog predznaka u ovoj numeričkoj provjeri.

## Vremenski holdout na novom ulazu
N64 L6 ν=.04 dt=.005 T=.02, jači signal, dvije dovršene pune NS putanje. Neovisna 24³/32³ kvadratura A₀=3.7466547781e−5 / 3.7466609293e−5; A₁ iz početnog N64 RHS=−2.5289417751e−5. Mjereni A(t)=2δlog C/t² uz oduzimanje početne razlike: t=.005/.010/.015/.020: 3.7390552867e−5 / 3.7265053231e−5 / 3.7140208855e−5 / 3.7016056749e−5. Na t=.02 pogreška početnog A₀ prema mjerenju 1.217181%; kvadratura A₀ plus kubni jet .149221%; oba diskretna koeficijenta .013908%. Bez kalibracije na vremenske uzorke. Nema vremenskog testa druge geometrije ili N80; nema zasebnog dt/L testa. Završni curl mismatch 1.3516%; energetski rezidual zajedničke putanje 1.3871% viskoznog gubitka. Numerička potpora kratkom odzivu, ne stroga ograda Taylorova ostatka niti kontinuumski certifikat.

## Izvori, status i nastavak
Lokalni izvor DRNAS_R3_ACTIVE19.zip (hash iz FT27-06 registra), postojeći active.py/jet.py uz promjene osi i oznaka. Novi reprodukcijski ZIP DRNAS_R3_ACTIVE20.zip, CRC PASS, SHA256 aeeaa7603ac1a78a13fa485fbac537f680e36fc4e868b707bcf0b75cb3b4d483; isporučen u razgovoru, nije binarno učitan na GitHub. Sadrži modificirani kod, 13 početnih jetova i dvije vremenske putanje. Native Core NOT_RUN; neovisna recenzija i rigorozna PDE greška otvorene. Sljedeće: finija vremenska evolucija obiju geometrija, osobito blizu neutralnog kuta, odvojena dt/L kontrola, zatim egzaktni četvrti član ili validirani ostatak za predviđanje obrata. Ne duplicirati #357; povezati s njegovom projekcijskom korekcijom tek nakon provjere. Globalni R³ UNKNOWN. Nema izmjene solvera, dokazne memorije ni rasporeda.