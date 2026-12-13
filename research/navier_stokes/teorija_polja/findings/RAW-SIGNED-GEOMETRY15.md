# RAW-SIGNED-GEOMETRY15 — stroga parnost i dinamika proizvodnje vrtložnosti

14.12.2026. Egzaktni identiteti za glatke nestlačive, neuzbuđene NS na R³ uz dovoljan pad/integrabilnost, ili na T³. R³ globalna regularnost OPEN. Ne tvrdi se bibliografska novost.

## 1. Obvezna kontrola predznaka
E=||u||²/2, Z=||ω||²/2, Q=||∇ω||², S=sym∇u, P=∫ω·Sω, h=Z/E (E>0), V=Q/(2E)−h²≥0 (spektralna varijanca).
E'=-2νZ; Z'=P−νQ; h'=P/E−2νV; τ'=2νh; τ=log(E(0)/E(t)).
E,Z,Q,h,V su parni pod u→−u; P je neparan. h'(u)−h'(−u)=2P/E i h'(u)+h'(−u)=−4νV. P≠0 isključuje egzaktno autonomno zatvaranje samo parnim energetskim momentima (čak i cijelim energetskim spektrom). Suprotni strogi predznaci h' postoje ako |P|/E>2νV. Ovo je usporedba početnih tangenti, ne vremenska simetrija viskoznog NS. P uključuje orijentaciju, deformaciju i fazne korelacije. P nije samo funkcija energije. Uvažiti oba predznaka i oba smjera skalnog prijenosa, bez dvostrukog uračunavanja disipacije. Energetski sat nije neovisna nova varijabla.

## 2. Egzaktna dinamika P iz punih NS
D_t=∂t+u·∇; A_ij=∂_j u_i; Ω=(A−Aᵀ)/2; H_p=∇²p; Δp=−tr(A²).
D_t ω=Sω+νΔω; D_t S=−S²−Ω²−H_p+νΔS; Ωω=0.
Integracija materijalne derivacije ω·Sω (transportni integral nula) daje:
P'=J+νK,
J=∫(|Sω|²−ω·H_pω),
K=∫[2Δω·Sω+ω·(ΔS)ω]
 =−Σ_j∫[2∂_jω·S∂_jω+4∂_jω·(∂_jS)ω].
J je kvartičan i paran; K kuban i neparan; tlak je nelokalan. K nije nužno negativan: viskoznost disipira E, ne nužno potpisani P. J nije ovdje dokazano nenegativan. P'(u)+P'(−u)=2J; P'(u)−P'(−u)=2νK. Za g=P/E vrijedi g'=(J+νK)/E+2νhg. Sustav E,h,g nije zatvoren: V,J,K moraju se pratiti ili strogo ograditi. E''=−2νP+2ν²Q, pa se jednake početne energije i disipacije razlikuju u zakrivljenosti za −4νP.

## 3. Nova izvršena provjera
Python/NumPy, T³=[0,2π]³, volumenski normalizirani integrali, 24³ FFT, ν=.002. 12 unaprijed zadanih seedova 20261214–20261225, projicirani slučajni realni trigonometrijski polinomi |k_i|≤3, E=1, nulta sredina, exp(−|k|²/(4+i)) filter. Oba predznaka, 24 tangente. Zadržan puni kvadratni NS RHS (do |k_i|≤6), bez spektralnog rezanja RHS; ulazni bandlimit omogućava točno kvadratno FFT računanje i kvartičnu kvadraturu u egzaktnoj aritmetici. P' računat direktnim diferenciranjem kubnog funkcionala i neovisno preko S,ω,H_p; provjera integracije po dijelovima i centralne razlike koraka 1e−5.
Maks. apsolutni rezidual pet identiteta 2.511706120866819e−14; maks. rezidual pet parnosti 2.842170943040401e−14; maks. rezidual centralne razlike 3.3559004464223108e−9. 7/12 parova sa suprotnim h'. J pozitivan u 12/12 ovih polja (ne univerzalna tvrdnja). K oba predznaka.
Seed 20261219: h'(u)=.464695, h'(−u)=−.595752, J=23.658826, νK=−.027865. Seed 20261214: h=3.287944432133631, V=5.700492895822432, P=−.09398710866500623, h'=-.11678908024829601 i +.0711851370817163, J=7.457391618726265, νK=−.0011139994758731782.
Ovo nisu nove vremenske integracije, slijepi benchmark, konvergencijski dokaz ili R³ certifikat. Ranije brojčane tvrdnje iz razgovora bez izvršnog traga NE PRENOSITI kao verificirane. Ovaj audit je stvarno izvršen; lokalni check.py SHA256 864a0225b0a7f561f0535b48eaede597ebb1c79059bad6fa952b9c5c3b20f415; result.json e268b4811a7153ea490293c697a54ca7a64aba6b5453549c7e89ed783fc9715f.

## 4. Daljnji smjer
Povezati parni kvartični izvor J s potpisanim trijadama BRIDGE-TRIAD-DYNAMICS09 i s kvartičnim srednjim kanalom BRIDGE-MOVING-CLOCK14, ali ne poistovjetiti globalni J i filtrirani S4. Njihovi simboli i težine moraju se zasebno izvesti. Tražiti zajedničku potpisanu vremensku ogradu s viskoznom rezervom, ne zasebne grube apsolutne norme. Testirati negativne J, specifične P=0/J≠0 konfiguracije, i konvergenciju vremenskih integracija. R³ OPEN.
