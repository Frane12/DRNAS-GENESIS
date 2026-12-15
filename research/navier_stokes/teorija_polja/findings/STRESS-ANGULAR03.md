# STRESS-ANGULAR03 — kutna Minkowskijeva ograda i niskofrekvencijski adapter pogreške

15.12.2026. | EGZAKTNO uz navedene premise; EXIT UVJETNO; R³ OPEN. Polazni HEAD c88354cbe39dad660f6ec6c6fdd5d2f18ce930e4. Izvori [STRESS-COV01](STRESS-COV01.md), [STRESS-MEMORY02](STRESS-MEMORY02.md), [RAW-REVISION08](RAW-REVISION08.md), [TAIL-RATE02](TAIL-RATE02.md), [issue 416](https://github.com/Frane12/DRNAS-GENESIS/issues/416), EXIT63_PENDING, TAIL-POOL09, LIFETIME13, REMOTE-COMMUTATOR14. Nije tvrdnja bibliografske novosti.

## 1. Sferna norma prije prostorne integracije

Na fizičkom R³, unitarni Fourier, n∈S², r>0, Π_n=I−nnᵀ. Za realni simetrični tenzor H(x)∈L¹ i normirani sferni prosjek, poznati momenti daju ||Π_n H(x)n||²_{L²(S²)}=||dev H(x)||²_F/5. Množenje s exp(−ir n·x) ne mijenja tu sfernu normu. Minkowski (Bochnerov integral) stoga daje

    (avg_n |Π_n Hhat(rn)n|²)^(1/2) ≤ (2π)^(-3/2)/√5 ∫||dev H(x)||_F dx.

Za H=u⊗u, ||dev H||²=2|u|⁴/3, pa s T=||u||²₂, N(u)=−Π div(u⊗u), vrijedi

    avg_n |Nhat(rn)|² ≤ (2π)^(-3) r² (2/15) T².

Za radijalni filter W s ∫r⁴|W|²<∞ slijedi ||W(D)N||²₂≤T²/(15π²) ∫r⁴|W|². Ovo je univerzalno u odnosu na polje, nije tvrdnja optimalnosti u klasi solenoidalnih polja. STRESS-COV01 cap A(R)≥2T²/15, dakle nova sferna ograda nikad nije lošija; smjer-po-smjer kovarijantna ograda ostaje valjana. Diskretna T³ ljuska nema iste sferne momente. Ne tvrditi jednakost niti predznak rada. u→−u čuva N, a mijenja znak kubnog rada. Dimenzije H=L²/t², integral H=L⁵/t², Nhat=L⁴/t².

U TAIL-RATE02 i RAW08 radijalni Cauchy daje novu konstantu C_ang=2√(2/15)/(π√5)=0.10395957349782348 u |J_low|≤C_ang E^(3/2)K^(5/2). C_ang/C_cov=√(3/5). Za pozitivan terminalni Δ, isti optimum daje c=(10/9)(4/9)^(4/5) C_ang^(−4/5)=3.552383832015232 u Y≥c Δ^(9/5)E^(−6/5)τ^(−4/5). Integralni koeficijent 5c, druga TAIL-RATE02 ograda neizmijenjena; maksimum, ne zbroj. RAW08 primjena i dalje ima rast K^(1/2) u viskoznom prozoru i nepoznat B*. Nema nove uniformne ograde S_K ili globalnog dokaza.

## 2. EXIT: rigorozna pogreška niskog Duhamelova dijela

Za glatka realna solenoidalna u,p na R³, a=(u+p)/2, e=u−p, H=u⊗u−p⊗p=a⊗e+e⊗a. Egzaktno ||dev H||²=2|a|²|e|²+(2/3)(a·e)²≤(8/3)|a|²|e|². Zato sferni RMS normalizirane razlike sile Q(r)= (2π)^(3/2)(Nhat(u)−Nhat(p))/r ne prelazi B(s)=√(8/15)||a||₂||e||₂≤√(2/15)(||u||₂+||p||₂)||e||₂. Degeneracija e=0 daje nulu; u=−p daje a=0, isti kvadratni stres. Nisu potrebni prostorni momenti pogreške.

Neka D_u,D_p označe samo nelinearne Duhamelove članove na [0,t]. Za χ⁻¹=∫|k|⁻¹|û|dk i J_K(h)=∫₀ᴷ r² exp(−ν h r²)dr, Minkowski u vremenu i sferni Cauchy daju

    ||L_K(D_u−D_p)||χ⁻¹ ≤ 4π(2π)^(-3/2) ∫₀ᵗ B(s) J_K(t−s) ds.

J_K(h)≤min(K³/3, √π/[4(νh)^(3/2)]) za h>0, J_K(0)=K³/3. Dimenzije B=L⁵/t², J=L⁻³, integrirani rezultat L²/t, kao ν. Ovaj adapter kontrolira samo nisku kuglu, nije potvrda EXIT praga. Za puni e(t), uz p_t−νΔp+Πdiv(p⊗p)=f, dodatno se moraju uključiti slobodni toplinski dio početne pogreške i −∫e^{ν(t−s)Δ}f(s)ds. Njihove niske χ⁻¹ norme mogu se ograditi sa √(4πK)||e(0)||₂ i √(4πK)∫||f||₂. Alternativa za ukupnu nisku pogrešku: √(4πK)||e(t)||₂. Uz dokazanu L² pogrešku uzeti minimum valjanih ograda. Energijska procjena pogreške: (1/2)(||e||²₂)'≤||S_p^-||∞,op ||e||²₂+||f||₂||e||₂, uz odbačenu nenegativnu ν||∇e||²; S_p^- je negativni spektralni dio simetričnog gradijenta. Gronwall uz verificirane omotače daje potrebni L² budžet; bez njih nije certifikat. Visoki rep, normalizacija χ⁻¹ i PDE adapter ostaju zasebne obveze. Ne pretpostavljati neovisnost ili zbrajati isti budžet dvaput.

## 3. Reprodukcija i zaključak

Lokalni check.py: 9000 egzaktnih Fraction regresija, 4 realna solenoidalna Gaussova vrtloga u=A(x−c) exp(−|x−c|²/2), A antisimetrična, 24 trenutna puna R³ RHS i 36 uparenih dijagnostika (6 radijusa, 6 parova), 12 propisanih vremenskih memorijskih dijagnostika. Analitički Fourier cijelog kvadratnog stresa uspoređen s 28³ Gauss–Hermite kvadraturom. Gram preklapanje provjereno s 12³ kvadraturom. Max relativni Fourier defekt 6.072927755020416e−15, Gram 3.18692120534713e−16; 0 prekoračenja, najveći omjer stvarne RMS sile/ograde .4999694833531784, parova .49996948338908587. Polja nisu evoluirana, vremenska povijest je umjetna i nije NS putanja. Ograde nisu kalibrirani prediktori. Lokalni source SHA256 efc15b746b06edcdf1450f3da4f974925e84827712ede802f5a2a4e9f7d1fbf0; JSON 76aadcba6ce8d9671cd461ac5b65e97284d5eea3d135e23157b3498b42bc8c1a.

STRESS-MEMORY02 run 49435240298 job 152170339181 SUCCESS; 6000 racionalnih, 18 R³ RHS i 12 sintetičkih memorijskih dijagnostika, max kvadratura 6.752285528936005e−15, sferni defekt 6.445151299301241e−16, 0 kršenja. Artifact 16829574953, SHA256 iz Actions metapodataka sha256:ea61e54e6dc0136bdee3aa6e032c6aa3548a66796b86a0ce4e6668681b085039, nije neovisno rehashiran. Novi CI registriran za identičan lokalni worker (git blob 5169f5fa3c71772b0228acea65f8ccaf9bdf5935). Ne tvrditi završetak prije očitanja.

Pregledani 20 zadnjih runova, 50 otvorenih PR-ova prve stranice, 183 workflow datoteke; bez aktivnih i queued pri početnoj provjeri. Pročitani RAW08, issue416, TAIL-POOL09, LIFETIME13, REMOTE-COMMUTATOR14, EXIT63_PENDING, FOURIER-MOMENT54, GLOBAL_SYNTHESIS i prethodni STRESS-COV/MEMORY. Starija 2.6 dokumenta locirana u Library, naslovni izvodi uspoređeni, ne potpuna recenzija. Povijesni certifikati 2.03/2.22, plan i potpuni binarni EXIT paket nisu pribavljeni; PR EXIT68 ostaje otvoren. Native NS-SAT/MathPhy konfiguracije postoje; nisu izvršene jer nema nove formalne kodifikacije kontinuumske implikacije. Bez ponavljanja DNS, bez proof admissiona. Najkorisniji sljedeći potez: koristiti adapter uz stvarni neovisno verificirani L² rezidual i visoki rep kad je dostupan, glavni univerzalni prioritet ostaje signed S_K/lifetime za proizvoljne početne podatke, H12, FT31-I, EXIT_R3, GLOBAL_R3 OPEN. Nova sferna ograda i EXIT adapter slijede iz iste projekcije, nisu novi fizikalni mehanizam.

Lokalno stvoren nasljednik 6.18R, 1291 stranica i 472 knjižne oznake, obje nove stranice vizualno provjerene i tri uzorkovane roditeljske stranice pixel-identical. [Manifest](../STRESS_ANGULAR03_PDF_MANIFEST.json), binarni prijenos nije izvršen.


## Završni CI audit
[Run 49444163294](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49444163294), job 152200861370 SUCCESS. 9000 Fraction, 24 single +36 pair +12 synthetic-memory diagnostics, max Fourier quadrature defect 6.072927755020416e−15, Gram 3.18692120534713e−16, 0 violations. Artifact 16833978210, SHA-256 metadata 587518d93852829646b053ef51a6b44649b397d37b4237e4ab360b2599fb506f. Output ZIP not independently downloaded/rehashed; [review](../evidence/STRESS-ANGULAR03/log_review03.json). No new DNS or proof admission.
