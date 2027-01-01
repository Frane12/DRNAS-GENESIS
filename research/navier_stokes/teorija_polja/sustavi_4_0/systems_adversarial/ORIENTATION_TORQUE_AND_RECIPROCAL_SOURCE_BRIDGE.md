# FIZIKA FIRST — stvarni zaokret vrtložnosti i povratni tlak

Base: bc6607a1859d856f5892d9a08f4dc24a33d183a1. Analitički spoj s korisnikovim dokumentom DRNAS_samokocenje_tri_osi(1).md, posebno (4)–(14), i našim zakonom omjera rotacijskog viška. Sve je na jednoj punoj glatkoj neforsiranoj 3DNS evoluciji na R³. ¾D₃ netaknuto. Global regularity OPEN.

## 1. Što se može zaključiti iz dokumenta

Na periodičkoj 36×384×36 kontroli [2.32,4.68] izbor fiksne zajedničke početne osi daje B=-61.585 ×10^-6, praćenje vodeće osi +191.395 ×10^-6, a prava lokalna kontrakcija +178.076 ×10^-6. Pozitivan B je kočenje, ne kinetički tlačni rad. Dijagonalni zbroj -85.559 i mješoviti +263.636 u istoj jedinici. To je konkretna preinaka znaka zbog punog tenzora u tom pokusu, ne opći zakon ni kauzalna intervencija. Jedna druga točkasta maska daje B=-0.049683, F=-0.118232; ne smije se zbrojiti sa zonskim rezultatom. Prikazane kontrole su periodičke i prvi povrat, ne novi test drugog povrata. Geometrijske jednakosti (5)–(6) dokumenta slijede iz y⊗y+z⊗z=|y|²Π i dvije materijalne integracije po vremenu; ne tretirati Q kao novu disipaciju.

Posebno je korisna definicija stvarno prenesenog zapisa Lh=-2 e_zone S:T(cq), h(a)=0, L=D_t−νΔ. Na istom polju treba voditi h kroz cijeli drugi ciklus, a ne resetirati na rekordima. Eulerov integral izvora i advekcijsko-difuzijski zapis različite su atribucije; ne smiju se zbrajati. Ako maska prijema i nosač izvora nisu razmaknuti, tr K nije nula.

## 2. Egzaktni vektorski most bez dijeljenja pri nulama

Neka w=ω, m=|w|², H=∇²p, A=∇u, S=sym A, D=D_t, P=w·Sw. D w=Sw+νΔw. U punoj jednadžbi

    D²w = -H w + V,
    V = ν[(ΔS)w + SΔw + DΔw],
    DΔw = ΔDw - (Δu)·∇w - 2Σ_i (∂_i u)·∇∂_i w.

Definiraj pravi vektorski moment promjene smjera J=w×Dw. Ovo nije novi energijski izvor ili disipacija. Egzaktno

    DJ = -w×Hw + w×V.                                       (A)

Dokaz: Dw×Dw=0, a Ωw=0 poništava kvadratni S pri D²w. Za bilo koji povratni Hessian K, razdvajanje -w×Kw - w×(H−K)w + w×V je potpisano i potpuno. Izotropni dio H ili K daje nula vektorskog momenta. Ne nestaje iz uzdužnog rada. (A) vrijedi i pri w=0 ili sudaru vlastitih vrijednosti, bez odabira osi. Za Galerkin dodati stvarni rezidual r u D²w; ne pretpostavljati nulu.

Za m>0 neka e=w/√m, α=P/m, b=(I-eeᵀ)Se, B=(I-eeᵀ)S(I-eeᵀ)+(α/2)(I-eeᵀ). Neka J_s=w×Sw, J_ν=ν w×Δw. Tada J=J_s+J_ν, a

    |J| = m |De|,
    |Dw|² = (w·Dw)²/m + |J|²/m,
    4|J_s|² ≤ 2m²|S|²−3P².                                (B)

Posljednja nejednakost slijedi egzaktno iz |S|²=3α²/2+2|b|²+|B|² i |J_s|²=m²|b|². Ako q=|S|²−m/2<0 i θ=−q/m, onda

    |J_s|²/m³ ≤ 1/4 − θ/2 − 3α²/(4m).                     (C)

Ovo je stvaran geometrijski limit relativnog zakretanja samom deformacijom kada rotacija preuzme izvor q. Nije limit ukupnog J: viskozni J_ν je zaseban i može i helpati i kočiti zakret. (B) kvantificira zašto Q iz predanog dokumenta uključuje promjenu iznosa, ne samo orijentaciju. Sve normalizirane tvrdnje samo na m>0; (A) i nenormalizirano (B) vrijede i na nulama.

## 3. Razdvojiti izvor, iznos i stvarni zakret istog povratnog Hessiana

Za G=−wᵀKw (pozitivno napajanje P), neka K bude simetrični povrat iz istog h. Egzaktni materijalni račun:

    DG = G_src + G_amp + G_rot,
    G_src = −wᵀ(DK)w,
    G_amp = 2(w·Dw)G/m,
    G_rot = −2 J·(w×Kw)/m.                                  (D)

Iz Lagrangeove vektorske jednakosti J·(w×Kw)=m Dw·Kw−(w·Dw)(w·Kw). Stoga (D) zbraja točno −wᵀ(DK)w−2Dw·Kw. D K uključuje komutator T s advekcijom i sve derivacije maski, ne samo D h. G_src i G_amp zadržavaju puni trag; G_rot ne ovisi o skalarnom dijelu K. Kako |e×Ke|≤gap(K)/2, slijedi

    |G_rot| ≤ gap(K)|J|.                                  (E)

Razdvojiti G_rot na J_s i J_ν bez duplikacije. U glatkom prefiksu G_rot i G_amp imaju kontinuirani nastavak nula na m=0 iz njihovih ograda; ne dijeliti nulom u kodu. Integral iz dokumenta s težinom b−t dobiva potpisanu drugu verziju:

    ∫_a^b (b−t)G(t)dt = (b−a)² G(a)/2
      + (1/2) ∫_a^b (b−s)² [G_src+G_amp+G_rot](s)ds.

Na materijalnim oznakama može ga se integrirati prostorno bez dodatnog Jacobiana. Eulerova pokretna zona zahtijeva D masku, ili je već uključena u K. Ova formula je isti saldo koji se uspoređuje s fiksnom osi F−B, ali G_rot nije jednako F−B; ne zbrajati ih. Razlika F−B uspoređuje kontrakcije istog stvarnog polja. Ovdje razlikujemo stvarnu promjenu tlaka, stvarni porast iznosa i stvarnu promjenu osi kroz povijest.

## 4. Falsifikacija / sljedeća mapa

- PASS: (A)–(E), na razini egzaktnih tenzorskih identiteta; dodatna BigInt kontrola 20 000 slučajnih cjelobrojnih tenzorskih zapisa, uključujući 163 q<0, bez pogreške (skripta uz ovaj zapis). To nije PDE simulacija.
- NEMESIS: izvorni dokument već ima glatke R³ lokalne primjere oba predznaka; oni ne demonstriraju beskonačan niz na jednoj putanji. Prvi periodički povrat pokazuje suprotan znak stvarnog i fiksnog zonskog smjera, ali samo u toj definiciji maske.
- REFINE: naš drugi povrat na 42×448×42 oko t=8.8: P>0, q<0, izotropni odziv -130.6294, devijatorski +207.5227. N36 znak q drugačiji, projekcijski rezidual značajan. Nije izračunat novi J skor na drugom povratu. 
- Sljedeći puni DNS test, isti početni uvjet i oznake: h kao stvarna advekcijsko-difuzijska memorija bez resetiranja; J_s,J_ν,DJ i sve G_src/G_amp/G_rot; F,B,M,N,Q na istim vremenima. Pratiti i lokalnu θ te sve prostorne/materijalne granice, dt/2, kvadraturu i spektralne repove. Puna suma i rezidual iz izvornog RHS-a, zatim prostorno profinjenje drugog povrata.
- OPEN: nemogućnost održavanja prikazanih uvjeta na beskonačnom nizu skaliranih rekorda. (C) je trenutna nužna ograda, ne dokaz kumulativne cijene; nijedan novi energijski izvor nije potrošen niti je log 2 korišten.
