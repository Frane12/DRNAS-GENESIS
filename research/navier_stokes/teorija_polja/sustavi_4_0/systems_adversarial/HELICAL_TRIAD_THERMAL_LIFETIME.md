# DRNAS — životni vijek konstruktivne trijade i svježa supertoplinska regeneracija

30.12.2026. **GLOBAL REGULARITY — OPEN.** Nastavlja COMPLETE_HELICAL_TRIAD_C_W_TRANSFER i MODEWISE_DUHAMEL_OVERLAP. Neforsirani puni NS R³, ν>0. Bez novih energetskih rezervi, bez zbrajanja iste W/B ili C/M₃ cijene, ¾D₃ netaknuto. Ovdje izoliramo novu vremensku obvezu stvarne visoke miješane trijade; ne tvrdimo da je preostali kvartični izvor omeđen.

## 1. Egzaktna evolucija kompleksne fazne kontrakcije

Na istoj trijadi k₁+k₂+k₃=0 s fiksnim chiralitetima, neka
    a_i(t)=û_{s_i}(t,k_i),  n_i(t)=P_{s_i}(k_i) N̂(u(t),k_i),  r_i=|k_i|,
    D(t)=det(a₁,a₂,a₃), μ=ν(r₁²+r₂²+r₃²)>0.
Ovdje D je kompleksna determinanta, NIJE disipacija D₃. Iz a_i′=−νr_i² a_i+n_i i trilinearnosti:
    **D′+μ D=F**, 
    F=det(n₁,a₂,a₃)+det(a₁,n₂,a₃)+det(a₁,a₂,n₃).
Sva tri izvora n_i iz punog N(u), uključujući sve druge trijade i Leray projekciju. Nije zatvorena izolirana triadna ODE s proizvoljnim fazama. F je stvarna kvartična kontrakcija, uključujući njene pozitivne i negativne faze.

Puni translacijski test: promjena a_i→e^{ik_i·y(t)} a_i zadržava D jer ∑k_i=0. Dodatni članovi i k_i·y′ a_i u tri izvora sume točno nestaju. Uniformno prostorno nošenje ne može samo regenerirati ovaj fazni objekt. Ne tvrdi se da su neuniformni transport, deformacija i tlak time uklonjeni.

Kad D≠0, A=|D| i φ=arg D:
    A′=−μ A+Re(conj(D)F)/A,
    φ′=Im(conj(D)F)/A².
Toplinski gubitak je realan i ne rotira fazu. Dvije jednadžbe korisne su samo gdje D≠0; globalno vodimo izvorni kompleksni zakon bez dijeljenja, uključujući sve nule i povratke.

Na miješanoj trijadi s ponovljenim s i radijusima r_a≤r_b, suprotnim r_o, stavi 
    z(t)=2s r_o(r_b−r_a) Re D(t), f(t)=2s r_o(r_b−r_a) Re F(t).
Tada z je točno kritični C-rad po potpunoj trijadi, z′+μ z=f. Za r_a=r_b sve je z=f=0. Iz W bilance S_W=Γ(t)z(t), Γ iz prethodnog rada; ne dijelimo s nulom z. U svim integralima dΠ označava fiksnu potpunu trijadnu mjeru (2π)^(-3/2)/6 ∑ signs dk₁dk₂.

## 2. Cijeli stvarni rekord i kontrolirana zajednička toplinska dob

Koristimo upravo disjunktni H_j sektor iz COMPLETE_HELICAL_TRIAD_C_W_TRANSFER: miješane trijade, min r_i>R_j=[m_j/(4L√U_j E_j)]^(2/3), θ>ε_j, L=√3/π, ε_j prethodno zaključan. Svaki stvarni potpuni C-udvostručujući interval I_j=[a_j,b_j], m_j=C(a_j),2m_j=C(b_j), uz zadržavanje svih padova unutar od zadnjeg uspona do prvog gornjeg rekorda, zadovoljava:
    ∫_{I_j}∫_{H_j} z dΠdt ≥ m_j/4+(ν/2)∫_{I_j} M₃ dt.
M₃=||Λ^(3/2)u||² nije nova rezerva. H_j je fiksan unutar I_j, jer R_j i ε_j definirani iz njegovih stvarnih rubova/cijena; ne koristi se kao prognoza prije završetka.

Hipotetski singularni niz ima m_j→∞ geometrijski, a_j,b_j→T*<∞, E_j→0, R_j/m_j^(2/3)→∞. Izaberi fiksne referencije m_*>0,R_*>0 iste jedinice i
    X_j=2+m_j/m_*+R_j/R_*,     d_j=16 log(X_j)/(νR_j²).
d_j→0; za sve dovoljno velike j imamo a_j−d_j≥0. Za t∈I_j, cijeli zapis do tog t ima C≤2m_j (prvi gornji rekord od početka). Ne uzimamo različite dobi triju faktora, nego zajednički stvarni presjek t−d_j. Duhamel z točno daje
    z(t)=e^(−μ d_j) z(t−d_j)+∫_{t−d_j}^t e^(−μ(t−s)) f(s)ds.
Stari dio se može ograditi čak sa slabijim toplinskim faktorom e^(−μd_j/2). Na H_j, |r_b−r_a|≤r_o, |z|≤2(∑r_i²)∏|a_i|. Odatle
    (∑r_i²)e^(−νd_j∑r_i²/2)
     ≤ (4/(e ν d_j)) e^(−3νR_j²d_j/4).
Iz Fourierove majorante triju L³ normi (kao prije, ∑_s|û_s|≤√2|û|) imamo ∫∏|a_i(t−d_j)|dΠ≤C_abs C(t−d_j)^(3/2). Stoga
    ∫_{H_j} e^(−μd_j/2) |z(t−d_j)| dΠ
      ≤ C_abs m_j^(3/2) R_j² X_j^(−12)/log X_j
      ≤ C_data X_j^(−17/2).
Ova zadnja gornja ograda vrijedi na cijelom I_j i vremenski je integrabilna/sumabilna uz disjunktne rekordne intervale i konačno T*. Dakle stara kontrakcija NE može napajati potrebni rast reda m_j.

I za W: S_W=αS₂+βz, |S₂|≤6 (max r_i)^3∏|a_i|, |β|≤2, α=η³/λ≤U₀/m_j na I_j (λ=√(Z/U)≥C/U). Normalizator g=W/H≤ν^-2, H prethodno definirana puna W memorija. Isti toplinski faktor uz (∑r_i²)^(3/2) daje
    ∫_{H_j} g(t) |Γ(t) e^(−μd_j) z(t−d_j)| dΠ
        ≤ C_data m_j^(3/2)(R_j³+R_j²) X_j^(−12)
        ≤ C_data X_j^(−15/2).
Nema dijeljenja s malim r_o u ovoj ocjeni: izravno se koristi αS₂+βz. Γ,α,β,g su stvarne veličine u prijamnom vremenu t. Ovo plaćanje je samo razdvajanje starog H_j potpisa, ne ponovno računanje ranije plaćenih W sektora.

## 3. Jedan zajednički svježi izvor, dva prijamna kernela

Neka K_C,j(ξ;s)=∫_{I_j∩[s,s+d_j]} e^(−μ(t−s))dt za jednu trijadnu oznaku ξ. Točno, uz L_s=max(a_j,s), U_s=min(b_j,s+d_j),
    K_C,j = 1_{L_s<U_s}[e^(−μ(L_s−s))−e^(−μ(U_s−s))]/μ,
    0≤K_C,j≤e^(−μ max(a_j−s,0))/μ.
Ne resetira se povijest na a_j; s se proteže od a_j−d_j do b_j. Zamjena integrala na kompaktnom glatkom prefiksu (prvo frekvencijski rez, zatim gustoća) i kontrola starog daju
    ∫_{a_j−d_j}^{b_j}∫_{H_j} K_C,j f(s,ξ) dΠds
      ≥ m_j/4+(ν/2)∫_{I_j} M₃ dt − o(1).
To je nužna linearna CIJELA potpisana svježa kvartična akcija na svakom potpunom kasnom C rekordu, ne samo jedan pozitivan presjek. Sve tri nelinearne reakcije u F su zajedno; čak i negativni f ostaje.

Odgovarajući K_W,j=∫_{I_j∩[s,s+d_j]} g(t)Γ(t,ξ)e^(−μ(t−s))dt. Svježi H_j W rad je isti f integriran s K_W,j. Zadržati i g,Γ, sve reverse faze; ako dodatni t-sektor koristi max r/λ(t), njegova indikatorska maska ostaje unutar kernela. Čiste helicalne W trijade i preostali W sektori moraju se računati zasebno u ISTOJ W bilanci; njihov izostanak nije dopušten. Ne tvrdi se da K_W,j ima fiksni znak općenito.

## 4. Jači test konstruktivne faze bez dijeljenja s nulom

Za proizvoljan stvarni z slijedi a.e.
    (z_+)′+μ z_+=1_{z>0} f.
Nema dodatnog impulsa na nulama prvog derivata pozitivnog dijela; vrijednost na nuli određena kontinuitetom. Za fiksni χ∈(0,1), primjerice χ=1/2, definiraj stvarni višak iznad dijela toplinskog gubitka:
    B_χ(t,ξ)=1_{z>0}[ f−(1−χ) μ z ]_+ ≥0.
Tada
    (z_+)′+χ μ z_+≤B_χ.
Sa χ=1/2, Duhamel pozitivnog dijela od t−d_j i stara ograda iz §2 daju kroz isti I_j
    ∫_{I_j}∫_{H_j} z dΠdt ≤ ∫_{I_j}∫_{H_j} z_+ dΠdt
       ≤ o(1)+∫_{a_j−d_j}^{b_j}∫_{H_j} [2/(μ)] B_{1/2}(s,ξ)dΠds.
Zato je na svakom potpunom kasnom rekordu nužno
    **∫_{a_j−d_j}^{b_j}∫_{H_j} (2/μ) B_{1/2} ≥ m_j/4+(ν/2)∫_{I_j}M₃−o(1)**.
Ovo izričito znači da trajna obnova povoljne fazne kontrakcije ne smije biti samo stara geometrija, uniformna translacija ili reakcija koja na svim pozitivnim segmentima doseže najviše polovicu stvarnog toplinskog gubitka. Suprotne faze su zadržane u jačem potpisanom zahtjevu §3; pozitivni višak §4 je dodatni nužni uvjet, ne zamjena potpisane W bilance.

Ako na cijelom kasnom pre-basin prefiksu ∫(2/μ)B_{1/2} kroz sve miješane trijade ima konačnu gornju ogradu (ili specifična gornja ograda za svaki veliki H_j prozor ostane ispod m_j/4−o(1)), singularni niz je nemoguć. SAFE cijela tako definirana podklasa. U užoj podklasi gdje f≤μz/2 kad z>0 na svim kasnim visokim H_j, B=0, odmah kontradikcija. Ne pretpostavlja se takav feedback za proizvoljan fluid. Prošireni prozori [a_j−d_j,b_j] mogu se preklapati; ne zbrajamo ih kao nezavisne energetske etape. Isti globalni pozitivni integral, ako je dokazan konačan, ne smije se ponovno plaćati.

## 5. Reproducibilni gate

[audit_helical_triad_lifetime.mjs](audit_helical_triad_lifetime.mjs) izvršen točnim cjelobrojnim računom: PASS za 2.048 kompleksnih determinantnih ekspanzija (i termalni izvod), 512 zajedničkih translacijskih poništavanja, 16.810 predznaka pozitivnog dijela te 5.472 dyadična toplinska kernela. Kernel gate koristi μ=log 2 i cjelobrojne rubove za provjeru egzaktne zatvorene formule. To nije uzorkovanje stvarnih 3DNS putanja ni dokaz konačnosti F ili B_χ.

## 6. Šta je stvarno zatvoreno

Stari fazni potpis i uniformno prostorno nošenje su isključeni kao dovoljni izvori neograničenih C rekorda; potrebe svježeg f i supertoplinskog B_χ izvora sada su eksplicitne. Daljnji dokaz treba iz zajedničke stvarne kvartične kontrakcije F s punim N-om izvesti dovoljnu gornju ogradu barem jednog od ovih potpisa na zadnjim rekordima, uz postojeću W-kočnicu. Činjenica da je ∫||Λ^(-3/2)N||² konačan sama ne daje cijenu F/μ, jer F sadrži dva stvarna visokofrekvencijska faktora. Bez pretpostavke decorrelation, bez umetanja novih sila i bez tvrdnje da svi preostali repovi propadaju. Nema novog 3DNS runa ili neovisnog vanjskog audita. ¾D₃ netaknuto.
