# DRNAS — zajednički energetsko-helicitetni W rad i optimalna geometrija stvarne sile

30.12.2026. **GLOBAL REGULARITY — OPEN.** Nastavlja W_REGENERATION_TWO_NEUTRAL_SHELLS i PRIORITY_FIVE_CHANNEL_REGENERATION. Novi fizikalni identitet za isti puni nelinearni operator, NE nova energetska/disipacijska rezerva. ¾D₃ netaknuto. R³, ν>0, bez sile izvana, na stvarnom glatkom NS prefiksu.

## 1. Dvije egzaktne neutralnosti, ne samo kinetička

N=−Π((u·∇)u), ω=curl u. Uz (u·∇)u=∇(|u|²/2)−u×ω i div ω=0:
    〈u,N〉=0,    〈ω,N〉=0.
Druga jednakost je egzaktni nelinearni helicitetni identitet: ∫ω·(u×ω)=0 točkasto, gradijent nestaje integracijom po dijelovima. Puni tlak je u N; Leray ne mijenja sparivanje sa solenoidalnim ω. Viskozna evolucija heliciteta NIJE nula i ne tretira se kao nova pozitivna bilanca.

Zadržavamo isti U,Z,C,Q,v,W,a,α,β,w(r),b(r)>0,H,g kao u W_REGENERATION_TWO_NEUTRAL_SHELLS. Za r=|k|>0 neka N̂_s i û_s budu ortogonalne helical komponente s=±1 prema operatoru curl, tj. P_s=(Π_k+s i k×/r)/2. Potpisani rad T_s=Re(conj(û_s)·N̂_s). Egzaktno ∑∫T_s=0, ∑∫s r T_s=0. Svaki presjek i sve komponente od ISTOG u i N.

Za bilo koje realne γ(t),η(t) (čak izračunate iz stvarne sile):
    P_W=∑_s∫ [w(r)−γ−η s r] T_s dk.
Ne pojavljuje se γ′ ili η′ jer mijenjamo samo trenutni test nelinearnog rada njegovim točno neutralnim dijelovima, ne deriviramo novi funkcional. Ovdje se kinetička energija i helicitet ne oduzimaju iz novih rezervi.

## 2. Optimalni zajednički kvadrat iz stvarnog spektra

Piši x=s r, f(x)=αx²+β|x|=w(r), σ_s=w(r)−γ−ηx. Iz istog H zakona slijedi
    (log H)' = (g/(3ν)) D(γ,η) − (3ν/4)g ∑_s∫ b |û_s−2σ_s N̂_s/(3ν b)|² dk,
    D(γ,η)=∑_s∫ σ_s² |N̂_s|²/b dk.
Samo jedan B, bez zbrajanja prijašnjih alternativnih plaćenih sektora. Napadi s različitim γ,η biraju jednu najbolju gornju ogradu, ne kumuliraju ih.

Za stvarnu mjeru λ na potpisanim radijusima, dλ(x)=|N̂_s(k)|²/b(r) dk push-forward x=s r, minimiziraj D=∫(f−γ−ηx)²dλ. Ako N=0, postavi D_*=0 bez dijeljenja; inače na stvarnom glatkom prefiksu svi potrebni momenti konačni (b∼r v²a² na nuli, b∼αr⁴ na velikim r). Nulti radijalni varijacijski slučaj rješava se konstantnim fitom, bez dijeljenja nulom. Za pozitivnu varijancu x optimalni parametri su
    η_* = Cov_λ(x,f)/Var_λ(x),    γ_* = E_λ f − η_* E_λ x,
    D_* = λ(R)[Var_λ(f)−Cov_λ(x,f)²/Var_λ(x)].
E,Var,Cov ovdje normalizirani s λ(R), ne proizvoljno namještene varijable. D_*≥0, omeđen iznad starim D(w(a),0), jer je stari izbor dozvoljen. Realiziran isti N, nema solverske pretpostavke da su pojedinačni donori nezavisni. Gram formula:
    D_* = det Gram_λ(1,x,f)/det Gram_λ(1,x)
        = (1/3) (∭ det[[1,x_i,f(x_i)]]_{i=1}³² dλ³)/(∬(x−y)² dλ²).
Drugi oblik slijedi iz standardnog otvaranja determinanti: trostruki integral =6 det Gram_3, dvostruki =2 det Gram_2. Kad su sva tri x istog predznaka, determinanta je α puta Vandermonde, tj. ±α∏_{i<j}(x_j−x_i). Pri miješanim chiralitetima zadržati β|x|, NE tretirati kao isti polinom u x. Ovo je točno stvarna neafina disperzija izvora na potpisanim radijusima.

**Nužna cijena singularnog kandidata.** Iz prethodnog W/C rekorda postoji τ_j s H(τ_j)≥(b_* m_j/2)^(2/3)/4. Zato
    ∫₀^{τ_j} g D_* dt ≥ 2ν log(m_j/m₀) − C_data
na svim dovoljno velikim potpunim C-udvostručenjima. Zapravo jednaka nužna donja ograda vrijedi za potpisani dio nakon zadržavanja egzaktno negativnog kvadrata s istim g. Svaki hipotetski singularni rep mora imati beskonačnu kumulativnu neafinu potpisanu spektralnu disperziju N, ne samo veliki ||N||. Ako ∫ g D_* konačan (ili cjeloviti potpisani rad s negativnim kvadratom omeđen odozgo na završnom podnizu), prethodna H/W/C bilanca daje regularnost. Cijela ta podklasa SAFE; terminalni outside rep UNSAT, svi potomci nasljeđuju.

## 3. Eksplicitno plaćanje pomičnih chiralnih zona

Odaberi s₀∈{−1,+1} i γ=−α a², η=s₀ v (tangentni fit na x=s₀a). Budući da β=v−2αa, na s=s₀ imamo
    σ_s=α(r−a)²,
dok na s=−s₀ ostaje
    σ_s=α(r−a)²+2v r.
Suprotna chiralnost NIJE odbačena i nije plaćena isti način. Uz μ_t(dk,s)=r^-3 |N̂_s(k)|² dk, ukupni ∫ μ≤E_N iz obične energije. Neka F_s=g r³σ_s²/b. Na dominantnoj chiralnosti, za 0<r≤2a i δ=r−a:
    F_{s₀}≤2g δ² i F_{s₀}≤4g α² δ⁴/v².
Prvi bound iz nazivnika (αr+v)δ², drugi iz v²a². Zato svaka zona
    r≤2a, |r−a| ≤ max(√(K/(2g)), (K v²/(4g α²))^(1/4))
ima F_{s₀}≤K. Kvartični pad na realnoj neutralnoj frekvenciji, umjesto prethodnog kvadratnog. Suprotna komponenta na r=a ima F_{−s₀}=4g a², pa je moguće da plaćanje nije poboljšano. Ne tvrdi se da je cijeli fluid dominantno heličan.

Općenitije slobodno odaberi dva različita pozitivna radijusa r₁,r₂ na istoj chiralnosti s₀; γ=−α r₁r₂, η=s₀[α(r₁+r₂)+β]. Tada **egzaktno**
    σ_{s₀}=α(r−r₁)(r−r₂),
    σ_{−s₀}=α(r+r₁)(r+r₂)+2βr.
Ako r₁=a, za r≤2a odmah F_{s₀}≤2g(r−r₂)² (uključujući r=a). Dakle izbor r₂ može pratiti stvarni pokretni donatorski radijus iste chiralnosti. Za miješane znakove koristi se interpolacija f(s_i r_i) na dva potpisana radijusa, ne gornja formula za jednu chiralnost. Izbor parametara ne mijenja fizičke jednadžbe.

Za bilo koji izabrani fit, P_K={(k,s):F_s≤K}, E_K komplement. Jednom platiti ∫_{P_K} ukupnu g kontrakciju minus pripadni kvadrat ≤K E_N/(3ν); na E_K zadržati punu potpisanu kontrakciju i preostali b. Posebna rigorozna SAFE podklasa: za neki K i stvarni mjerni fit iz ukupne sile, ∫_{E_K} F_s dμ dt konačan na završnom prefiksu. Jači dokazni kriterij je uniformna ponderirana g D_*/μ opća ograda (kod μ=0 postavi nulu); već je ∫μ dt konačan. Ne treba fiksni apsolutni frekvencijski cutoff, jer obje deklarirane zone mogu se pomicati i rasti. Ako izabrani fit ne daje poboljšanje, vratiti energetski fit η=0, ne zbrajati budžete.

## 4. Dodatna stvarna zabrana: helicitet prisiljava suprotnu chiralnost

C_s=∫r|û_s|², M_{3,s}=∫r³|û_s|² (ovo NIJE zaštićena rezerva D₃), P_{1,s}=∫r T_s. Puna nelinearna neutralnost heliciteta daje **P_{1,+}=P_{1,−}**, egzaktno i za miješani znak. Nije zahtjev da ih svaka pojedinačna trijada isto napaja. Stoga
    C_s′=2P_{1,s}−2νM_{3,s},   h=C_+−C_−=〈u,ω〉,
    h′=−2ν(M_{3,+}−M_{3,−}),    C=C_++C_−.
Ovo spaja reakcije obiju chiralnosti iz istog u; ne mijenja jednadžbu niti pretpostavlja očuvanje viskoznog heliciteta. 

Za fiksan s, na cijelom stvarnom intervalu [a,t]:
    C(t)−C(a)=2(C_{−s}(t)−C_{−s}(a))+2ν∫(M_{3,−s}−M_{3,s})dt.
Na svakom potpunom C udvostručenju m→2m zato za SVAKI od dva izbora s vrijedi najmanje jedno:
    ΔC_{−s}≥m/4  ILI  2ν∫(M_{3,−s}−M_{3,s})dt≥m/2.
Ostaje potpis cijelog intervala, uključujući sve povratke. Dakle beskonačne kritične obnove ne može plaćati jedna chiralnost samostalno bez stvarnog odgovora druge: ili regenerira njenu kritičnu pohranu, ili njena viskozna spektralna cijena premašuje onu prve za sve veći iznos.

Jače za promjenjiv dominantni znak: m_c=min(C_+,C_−), s(t)=sign h (na h=0 uzmi 0). A.e. vrijedi (|h|)'=−2ν s(t)(M_{3,+}−M_{3,−}). Izravno
    C(t) ≤ |h(a)|+2 sup_{[a,t]} m_c +2ν∫_a^t [−s(t)(M_{3,+}−M_{3,−})]_+ dt.
Ako je m_c omeđen na završnom glatkom prefiksu i zadnji integral konačan, C je omeđen: **SAFE cijela podklasa**, UNSAT svi terminalni repovi u njoj. Posebno trajno m_c omeđeno uz slabiju ili jednaku M₃ cijenu nedominantne chiralnosti daje regularnost; trajno čista chiralnost na stvarnoj punoj NS povijesti također (C=|h| ne raste). Nemoj pretpostaviti da je čista chiralnost u t=0 invariantna za puni NS. 
Ako m_c≤M na svakom dovoljno kasnom presjeku, tada u svakom punom C rekordu s m>2M dominantni znak ne može promijeniti predznak jer C≥m i h=0 bi zahtijevalo m_c≥m/2. Na takvom zapisu cijeli potpisani manjinski viskozni višak je ≥ m−2M nakon množenja s 2ν. To je nužna cijena reda m po rekordu, ne samo log m. Ne znamo univerzalno ograničiti taj M₃-višak (ne smije se proglasiti plaćenim običnom energijom). 

## 5. Racionalni audit

[audit_W_helicity_dispersion.mjs](audit_W_helicity_dispersion.mjs) izvršen točnim racionalnim računom: 64 regresijska i 64 Gram/multimomentna testa, 23.552 tangentna identiteta, 13.248 provjera zona i 23.552 dvopojasna identiteta/ograde. Svi PASS, algebraički gate, ne DNS ili neovisna potvrda regularnosti. Multiplikator s helicitetom ne smije se zbrajati sa starom alternativnom W ogradom.

## 6. Šta smo stvarno isključili

Isključeni su cijeli terminalni repovi u kojima stvarni nelinearni N ne može kumulativno razviti dovoljno neafine chiralne frekvencijske disperzije, po gornjim eksplicitnim normnim i potpisanim predikatima. Ovo je analitička implementacija dodatne zajedničke fizike koja vrijedi za proizvoljan legalni početak. Nije dokazano da proizvoljan NS fluid ostaje u tim klasama: suprotna chiralnost, širok spektralni rep i nužna stvarna fazna kontrakcija ostaju otvoreni. Nije izvedena univerzalna monotona heličnost niti uvedena helical decimation jednadžba. Sljedeći zadatak iz pune N_t dinamike: isključiti upravo neograničenu optimalnu D_* regeneraciju nakon negativnog kvadrata. **¾D₃ netaknuto; globalna regularnost OTVORENA.**
