# DRNAS — kumulativna ograda udaljenih svježih trijadnih izvora iz obične energije

30.12.2026. **GLOBAL REGULARITY — OPEN.** Nastavlja HELICAL_TRIAD_THERMAL_LIFETIME, COMPLETE_HELICAL_TRIAD_C_W_TRANSFER i MODEWISE_DUHAMEL_OVERLAP. Nema novog izvoda višeg reda: ostajemo na istom stvarnom F. Neforsirani puni NS R³, ν>0. Bez novih energetskih rezervi / ¾D₃ netaknuto.

## 1. Isti stvarni F, preklop toplinske memorije plaćamo samo jednom

Na trijadi ξ=(k_i,s_i) s fiksnim vektorima tako da k₁+k₂+k₃=0, neka a_i=û_{s_i}(k_i), n_i=P_{s_i}N̂, 
    F_i=det(a₁,...,n_i,...,a₃), F=Σ_i F_i,
    μ=νΣ_i |k_i|².
Za miješanu trijadu s istosmjernima a,b i suprotnim o, r_a≤r_b:
    z=2s r_o(r_b−r_a) Re det(a₁,a₂,a₃),
    f_i=2s r_o(r_b−r_a) Re F_i,
    z′+μ z=Σ_i f_i.
Za W: gP_W isti potpis g(t)Γ(t,ξ)z(t), s Γ iz COMPLETE_HELICAL_TRIAD_C_W_TRANSFER. H_j, I_j=[a_j,b_j], m_j i d_j su zaključani stvarni rekordni sektori iz HELICAL_TRIAD_THERMAL_LIFETIME; stari dio je već sumabilan. Ne računati ga ovdje drugi put.

C svježi kernel K_C,j(ξ;s)=∫_{I_j∩[s,s+d_j]} 1_{H_j}(ξ) e^(−μ(t−s))dt. Budući da su I_j disjunktni, iako se prošireni IZVORNI prozori međusobno preklapaju,
    **Σ_j K_C,j(ξ;s) ≤ ∫_s^∞ e^(−μ(t−s))dt = 1/μ.**
Isto vrijedi za apsolutnu W kernel cijenu nakon supremuma stvarnih prijamnih g(t),α(t),β(t) nad kasnim rekordima. Na njima g≤ν^-2, |β|≤2, α≤U₀/m_* za m_j≥m_*>0. Nema neograničenog multipliciteta plaćanja istog s; zadržavamo ta vremena i sve rubove. Ako ograničimo W prijamni sektor s |g(t)Γ(t,ξ)|≤G, njegova suma apsolutnih kernela ≤G/μ. 
To dopušta dokaz apsolutne KUMULATIVNE gornje ograde kroz sve disjunktne rekorde iz jedne integralne cijene, BEZ pretpostavke konačnosti ukupnog M₃.

## 2. Prostorna razdioba jednog izvora

Koristi fiksni referentni radijus k_*>0 i dyadičke K=2^n k_*, n≥0, K≤max_i r_i<2K. Na kasnim rekordima min r_i>R_j→∞, pa nema ranih nižih K. Uvedi 
    L_p(K)=min(K/4,k_*(K/k_*)^p).
Ako je jedan radijus l≤L_p(K), on je jedini mali radijus; druga dva su u S_K=[K/2,2K]. Pojasevi S_K preklapaju se najviše triplom multiplicitetom (rubovi mjere nula); fiksni slot i jedinstveni K ne knjiže se više puta. Svi maskirani sektori su simetrični u zajedničkoj permutaciji trijadnih oznaka. U F_i razdvoji je li njegov n_i mali, ili je mali jedan od dvaju a_j; to su disjunktne mogućnosti. Razlikuj i je li mali radijus od suprotne chiralnosti o; to je stvarni geometrijski faktor važan za cijenu.

Neka Z_K=∫_{S_K}r²|û|², e_K²=∫_{S_K}r^-3 |N̂|². Zaključane univerzalno konačne cijene:
    ∫ Z dt≤U₀/(2ν),
    ∫ ||Λ^-3/2 N||²dt≤E_N=(c C_S)² U₀²/(4ν).
Točno iz N=−Π div(u⊗u) i unitarne Fourierove konvencije:
    |N̂(k)|≤(2π)^(-3/2) |k| U,
    ∫_{|k|≤L}|N̂|dk≤π(2π)^(-3/2) U L⁴.
Ovo je puna stvarna sila s Lerayem, ne zamrznuta advektivna sila. Također
    ∫_{|k|≤L}|û|dk≤(4π/3)^(1/2)L^(3/2)√U.
Zbroj helicalnih amplituda po znaku ≤√2 puta puni modul (i za N); fiksni Fourierovi i slot faktori ulaze u univerzalnu konstantu. |det(n_i,a_j,a_k)|≤|n_i||a_j||a_k|. Za mali faktor L¹ u Fourieru i dva preostala u L², Cauchy prijenos po trijadi daje donje procjene. Nema pretpostavke neovisnih faza, jer se apsolutni bound koristi samo u ovim plativim sektorima.

## 3. Mali N slot: apsolutno KUMULATIVNO plativ iz obične energije

Ako je stvarni n_i mali faktor l≤L, a_j,a_k oba u S_K, tada
    ∫_{slot,K,l≤L}|F_i| dΠ ≤ c U L⁴ K^-2 Z_K.
Na svim miješanim trijadama |2r_o(r_b−r_a)|/μ≤2/ν. Ako je baš mali radijus o, tada r_b−r_a≤r_o=l, pa je faktor ≤2 L²/(ν K²).

Zato su kroz cijelu POVIJEST plativi:
- C, mali N istosmjerni slot: L=L_{1/2}(K), jer L⁴/K² je uniformno omeđen;
- C, mali N suprotnog chiraliteta: L=L_{2/3}(K), jer L⁶/K⁴ je uniformno omeđen.
Oboje daju ∑_K∫ c_data U Z_K≤c_data U₀²/(2ν). 

Za W ne dijelimo s malim r_o. `Γ 2s r_o(r_b−r_a)` je puni α S₂+β S_C koeficijent bez Ξ, s
    S₂/Ξ=s(r_b−r_a)(r_o+r_a)(r_o+r_b).
Opći modul tog α dijela / μ ≤ c α K/ν; ako je mali r_o=l, tada ≤c α L/ν. Stvarni g,α,β uniformno omeđeni na prijamnom vremenu kasnih rekorda. Po §1, ista Fourierova cijena plaća **obje C i normaliziranu W memoriju** na užem sektoru:
- mali N istosmjerne chiralnosti, L=L_{1/4}(K): L⁴(1+K)/K² omeđeno;
- mali N suprotne chiralnosti, L=L_{2/5}(K): L⁴(1+L)/K² omeđeno.
Konstante u zapisima 1+K ili 1+L podrazumijevaju fiksnu referentnu jedinicu k_*; mogu se pisati 1+K/k_* i 1+L/k_*. Ovo nije dodatna cijena B; navedene su dvije gornje ocjene ISTOG izvora u dvije različite postojeće bilance. Ne zbrajati ih kao novu disipaciju. C može platiti i šire gore navedene zone; njihov W član ostaje u odgovarajućem W ostatku.

## 4. Mali suprotni u slot s visokim N: sada stvarno koristimo konačnu negativnu normu sile

Neka je mali radijus r_o≤L(K) fizički a_o (ne n_o); n_i i drugi a_j su oba visoka istosmjerna faktora u S_K. Iz `||N̂_{S_K}||₂≤(2K)^(3/2)e_K`, `||û_{S_K}||₂≤2√Z_K/K` i niskog Fourier L¹:
    ∫_{slot,K}|F_i|dΠ ≤ c L^(3/2)√U K^(1/2) e_K√Z_K.
Geometrijski nužni faktor C/mu zbog r_o(r_b−r_a)≤r_o² daje još L²/K². Uz L=L_{3/7}(K) 
    ∫_{plaćenom slot,K} |f_i|/μ dΠ ≤ c_data √U e_K√Z_K,
jer L^(7/2)/K^(3/2) uniformno omeđeno. Zbroj svih K Cauchy i vremenski Cauchy daju
    ∫∑_K √U e_K√Z_K dt
    ≤ 3√U₀ (∫||Λ^-3/2 N||²)^(1/2) (∫ Z)^(1/2)
    ≤ c_data <∞.
To je stvarna zajednička kumulativna ograda iz već poznatih konačnih normi. Ne upotrijebiti nepoznati ∫||N||₂² ni ∫M₃. W dio ove iste zone također je plativ na prijamnom podsektoru s |gΓ|≤G za fiksni G, po §1. Bez tog dodatnog uvjeta W ponder može rasti s K i ovaj izvod ga NE plaća. 
Za mali istosmjerni u slot i visoki N nema r_o²/K² faktora; ta zona ostaje otvorena. Ne pretpostaviti da je njezino neuniformno nošenje nula na temelju egzaktne uniformne translacijske neutralnosti.

## 5. Egzaktni audit

[audit_fresh_remote_source_bound.mjs](audit_fresh_remote_source_bound.mjs) izvršen točnim cjelobrojnim računom: PASS za pet rubnih eksponenata, 64.356 rasporeda niskog slota i drugih dvaju visokih, 64.356 suprotnih geometrijskih faktora te 7.936 disjunktnih prijamnih toplinskih kernela (μ=log 2, točne dyadične težine s različitim dobima i preklopom izvora). Analitička integrabilnost slijedi iz §§1–4, ne iz ovih konačnih testova.

## 6. Rezultat registru i točno ograničenje ovog napada

Tri izvorna slota, K i gornje maske razvrstavaju se bez preklapanja; za C napad odaberi C maske, za W njegove zajedničke uže zone, ne dvije alternativne isplate jedne bilance. Iz §1 i §§3–4 apsolutna suma njihovih stvarnih SVJEŽIH potpisanih unosa kroz sve disjunktne rekordne intervale je podatkovno omeđena, čak uz proizvoljan broj povrataka i preklop izvornog vremena. Plaćeni sektori mogu se sada potpuno izostaviti iz ZADATKA dokazivanja neograničene regeneracije, uz jednu konačnu konstantu na desnoj strani.

Iz nužne cijene u HELICAL_TRIAD_THERMAL_LIFETIME, za svaki kasni C-rekord:
    potpisani svježi neplaćeni ostatak ≥ m_j/4+(ν/2)∫_{I_j}M₃−o(1).
Apsolutna cijena plaćenog sektora na j-tom intervalu ide u nulu jer je ukupna suma konačna. Dakle nijedna singularna povijest se ne može održavati samo ovim plaćenim nelinearnim regeneracijama; sve tako definirane terminalne podklase UNSAT. Egzaktne inkluzije i granice vrijede za proizvoljan početni fluid, bez potrebe za novom klasifikacijom po derivacijama.

OSTAJE: usporedivi ili umjereno razmaknuti visoki kvartični izvori, te mali istosmjerni u slot s visokim N, i stvarni W ponder (uklj. suprotni u slot izvan |gΓ|≤G). Nije dokazano da su ti sektori nemoćni. Ovaj izvod ne povećava poznati M₃ budžet niti uvodi novu energiju. Sljedeći korak bi trebao biti zajednička gornja ograda tih sektora sa stvarnom vremenskom fazom, ne još jedan viši derivat. Nema novog 3DNS runa ili neovisnog vanjskog audita. Globalna regularnost OTVORENA.
