# FIZIKA FIRST — CORE + GENESIS + NEMESIS: intenzitet, kutni povrat, A/B/C

Direktiva 2.1.2027, prethodni main eaf0568e27df0d3969c41746450964fbf6a4d381 i novi CORE 0.44 dfbe33079b2584fa73be7c14080aad82d0fcfdd0. Puna neforsirana 3DNS, sve osi, puni Hessian, viskoznost, deformacija, vremenski trzaj, bez resetiranja. **¾D₃ netaknuto; GLOBAL REGULARITY OPEN.** Dokazi na glatkim ℝ³ prefiksima, numerički rezultati periodički konačni Galerkin.

## 1. CORE — točan materijalni račun i degeneracije

Za fiksne materijalne oznake/volumen, w=ω(X(t),t), a=D_t w=Sw+νΔw, b=D_t²w:

    G=⟨wwᵀ⟩/2, B=G′=sym⟨waᵀ⟩,
    G″=⟨aaᵀ⟩+sym⟨wbᵀ⟩,
    b=−H_p w+ν[(ΔS)w+SΔw+D_tΔw],
    D_tΔw=Δa−(Δu)·∇w−2Σ_i ∂_iu_k ∂_ik w.

Puni Galerkinov ostatak u numerici ostaje eksplicitno. U continuum D_tS=−S²−Ω²−H+νΔS i Ω²w=0; otuda poništenje S²w u b. Tlak ima nulti curl i ne ulazi kao zasebni izvor u D_tω, ali djeluje kroz Hessian u b.

Za ρ=|w|>0, m=ρ²/2, n=w/ρ, α=n·a/ρ:

    m′=w·a, m″=|a|²+w·b,
    n′=Π_n a/ρ, n″=Π_n b/ρ−2α n′−|n′|²n,
    B=I+O,
    I=⟨m′nnᵀ⟩, O=⟨m(n′nᵀ+nn′ᵀ)⟩, tr O=0,
    B′=⟨m″nnᵀ+2m′(n′nᵀ+nn′ᵀ)+m(n″nᵀ+nn″ᵀ+2n′n′ᵀ)⟩.

Na w=0 ne dijelimo nulom; lokalni g=wwᵀ/2 ima g=g′=0 i g″=aaᵀ. Izravni polinomski mlaz valjan. Viskozna geometrija: (D_t−νΔ)g=Sg+gS−νΣ_l∂_lw∂_lwᵀ. Na materijalnoj zoni integracija Δg daje potpisani rubni tok ν∫∂Ω∂_normal g. Σ∂w∂wᵀ ima intenzitetske, kutne i križne članove; kombinirani je pozitivan semidefinitan, trag križnih je nula. Ne računati ih kao tri neovisna gubitka. m′=2m nᵀSn+νΔm−ν(|∇ρ|²+ρ²|∇n|²); n′=Π_n Sn+ν(Δn+|∇n|²n+2∇logρ·∇n).

Za obične jednostavne eig G, g_i′=q_iᵀBq_i, g_i″=q_iᵀB′q_i+2Σ_{j≠i}|q_jᵀBq_i|²/(g_i−g_j). U odvojenom spektralnom bloku unutarnji članovi u zbroju g″ ponište se po parovima; koristimo cijeli blok, ne dijelimo nulom pri koliziji. Pri višestrukosti iznosi prve derivacije iz spektra kompresije B na svojstveni blok. Trag B′ svi smjerovi zajedno.

Ako sve tri fiksne komponente padaju, B_kk<0, tr B<0. Ako dvije manje g′>0, nužno g₃′<−(g₁′+g₂′). To NIJE isto što i B≼0. Za B≼0 provjeravamo svaki kosi smjer: 3 dijagonale≤0, 3 minora reda 2≥0, det B≤0. Ako je G singularan, q∈ker G ⇒ qᵀBq=0, ali Bq može biti nenula; relativni Rayleigh supremum može biti beskonačan zbog sprege. Ne koristiti pseudoinverz i ne zanemariti ker/range. Za normalizirani C=G/trG, tr C′=0: svi normalizirani smjerovi ne mogu strogo padati istodobno.

### Egzaktan ℝ³ protivnik: čak svaki pojedini intenzitet može padati

Četiri jednako težinske oznake, v₁=(1,−1,0), v₂=(1,1,−2), v₃=(1,1,1), međusobno ortogonalni. w_{1±}=±v₁+2v₃, w_{2±}=±v₂+3v₃; a_{1±}=±v₁−(5/6)v₃, a_{2±}=±(1/3)v₂−(5/9)v₃. Izravna racionalna aritmetika exact_intensity_angle.py: svako m′=−3, G eig=(1/2,3/2,39/4), B=I₃−2 11ᵀ, B_kk=−1, principal g′=(+1,+1,−5). Intenzitetske glavne stope (−3/14,−3/11,−387/154); kutne (+17/14,+14/11,−383/154). Svi pojedinačni intenziteti padaju, kutni dio sam obnavlja manje osi.

To je stvarno ostvarivo na početku pune ℝ³ NS za svaki ν>0. Uzmimo centre x_i=(i,i,i), cikličku polinomsku brzinu u=(U(z),V(x),W(y)), ω=(F(y),G_s(z),H_s(x)) s F=W′,G_s=U′,H_s=V′. Na centru Sw=(w₂w₃,w₁w₃,w₁w₂); scalar Hermite polinomima zadamo sve vrijednosti i druge derivacije (a−Sw)/ν, prve npr. nula. Racionalni pokus ν=1 ima rank 12, stupanj ≤11 i točne mlazove. Lokalizacija u0=curl(χ A) kompaktnom glatkom χ koja je 1 oko centara čuva jet, solenoidalnost i konačnu energiju. Glatka lokalna NS egzistencija; stvarni tlak određen eliptički. Strogi predznaci traju u malom intervalu i preživljavaju zamjenu diskretnih oznaka malim materijalnim kuglama. Bez Stokes aproksimacije. Obratni a_{1±}=∓v₁+v₃/6,a_{2±}=∓v₂/3+v₃/9 daje m′=−1 i principal (−1,−1,+1), B_kk=−1/3. Ista Hermite provjera.

CORE nužna kutna cijena, ako svako m′≤0, I≼0:

    Σ_i (g_i′)_+ ≤ tr(O_+) = ||O||_*/2 ≤ ⟨m|D_t n|⟩.

Uz opći m′, dodatak je ⟨(m′)_+⟩. Za normalizirani shape μ_i=g_i/M, M=trG, p-težine m/M i h=m′/m, θ=M′/M:

    Σ(μ_i′)_+ ≤ ½E_p|h−θ|+E_p|n′|.

Prva je apsolutna, druga relativna. Temporalna kutna akcija nije ista kao prostorna viskozna cijena ρ²|∇n|²; ne udvostručivati. Proizvoljan konačni niz izmjeničnih sign događaja može se ostvariti polinomskom heat interpolacijom (prethodna konstrukcija 08b274e, niskom amplitudom punog NS) i ne nameće nesumabilan trošak globalne energije. Jedna beskonačna povijest nije konstruirana.

## 2. GENESIS — pravi prijenos između A/B/C i zajednička cijena rearanžiranja

Za smooth materijalnu particiju μ_i≥0, Σμ_i=1, D_tμ_i=0, fiksne početne oznake uključuju ostatak. Neka F_ij=μ_j∇μ_i−μ_i∇μ_j, antisimetrično, Σ_jF_ij=∇μ_i. S k=|u|²/2, z=|ω|²/2, g=ωωᵀ/2:

    K_i′=Σ_j∫(pu−ν∇k)·F_ij−ν∫μ_i|∇u|²
    G_i′=∫μ_i sym(ω⊗Sω)−ν∫μ_iΣ_l ∂_lω⊗∂_lω
          −νΣ_j∫∇g·F_ij.

Unutarnji tokovi antisimetrično poništavaju. Za sharp materijalne face daju stvarne potpisane granične tokove. A unutarnja kocka, B ljuska, C vani: smooth difeomorfizam čuva topološku odvojenost; A i C nemaju zajedničku face, C→A direktni materijalni tok nula (ne znači da je nelokalni tlak nula). Viskozni prijenosi A/B i B/C te tlak kroz materijalnu granicu različiti su od izvora Hessiana koji djeluje globalno. Oznaka C izabrana kasnije mora se pratiti unatrag i zatim zamrznuti; inače se pojavljuje derivacija maske.

### Zajednička cijena udjela, intenziteta i kutne promjene

Na materijalnim oznakama Ψ=ω(X,t)/√(2Z), g_a=D_tω−(Z′/2Z)ω; p_i=Z_i/Z, Ψ_i=√μ_i Ψ/√p_i. Egzaktan Hilbertov ortogonalni račun (Z>0):

    L=||∂tΨ||²=||D_tω||²/(2Z)−(Z′/2Z)²
     =Σ_i[(p_i′)²/(4p_i)+p_i||∂tΨ_i||²].
    ||∂tΨ_i||²=∫ μ_i|ω|²/(2Z_i)[(α−α_i)²+|D_t n|²], α_i=Z_i′/(2Z_i).

Nule rješavati pomoću nenormiranih Hilbertovih vektora i odgovarajuće direktne kvadratne mase. Cijena je kinematička, ne dodatna ν disipacija. Ako se p_A−p_B≥η promijeni u p_B−p_A≥η tijekom T, ||√p(b)−√p(a)||₂≥η (jer 2η≤||Δp||₁≤2||Δ√p||₂). Zato ∫L≥η²/T. Beskonačno mnogo disjunktnih dovoljno odvojenih handoffa u konačnom vremenu zahtijeva ∫L=∞; energija sama ne kontrolira L.

Q_i=G_i/Z_i, tr Q_i=1, ||Q_i′||_F≤2||∂tΨ_i||, pa ∫p_i||∂tΨ_i||²≥||Q_i(b)−Q_i(a)||_F²/(4∫p_i^−1 dt). Gap-free. Ako p_i→0, lokalna promjena orijentacije može biti globalno jeftina. Račun udjela i shape su ortogonalni, ne dvostruko obračunati.

Izravni fizički zakon:

    L′=⟨g_a,b⟩/Z−4α_global L,      (Z²L)′=Z⟨g_a,b⟩.
    Tlačna akcija source j→receiver i = −Z∫μ_i g_a·H_jω.

Zbrajanje i,j vraća puni Hessian jednom, viskoznost i svi križni komutatori ostaju. Ako handoff s marginom η na kompletnom I_j pri Z≥M_j, |I_j|=T_j, onda negdje Z² L≥η²M_j²/T_j²; za T_j≲ν³/M_j² vrh≥c M_j⁶/ν⁶. Potrebna je nova potpisana gornja ograda te akcije; nije već dokazana. Polinomskom Stokes interpolacijom (i malom amplitudom punog NS) moguće je ostvariti proizvoljno mnogo konačnih preuzimanja udjela uz globalno opadanje E, tlak i nonlinear band feed proizvoljno mali. To ne ostvaruje globalne rastuće rekorde, ni jedan beskonačan niz.

### Uzajamna kronološka tlačna reakcija

q=tr A²=|S|²−|ω|²/2, H=Tq, T=∇²(−Δ)^−1. L_op=D_t−νΔ. q_i=μ_i q.

    L_op q_i=f_i−2 μ_i S:T Σ_j q_j,
    f_i=μ_i[−2tr S³−3P/2−2ν|∇S|²+ν|∇ω|²]−νqΔμ_i−2ν∇μ_i·∇q.

Ako je maska vremenski ponovno odabrana dodaj qD_tμ_i. Neka V(t,s) pasivni advective heat propagator stvarnog punog u. K_ij(t,s)g=−2V(t,s)[μ_i(s) S(s):Tg]. Volterra q=q_old+q_fresh+Kq, pa q=Σ_{k≥0}K^k(q_old+q_fresh) na svakom smooth finite prefixu. Uz 2√N||S||∞ instant op norm, factorial tail ≤ exp(M) M^{k+1}/(k+1)! puta norma source/prehistory, M=2√N∫||S||∞. Svaki kronološki put B→A, C→A, C→B, A→B→C→A ima potpisani operator; nema reciprocity sign. Izolirani path term ne mora ostati podržan u μ_i, maska označava mjesto primjene izvora; svi terms skupa vraćaju q_i. To nije eliminacija pojedine sile. U B′ pressure receiver uvrstiti seriju **umjesto** H, nikad još jednom zbrojiti puni tlak.

Isto se može raditi na zajedničkom zone-band indeksu q_{i,bc}=μ_i tr(A_b A_c), A_b=P_b∇u; L_op A_b=−P_b(A²+H)+[u·∇,P_b]A. Tlačni kernel iz source J je −μ_i tr[P_b(Tq_J) A_c + A_bP_c(Tq_J)]. Svi ostali članovi (maska, difuzijski cross, komutatori) ostaju stvarni source. Zamrznuti pojas po rekordu, prijelaz obračunati posebno.

**Miller lokalizacija:** −4det S_m=P_m(x)−4det A_m. Piola daje −4∫μ_i det A_m=(4/3)∫∇μ_i·(cof A_m)^T u_m. Nadalje |∇S_m|²−½|∇ω_m|²=div Σ_l[(∂_l A_m)∂_l u_m], tako je lokalni Millerov neto rad
    ∫μ_i[P_m(x)−ν(1−δ)|∇ω_m|²]
    +∫∇μ_i·[(4/3)(cof A_m)^T u_m+2ν(1−δ)Σ_l(∂_l A_m)∂_l u_m].
Oba rubna člana nestaju u ukupnom zbroju, mogu se antisimetrično raspodijeliti F_ij. Ne poistovjetiti lokalnu determinantnu proizvodnju sa stvarnim stretchom niti s pravom derivacijom lokalnog pojasa (dotok/komutator nedostaju). Isti globalni log2 nužni uvjet, bez dvostrukog korištenja.

## 3. NEMESIS — svih šest punih putanja 96³, 128³, 160³ K5

Detaljne tablice i kod u NEMESIS_K5_REFINEMENT.md. Isto opt09 ν=1e−4, dvostruka preciznost native C++ FFTW RK4, dt=.0025 i .00125, dealiased Cart cutoff (N−1)//3, 7168 originalnih stratificiranih A/B/C oznaka, nezavisna order8/10 integracija istih oznaka i neovisni Sobol replicate na svim N. Sve fizičke putanje iz početka do .475. Puni pritisak i jet na >4K, uz pad6 kontrolu. Važan bug ispravljen u pomoćnoj Python maski (fftfreq*N na rubu pri N160 nije egzaktni cijeli broj, ispraviti np.rint prije maske; izvorni CORE Mesh i C++ uvijek cijeli indeksi). Svi pogrešni audit redovi izbačeni, raw native field valid.

Najrobusniji događaj 0.475: 160³ dt/2 g′=(+3.600736,+4.545996,−244.601231), B_kk=(−37.859667,−130.022757,−68.572076). N160 primary +3.600724,+4.545965,−244.600833. Neovisni label replicate +3.4141,+2.7711, order10 +3.60118,+4.54907. N128 +.750001,+1.624415; N96 +3.968267,+8.568725. Na .4 iznosi nisu prostorno stabilni: ispravljeni N160 oba mala g′ negativna (−.170553,−.495558); N96 oba pozitivna; N128 jedna pozitivna. Na .45 fiksni original label oba pozitivna na sve N i obje interpolacije; N160 neovisni label sample drugi vrlo malo negativan (−.07581) → sampling REFINE. Dakle ne tvrditi monotoni ili univerzalni povrat.

**Konačni interval .425→.475:** svih devet grid×label kontrola dalo obje Δmale eig pozitivne i sve tri Δfixed diag negativne. N160 original: Δeig=+.09631865,+.07756297,−13.90889494; Δfixed diag=−2.40771269,−7.20172246,−4.12557816. Neovisni Sobol +.10725124,+.05440336, order10 +.09632281,+.07756537; half iste predznake i iznose unutar 3e−6. Global ΔZ=+2.6630035788; Δ po bandovima [0,5),[5,8),[8,15),[15,+) =−.379102,+.552606,+1.176251,+1.313249. Zonske procjene: A−.02835042, B+2.65214048, C+.06477926; zbroj2.68856932, ostatak +.02556574. Neovisni sample isti zonski predznaci ali mnogo veći ostatak .67139. G particija algebra egzaktna na istim oznakama, numerička kvadratura volumena REFINE. Prostorni D rep na .475 N96=.21234,N128=.13922,N160=.09577; rani datumi bolji. Zaključak znakova je reprodukcijski, ne rigorozna pogreška kontinuuma. Svih 21 parova dt/2–dt kroz 3 mreže: max mali eig slope razlika 4.14602e−5, fixed diag 2.11807e−4, global Z 5.41434e−7. Vremenska kontrola PASS.

Puni pressure ordinary eig-axis B′ kanali na N160 .475: (−24.435861,−18.646601,+768.227325). ν (−1.690198,−1.829719,−3.295344), αα (+530.916694,+461.693133,+1993.125687), projekcija (−109.184458,−478.666774,−3615.152488). Rotacija vlastitog okvira (−15.993561,+11.874374,+4.119187); zbroj 0. Htrace sampled-source closure 1.71e−13. N160 dt/2 tlak (−24.435985,−18.646718,+768.227155). Ovaj je **trzaj** ne izravna prva proizvodnja; oba mala pressure/ν doprinosa su negativna, veliki pozitivan Hessianov neto trace nije „hrana za sve osi”. Projekcija β RMS ~9755 vs full β~9748 → veliki ostatak, bez univerzalnog fizičkog zaključka o amplitudi r′.

## 4. Numerička razdioba intenziteta i smjera, ista NEMESIS polja

Postprocess spremljenih jetova bez dodavanja nove dinamike. N128 .45 I glavne projekcije (−.80383,−1.48908,−260.78553), kutne O (+1.75588,+4.66317,−6.41906), zbroj (+.95206,+3.17409,−267.20458). N160 .45 ispravljeni I (−.76831,−1.02458,−268.87107), O(+4.16422,+1.49580,−5.66002). Udjel čestica opadajućeg m ~74.6% u A (nije svaka). **Obje male pozitivne glavne derivacije proizvedene su kutnim dijelom unatoč negativnoj neto intenzitetskoj projekciji.** N160 .4 i intenzitet i kut daju oba mala neto negativna. N96/N128 .4 prostorna osjetljivost. Egzaktni primjer §1 pokazuje da čak nije nužno da ijedna čestica jača.

Na N160 .45 globalne materijalne udjele (stratificirane oznake) p_A=.01071,p_B=.91354,p_C=.07575; Hellinger L razlomci: share≈.20318, intensity variance≈22.97651, angle square≈40.93226. Weighted angle po A≈.0382, B≈40.5073, C≈.3868. Premda je lokalna reorijentacija A zanimljiva, glavni globalni dio ovog računa je B. Algebra zatvorena ~3e−14. Potpisane Hessianove akcije u derivaciji Z²L i projection remainder su pohranjene, ne interpretirati ogromni projection kao fizičku cijenu.

## 5. Materijalne granice A–B–C: neovisni prvi surface test

N48 isti K5 ν=1e−4, RK4 dt=.0025 iz početka s istih 7168 oznaka. Sharp A cube ±.4 i B vani do ±1.2, C ostatak; 10×10 i 16×16 Gauss face node po licu, pratimo orijentirane površinske elemente D_t N=−(∇u)^T N. Pressure p pun iz q na padded >4K. Integrali tlaka −p u·N, kinetičke difuzije ν∇k·N i enstrofijske ν∇z·N normalizirani volumenom kutije, predznak pozitivan u unutrašnju zonu. Nije isti račun kao Hessianov izvor.

16-point: B→A tlačni rad .25 −.061219, .475 −.019286: A daje B kroz taj interval. C→B .25 +.055028, .375 +.001380, .4 −.008521, .475 −.048314; dakle stvarni preokret površinskog rada, 10-point potvrđuje znak. B→A enstrofijski viskozni tok .25−.0012432, .45−.0002911, .475+0.0000709 (10-point +.0000803). C→B visc Z tijekom intervala negativan. Materijalna C nije izravno susjedna A (nema zajedničke face). Ovi znakovi su **numerički**; kasni iznos outer pressure ovisi o face quadrature, volume-vs-boundary rezidui veliki zbog neproračunatog projection/volume ostatka, REFINE. Sačuvani svi rezidui, gauge i površinske kontrole. Nije tvrdnja egzaktno zatvorenog kontinuumskog toka.

## 6. Nelokalna tlačna mreža na novom CORE 0.44 istom polju

Iz **svježeg** jojo-miller CLI K5-80 native runa, učitani SHA256 potvrđeni full states .325,.4,.45,.475 s transportiranom f oznakom. CORE smooth masks iz pressure.zones, C/N/O preimenovano u A/B/C; ovo **nije** sharp razdioba §5 ili Sobol razdioba §3, pa iznosi nisu izravno usporedivi. Izvor q_i=μ_i q, H_i=Tq_i, signed receiver −sym⟨μ_r ω⊗H_iω⟩, izravni izvor deformacije i rotacije odvojeni. Zatim trenutni jedan pressure-hop q′_{i←j}=−2μ_i S:H_j, odgovor −sym⟨μ_r ω⊗T(q′_{i←j})ω⟩, svih 27 ordered j→i→r. Ovo je trenutna potpisana komponenta derivacije izvora, ne puna kronološka Volterra memorija niti dodatna energija. Sum j,i vraća T(−2S:H).

T=.325, padded108: direktni B→A +5.87975, C→A +13.17585, C→B −42.72506. Jedan-hop A→B→A +7.82845, C→B→A +100.72291, B→C→A −20.88223, A→C→B −36.06825. Padded135 potvrda: +5.88111,+13.17400,−42.72847, te +7.83322,+100.75192,−20.85559,−36.06367. Na .4 B→A +2.67549, C→A +8.83009,C→B −69.17693; C→B→A +44.51332. Direct tensor zbroj oko 10⁻¹², pressure-hop zbroj oko 10⁻¹¹. Nužno odvojiti ovaj Hessianov odgovor na P′ od kinetic pressure work na materijalnoj granici. Ne računati povrat dvaput.

## 7. CORE 0.44 CLI i sljedeći smjer

Pinned dfbe33079b2584fa73be7c14080aad82d0fcfdd0. Neovisni miller_audit.py na postojećoj arhivi 0.44.0 **PASS 293** tenzorska čvora, relative_residual 5.373445e−10, fizički self checks 8.44e−15 do 2.98e−14. test_miller.py **8/8 PASS**. Svježa CLI naredba python3 drnas.py --ns-research jojo-miller --seconds 3600 --out pokusi pokrenuta na praznom izlazu; generirani novi phase opozicijski i K5-80 full states, ostalo se računa. Ne tvrditi svježi kompletan audit dok runner rezultat nije completed. Postavljen follow-up za ovu vožnju.

**Sljedeća globalna karika:** zajednički signed odziv (Z²L)′ kroz iste Ω_j rekorde, s materijalnim i Millerovim istodobnim gateovima. Razdvojiti lokalno preslagivanje (čak sve čestice mogu slabiti i poprečne osi rasti) od trajno jačeg globalnog rekorda. GENESIS tlak-source paths i stvarni interface tokovi su različiti, ne kumulirati kao istu energiju. Ako se uz rastuće Z može pokazati neovisna gornja ograda potpisane akcije ispod nužnog handoff praga, tek tada bi se zatvorio dio klase. Ovaj rezultat to još ne daje.

¾D₃ strogo netaknuto. GLOBAL REGULARITY OPEN.

### Završna 160³ dt/2 intenzitetska provjera na .475

Istih 1024 jezgrenih oznaka (cjelokupna stratificirana particija 7168), direktni sačuvani NEMESIS half-jet. Na glavnim osima I=(−.485697,−.842606,−235.12620), O=(+4.086433,+5.388602,−9.475035); zbroj (+3.600736,+4.545996,−244.601231). Svi I negativni, oba mala O pozitivna, 69.63% oznaka pojedinačno slabi. Na N128half oba mala I−.87322,−2.06217, O+1.62320,+3.68658; N96half I−1.69878,−2.17788, O+5.66704,+10.74660. Dakle konkretna polarizacija kroz intenzitet i kut reproduktivna na sve tri temporalno profinjene mreže, magnitude REFINE.

Ponderirani zone shares 160half .475: .009105,.919264,.071632. L_share=.205901, L_intensity=22.770256, L_angle=46.068416 (zbroj closure 1.43e−14). To je dvostruko veći normalizirani kutni dio od intenzitetske varijance i znatno veći od samog preuzimanja udjela. Signed (Z²L)′ pressure po materijalnim receiverima A −104.941, B +226090.403, C +2374.832; visc i Galerkin residual u istom računu. Ne interpretirati veliki signed broj kao potrošenu energiju; projection REFINE. To su potpisi cijelog zajedničkog kvadrata s istim izvornim oznakama.

### Neovisni CORE pressure network temporalna kontrola

N80 dt/2 native iz novog CLI .325,.4,.45: B→A, C→A, C→B i svih 27 instant jedan-hop matrica praktički jednaki osnovnoj putanji. Primjer .325 B→A +5.879747303, C→A +13.175849213, C→B −42.725055124, C→B→A +100.722908164, B→C→A −20.882232405. Pad135 je neovisna prostorna kvadratura source maske, ne prostorno profinjenje velocity cutoffa. Pozni N80 velocity tail još REFINE. .475 half pressure network nije bio dostupan kad smo pokrenuli audit, zato zapisi imaju tri half čvora; ovo nije NEMESIS-ov N80 grid i nisu iste materijalne zone.

**Reprodukcija i arhive:** NEMESIS_K5_REFINEMENT.md i nemesis_refine_summary.tar.gz (SHA256 589d0bc87d634f8cfe397780950155d332214451707da9e01fa84bb1edb22b22) sadrže sve validne native signed JSON i kod, bez velikih binarnih checkpointa. Svi 21 parovi dt/2 provjereni. Root exact/replay dijagnostika, sve root JSON matrice, pressure network i archive CORE audit dolaze zasebno. Orientation i surface skripte koriste prethodni miller.py, tube.py, joint.py i opt09. Pressure network koristi pinned CORE 0.44 repozitorij iz varijable DRNAS_CORE_REPO te stvarni handover-format fields/run.json i SHA256. Ne reproducirati gore navedene iznose iz pogrešne floating maske. 

Kompletan reproducible ZIP DRNAS_troosna_regeneracija_160.zip, SHA256 5549cce13df0d9ad5545b089d2cf21e4af0b0327e96242be8494c9ab2827729b. U repozitoriju je razdijeljen na dijelove zbog prijenosa; cat DRNAS_troosna_regeneracija_160.zip.part* > DRNAS_troosna_regeneracija_160.zip vraća original. ZIP sadrži 3 podmape: nemesis_refine (svi validni NEMESIS redovi i kod), miller_followup (ovisnosti i root replay), regen_research (izvodi, pressure network, postprocess, figure, provjere). Velike native raw snapshots dostupne reproduciranjem priloženog C++ izvora, a ne duplicirane u malom ZIP-u.
