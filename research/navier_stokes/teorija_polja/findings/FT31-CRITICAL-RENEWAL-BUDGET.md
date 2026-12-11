# FT31 — kritični budžet koncentracije vrtložnosti: analitički audit i periodički pilot
11.12.2026. | Nastavak FT29, FT30-GND11-CRITICAL (#360, zaseban istraživački PR) i GND13–19. Evidencija istraživanja, ne admission u dokazni ledger. R³ UNKNOWN.

## 1. Domena, oznake i egzaktni identitet
Neforsirani nestlačivi 3D NS na R³, ν>0, glatki lokalni H^s podatak (s>5/2), dovoljno opadanje za integracije; svi izvodi na glatkim prefiksima [0,T), ne pretpostavljaju globalnu glatkoću. E=||u||₂²/2, ω=curl u, m=|ω|, ξ=ω/m na m>0, S=sym ∇u, G=||ω||₂². Norme na R³ s Lebesgueovom mjerom. q=[ξᵀSξ−ν|∇ξ|²]_+ na m>0, q=0 drugdje. q ima jedinicu T^-1. Iz curl jednadžbe, (∂t+u·∇−νΔ)m=m(ξᵀSξ−ν|∇ξ|²) na m>0; distribucijska gornja nejednakost slijedi Kato regularizacijom. |∇ω|²=|∇m|²+m²|∇ξ|² a.e. na m>0. Egzaktno (1/2)G'+ν||∇m||₂²≤∫qm². E(t)+ν∫G=E0. Pozitivni dio q nije potpisana stopa enstrofije.

## 2. Nužna cijena udvostručenja — uvjetne ograde
M(t)=||ω||∞. Na prvom intervalu [a,b] s M(a)=L>0, M(b)=2L, M≤2L, w=(m−L)_+, q_L=q·1_{m>L}. Trunkacija daje (∂t+u·∇−νΔ)w≤2Lq_L, w(a)=0. Pozitivni evolucijski operator P_{b,s} skalarnog advekcijsko-difuzijskog problema ima L∞ kontrakciju. Duhamel: ||∫_a^b P_{b,s}q_L(s)ds||∞≥1/2. Nashova neovisna o nestlačivom driftu L³→L∞ ograda C[ν(b−s)]^-1/2 daje ∫_a^b ||q_L||₃/√(b−s) ds≥c√ν. L^{2,1}_t L³_x je dovoljan uvjet jer Lorentzov Hölder i apsolutna kontinuitet norme onemogućuju beskonačan niz prvih udvostručenja pri konačnom vremenu; ne tvrdi se nužnost toga prostora.
Za solenoidalnu referencu p iz #360, ako je J≥∫_a^b||∇(u−p)||∞ i Λ=sup||S_p||∞, tada q_L≤||∇(u−p)||∞+Λ·1_{m>L}. Chebyshev |{m>L}|≤G/L²; P kontrakcija za prvi član, Nash za drugi, vremenski Hölder s eksponentima 3 i 3/2. Uz D=ν∫_a^b G i τ=b−a slijedi
1/2 ≤ J+C Λ τ^(1/6) D^(1/3)/(ν^(5/6)L^(2/3)).
Ako J≤1/4 i Λ>0, D≥c ν^(5/2)L²/(Λ³√τ). Ako Λ=0 i J<1/2 takav interval nije moguć. Ovo je uvjetna ograda, ne univerzalni budžet: pod NS skaliranjem u_λ=λu(λx,λ²t), ν fiksna, L→λ²L, Λ→λ²Λ, τ→λ^-2τ i D→λ^-1D; cijene geometrijski koncentriranih ciklusa mogu biti sumabilne. Nije konstrukcija singularnog NS rješenja. GND13 filtrirani odziv nije automatski certifikat J za nefiltrirano polje.

## 3. Slabiji dovoljan uvjet i geometrijski razdvojeni izvor
Hölder, ||m||₃²≤C||m||₂||∇m||₂ i Young daju G'≤Cν^-1||q||₃²G. Stoga ∫_0^T||q||₃²dt<∞ daje ograničen G i standardni H¹ nastavak; to je dovoljan kritični L²_t L³_x uvjet, slabiji od prethodnog Lorentzova. Nema novosti o klasičnim kriterijima bez pregleda literature.
Fiksni K>0; linearni Biot–Savart/CZ operator S[f]=sym∇curl(−Δ)^−1 f primjenjiv i na nesolenoidalne truncirane izvore. S=S_lo+S_hi, ω_lo=ω 1_{m≤K}, ω_hi=ω 1_{m>K}. h_K=1_{m>K}[ξᵀS_hiξ−ν|∇ξ|²]_+, Θ_K=||h_K||₃²/G (0 kad G=0).
Na svim metama zadržati S_lo; ||S_lo||₃≤C K^(1/3)G^(1/3). Na slabim metama ∫_{m≤K} |S_hi|m²≤||S_hi||₂ K√G≤CKG. Na jakim metama zadržati h_K. Odbacuje se prigušenje na slabim metama, ne dvostruko odbijati viskoznost. Young/Hölder/Sobolev daju
G'≤C[K+ν^-1 K^(2/3)G^(2/3)+ν^-1 Θ_K G]G.
Uz ∫G≤E0/ν, dovoljno je ∫Θ_K G<∞. Čak je dovoljan uvjet Θ_K≤A+B log(1+G/G*) (A,B≥0, G*>0, odgovarajuće jedinice): staviti Y=log(1+G/G*), dobiva se Y'≤f(t)+g(t)Y s f,g∈L¹ iz energije. Konstante mogu ovisiti o cijelom početnom podatku; nije dokaz da takve konstante postoje.

## 4. Negativna kontrola trenutne univerzalne logaritamske ograde na R³
Neka U=(-bx/2−ay, ax−by/2,bz), a,b>0. Lokalizacija V=curl[χ(−x×U)/3] s glatkom kompaktnom χ=1 u jediničnoj jezgri daje glatko solenoidalno polje jednako U u jezgri. V_r(x)=c r^-1/2 V(x/r) ima G konstantan (odabrati c tako da je G_c∈(0,G0)), E∝r². U jezgri m=2ac r^-3/2, ξ=e_z, ∇ξ=0, q=bc r^-3/2. ||1_{m>K} q||₃≥c' r^-1/2 za mali r. Za fiksni K, ||S_lo||₃≤C K^(1/3)G0^(1/3); iz q1_hi≤h_K+|S_lo| slijedi ||h_K||₃≥c'r^-1/2−C. Dodavanjem dva disjunktna udaljena glatka solenoidalna kompaktna polja s različitim omjerima G/E koji strogo okružuju (G0−G_c)/E0, kvadrati amplituda rješavaju dvije pozitivne linearne bilance za točno E0,G0 pri dovoljno malom r. Podrške su disjunktne, bez križnih članova, jezgra ostaje ista. Dakle Θ_K(0)≳1/r. Opovrgnuta je univerzalna trenutna ograda ovisna samo o E0,G0,ν,K (ne o svim normama u0). Nije dokaz ili protuprimjer singularnosti. Pri NS skaliranju G_λ=λG, Θ_{λ²K,λ}=λΘ_K. Skaliranje samo po sebi nije protuprimjer za fiksnu E0,G0; gornja konstrukcija jest.

## 5. Kritični rep i kritična vremena — egzaktni uvjetni kriteriji
A(t)=a0+a1G(t) s nenegativnim konstantama; q_tail=q 1_{q>A}. Neka C_S bude konstanta ||f||₆≤C_S||∇f||₂ na R³. B(t)=C_S²||q_tail||_{3/2}/ν bezdimenzionalna, normu računati s fizičkom mjerom. ∫q m²≤AG+||q_tail||_{3/2}||m||₆²; slijedi
(1/2)G'+ν(1−B)||∇m||₂²≤AG.
Ako B≤1 a.e., G≤G0 exp(2a0t+2a1E0/ν). Standardni H¹ nastavak kroz T. Dopušteno je B>1: na lošim trenucima T_bad={B>1} koristiti standardnu punu enstrofijsku procjenu G'≤Cν^-3 G³ (CZ, GN i Young, ne odbacivati punu viskoznost unaprijed). Na dobrima G'≤2AG. Zato
G(t)≤G0 exp[2a0t+2a1E0/ν+Cν^-3∫_{T_bad∩[0,t]}G² ds].
Dovoljan uvjet za nastavak je ∫_{T_bad∩[0,T)}G²<∞. Na svakom lokalnom glatkom prefiksu vrijedi, ključ je uniformna granica dok t→T. Energija daje samo ∫G, ne ∫_{T_bad}G². Definicija B nije dokaz apsorpcije niti univerzalni zakon. Na T³ za m (koji nije nultog srednjeg moda iako ω jest) treba inhomogena Soboljevljeva ograda ili zaseban član srednje vrijednosti; ne koristiti R³ konstantu i prag na periodičkim podacima bez prilagodbe.

## 6. Numerička evidencija — stvarni arhiv, ponovni audit bez nove DNS
Arhiv DRNAS_FT31_kriticni_rep_pilot.zip, 6746 bytes, 5 stavki, CRC PASS, SHA256 7b211746ac1bddc672e34e8dd560ef1d11381698ae9964d22b40f88b2bddaf80. Sadrži test.py i 4 JSONL datoteke: 9 pokretanja, 45 uzoraka. T³=[−π,π]³, nenormalizirane prostorne norme (dx³), ν=.05, RK4, puni nelinearni rotacijski član s Lerayevim projektorom i 2/3 Fourier rezom. Lokalizacija curl vektorskog potencijala, r=1.1/.8/.6, N=48/64/96; normaliziran G0=10, E0=1 dopunjen konstantnim nultim modom (Galilejev pomak, NIJE lokalni dinamički energetski rezervoar R³). Maska m>1e−8; q i orijentacija na mreži, nije intervalna kontrola. Prag A=.02G. Mjerena crit=||q 1_{q>A}||_{3/2}, ne B; theta_q=||q||₃²/G, ne Θ_K razdvojenih izvora. Horizont .003r²/ν; promjena r mijenja i horizont. N48 tri, N64 četiri (uključujući dt/2), N96 dva pokretanja.
| N | r | max q(0) | crit(0) | dt |
|---:|---:|---:|---:|---:|
|48|1.1|.35901626|.22668616|.00605|
|48|.8|.58060663|.18683707|.0048|
|48|.6|.87180129|.23504122|.0054|
|64|1.1|.31140938|.27921502|.00605|
|64|.8|.58661580|.19725156|.0048|
|64|.6|.88181061|.13985426|.0054|
|64|.6|.88181061|.13985426|.0027|
|96|.8|.50113237|.24792260|.0032|
|96|.6|.79462963|.20026495|.0027|
Ponovni audit 45/45 uzoraka: početne E/G pogreške ≤3.34e−16/1.78e−15; energija monotono pada na svim spremljenim vremenskim točkama; max spremljeni div 1.028e−18 (normalizirani Fourier koeficijenti, ne L∞ divergencije); max crit .29217870. Upareni N64 r=.6 dt/2 max apsolutna razlika crit 4.6850106e−7. Početne prostorne relativne razlike N64→96 (nazivnik N64) 25.69% i 43.20%; prostorna konvergencija NIJE zatvorena, N48 pokazuje i nemonotonost crit pri manjem r. Pri N64 max q raste, crit pada; pri N96 dva r slijede isti trend, ne univerzalnost. N96 i N64 mijenjaju i dt osim uparene vremenske kontrole; nema punih checkpointa niti dovoljno gustih vremenskih uzoraka za trajanje loših vremena. Iz prethodnog razgovora spomenutih šest drugih simulacija i Θ brojke nisu dostupne u ovom arhivu, stoga nisu prihvaćene kao verificirani rezultati. Ovdje nije izvedena nova DNS ni native Core provjera. Neperiodički numerički certifikat NOT_RUN; neovisna analitička recenzija PENDING.

## 7. Nastavak FT31
Prioritet: numerički odvojiti q, h_K, crit, B za odgovarajuću periodičku Soboljevljevu konstantu; zabilježiti potpisane izvore i G² integrale na vremenskim prozorima s B>1, koristiti neovisne promjene dt, N i domena, oštru intervalnu kontrolu praga i puni rezidual. Za R³ dokaz treba apriorna kontrola loših vremena ili drugi kritični budžet, ne extrapolacija ovih kratkih pilot pokusa. Povezati s #153, #360 i GND16–19 bez dupliciranja njihovih poslova. Glavni PDF 2.8 i runtime netaknuti; nema novih solver/admission/raspored izmjena. R³ UNKNOWN.
