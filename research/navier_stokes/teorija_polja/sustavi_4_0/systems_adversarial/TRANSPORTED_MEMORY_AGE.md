# Stvarna povijest jezgre i okoline — starost, zakret i puni zapis izvora

Base c0d97ec38285262d7effd919acda09c8b13805d8. FIZIKA FIRST. Jedna punopravna 3DNS evolucija bez resetiranja. ¾D₃ netaknuto; GLOBAL REGULARITY OPEN.

## A. Egzaktni rezultat na R³: stara prenesena memorija ne treba prostorni razmak

Neka u bude isto glatko solenoidalno rješenje i L=D_t−νΔ. Označimo q=tr A², T=∇²(−Δ)⁻¹, f=−2 μ_E S:T(μ_C q), s maskama 0≤μ≤1. Definiramo h jednadžbom Lh=f i h(t₀)=0. Jedini izvor je stvarni potpisani kanal jezgra→okolina; nova fizika nije uvedena u jednadžbu brzine. U(t,s) je skalarni advekcijsko-difuzijski propagator duž istog u. Ako izvor podijelimo po vremenskim rekordima, h=Σ h_i sa h_i(t)=∫_{I_i∩[t₀,t]} U(t,s)f(s)ds. Na završetku intervala i h_i ne resetiramo: dalje Lh_i=0. Na R³ vrijedi

    1/2 d_t ||h_i||₂² = −ν||∇h_i||₂² (nakon završetka izvora),
    ||U(t,s)g||₂ ≤ ||g||₂, ||Tg||₂,Frob = ||g||₂.

Za posljednju jednakost simbol ima kvadrat Frobeniusove norme 1 za svaki k≠0; na torusu izostaviti sredinu. To je norma pasivne memorije, NE dodatna kinetička energija ili rezerva.

Neka I_j=[a_j,b_j] budu uzastopni intervali prvog dosega R_j→2R_j, R_j=2^j R_*, τ_j=b_j−a_j, λ_j=R_j²/ν³ i d_j=τ_j λ_j. Na kasnim rekordima pretpostavimo globalni cap Z≤2R_j na glatkom prefiksu i ranije dokazani lokalni smoothing (vidi 4b78c447 / bc6607, odjeljak o udaljenom trzaju):

    ||∇^k u||∞ ≤ C_k (R_j/ν)(R_j/ν²)^k, k=1,2,3,
    ||ω||₂ ≤ 2 sqrt(R_j), ||S||₂ ≤ sqrt(2 R_j).

Rani konačni intervali prije dostupnosti zajedničkog smoothing prozora mogu se držati kao jedan fiksni L² početni zapis. U nastavku C označava univerzalne konstante iz tih pretpostavki. Bez ikakva razmaka maski,

    ||q||₂ ≤ ||A||∞,F ||A||₂,F ≤ C λ_j sqrt(R_j),
    ||f||₂ ≤ 2||S||∞,F ||T(μ_C q)||₂,F ≤ C λ_j² sqrt(R_j),
    ∫_{I_i} ||f||₂ dt ≤ C d_i R_i^(5/2)/ν³.

Stoga za h_old = Σ_{i≤j-m₀} h_i (rođen najkasnije m₀ rekorda ranije), na cijelom I_j,

    ||h_old||₂ ≤ (C/ν³) Σ_{i≤j-m₀} d_i R_i^(5/2).            (1)

Nema pretpostavke da je ta memorija i dalje udaljena. Dopušteno je da bude transportirana natrag u samu jezgru. S K_old=χ T h_old, 0≤χ≤1, i G_old=−ωᵀK_oldω, vrijedi

    ∫|G_old| ≤ ||h_old||₂ ||ω||₄²
             ≤ C ||h_old||₂ λ_j sqrt(R_j).
    (1/R_j)∫_{I_j}(b_j−t) ∫|G_old| ≤
              C d_j² Σ_{i≤j-m₀} d_i 2^[−5(j−i)/2].          (2)

Isto za apsolutnu razliku od kontrakcije s bilo kojom početnom jediničnom osi n, uz faktor 2. Ta usporedba nije alternativna evolucija.

D_tω= Sω+νΔω, pa ||D_tω||∞≤C λ_j². Neka J=ω×D_tω i G_rot, G_amp, G_src iz c0d97ec. Na cijelom prostoru, uključujući nule bez dijeljenja,

    ∫|G_rot,old| + ∫|G_amp,old| ≤ C ||h_old||₂ λ_j² sqrt(R_j).
    (1/R_j)∫_{I_j} (b_j−t)²/2 ∫ (|G_rot,old|+|G_amp,old|)
      ≤ C d_j³ Σ_{i≤j-m₀} d_i 2^[−5(j−i)/2].               (3)

Dokaz: |G_rot|≤gap(K)|J|, |J|≤|ω||D_tω|; |G_amp|≤2||K||op|ω||D_tω|. Potpisani G_src može se ograničiti bez apsolutnog Dχ i bez deriviranja singularnog kernela: integriraj DG=G_src+G_amp+G_rot po materijalnim česticama, s težinom (b_j−t)²/2, zadržavajući početnu vrijednost τ_j² ∫G(a_j)/2. Iz (2),(3) i iste početne ograde slijedi

    |(1/R_j)∫_{I_j}(b_j−t)²/2 ∫G_src,old|
       ≤ C(d_j²+d_j³) Σ_{i≤j-m₀} d_i 2^[−5(j−i)/2].         (4)

Ovdje G_src je POTPUNO potpisan integral, ne njegova točkasta apsolutna vrijednost; χ je već u K, ne dodaje se drugi maskirani rad. Ako maska ovisi o vremenu, sve njezine derivacije su u G_src i algebarski u (4). U L² izvodu može se prvo koristiti glatka kompaktna aproksimacija, a zatim granica.

**Brzi rekordi d_i≤k.** Iz geometrijske sume slijedi (2) ≤ C k³ 2^(-5m₀/2), (3) ≤ C k⁴ 2^(-5m₀/2), (4) ≤ C(k³+k⁴)2^(-5m₀/2). Za fiksni početni zapis njegov normalizirani doprinos je sumabilan kroz sve kasne brze rekorde. Za vremenski pomični rez m₀(j)=ceil(log₂(2+j)) vrijedi sumabilnost svih tih starih kanala. Za fiksni m₀ dobiva se mala amplituda po rekordu, ne automatski sumabilnost kroz beskonačno mnogo rekorda.

To zatvara jednu mogućnost održavanja direktne memorije: ona se ne može stalno računati kao novi konstruktivni izvor reda jedan na sve sitnijim skalama. Ovo je jače od odvojene prostorne ograde u smislu da ne traži razmak. Nije dokaz globalne regularnosti: (i) brzi rekordi su uvjet, ne svi A/B režimi; opća forma s d_i ostaje; (ii) novi f(s) može uvijek ponovno nastati iz cijelog stvarnog stanja, uključujući utjecaj ranije memorije; (iii) ne postoji pokazana zabrana za posljednjih m₀ zapisa zajedno. Nije upotrijebljen log 2 ili ¾D₃.

## B. Potpisani stvarni moment zakreta

J=ω×D_tω, DJ=−ω×Hω+ω×V, V=ν[(ΔS)ω+SΔω+D_tΔω]. Za bilo koji K=χTh iz iste povijesti,

    (D_t |J|²)_K = 2J·(−ω×Kω) = |ω|² G_rot(K).

Polinomski izraz vrijedi i na nulama. Jerk rotacije može mijenjati smjer J bez rasta |J|². Tlak može u istom trenutku kočiti P i povećati |J|². To nisu dvije neovisne rezerve; radi se o drugačijim kontrakcijama iste fizike. Integrirani score razlaže se na stari/novi K, H−K, V i stvarni projekcijski ostatak.

Za distribuciju po izvorima i starosti može se rabiti jedan adjungirani observer na stvarnoj putanji. Za glatku materijalnu/ prostornu težinu izaberi Ψ(t)=T*[−2χ sym((J×ω)⊗ω)] (sve vremenske i prostorne težine ulaze jednom). Tada ∫ Ψ h = ∫ 2J·(−ω×Kω). Rješavanjem −∂_t ψ−u·∇ψ−νΔψ=Ψ, ψ(b)=0, dobiva se ∫ Ψ h = <ψ(a),h(a)>+∫ ψ f. Podjela f po dobi/zoni je egzaktna i bez ponovnog pokretanja fluida. Za jednu točku regularizirati prostornu težinu ili raditi u konačnom Galerkin prostoru. U ovom pokusu koristimo neovisni **forward** transport s dvije dobi; adjungirani observer je egzaktna analitička alternativa, nije novi izvršeni numerički test.

## C. Numerička metoda

Koristi izvorni CORE Mesh,Stage i pune RK4 podkorake iste periodičke putanje, bez povratnog djelovanja dijagnostičkih skalarnih polja na u. U t=2.32 kreće h=0, u 4.68 mijenja se samo oznaka rođenja novog izvora, ne stare memorije. h_old, h_new nosi stvarni u+ν difuziju; h_E je zaseban ne-transportirani Eulerov integral. Izvor f iz punog maskiranog q, Hessian na proširenoj FFT kvadraturi, skalarni cutoff odvojen od velocity cutoffa. U zonskom prijemu χ je ista pokretna jezgra, na središnjoj čestici χ=1. Redoslijed polja u JSON G i zone: [stara, nova, njihova suma, Eulerova alternativa, puni okolišni q (projicirani na scalar cutoff)]. Pozitivan G napaja P; nije kinetički tlačni rad. Pohranjeni su svih devet komponenti, te G_src,G_amp,G_rot i razdvajanje deformacije, viskoznosti i projekcije pri zakretu. Puni okolišni izvor i kanal memorije nisu neovisni dodatni izvori; ostatak je razlika. Odvojeni marker_torque.py računa D²ω iz stvarnog tangentnog RHS-a, puni kvadratni H bez scalar cutoffa memorije, viskoznu reakciju i eksplicitni projekcijski ostatak. U drugom numeričkom testu full_zone_history.py sve grane L(μ_E q) prenose se skupa: inicijalni zapis, jezgra prije/poslije prvog povrata, okolni tlak, kubična, viskozna, fluidna projekcija, gibanje maske, skalarna projekcijska/kvadraturna korekcija. Posljednji kanal izveden je kao točan ostatak između izračunatog ∂t b i advekcijsko-difuzijskog izvora na skalarnoj projekciji b=P_h[(1−μ)q], a izravna komutatorska procjena pohranjena je zasebno. Zatvaranje vremenskog zapisa usporediti s b iz punog polja. Ne smije se nazvati dokazom da korekcije nestaju u kontinuumu. Sve periodičke simulacije ostaju konačne, bez ekstrapolacije na R³ singularnost.

## D. Rezultati prvog povrata i ranog drugog ciklusa

Prvi povrat t=4.68. Svi zonski stupci su volumenski prosjeci; G je doprinos D_tP, pozitivan znači napajanje. Eulerova alternativa nije dodatak prenesenom zapisu.

| Mreža | dt | Cutoff h/K | stvarni preneseni stari G, zona | Euler G, zona | puni okolišni G, zona | preneseni G, oznaka | rep h |
|---|---:|---:|---:|---:|---:|---:|---:|
|12×128×12|.02|1|−.000918163|−.000900241|+.009563886|+.249861|.271691|
|12×128×12|.01|1|−.000918164|−.000900242|+.009563906|+.249861|.271690|
|12×128×12|.02|2|−.001064603|−.000887727|+.010401092|−.110691|.069801|
|12×128×12|.01|2|−.001064604|−.000887728|+.010401114|−.110691|.069801|
|18×192×18|.02|1|−.000719206|−.000845327|+.004275786|+.035922|.156405|
|18×192×18|.02|2|−.000752635|−.000871345|+.004460581|+.039101|.029070|
|24×256×24|.02|1|−.000816376|−.000917190|+.003201224|−.047117|.088330|
|24×256×24|.02|2|−.000823728|−.000911720|+.003246340|−.006163|.005533|

Najvažniji stabilni numerički trag je negativan zonski vlastiti kanal uz pozitivan puni okolišni odgovor. Na posljednjoj mreži ostatak okoline je +.004070067, zbrojen točno jednom s negativnim starim kanalom. Instantni znak na pojedinačnoj čestici NIJE stabilan; N18 ga mijenja u odnosu na Eulerov zapis, N24 ne, N12 promijeni znak pri širem scalar cutoffu.

Kumulativni potpis `∫(4.68−t)G(t)dt` iste oznake [2.32,4.68] (Simpson, bez dodatne normalizacije): N18 cutoff 2 −.0159321, N24 cutoff 1 −.0165507, N24 cutoff 2 −.0144149. Na zadnjem slučaju izvor +.00281534, amplituda −.00785021, zakret −.00938015; rezidual kvadrature 1.10e−7. Ovo je jači trag od nestabilnog instantnog znaka: sva tri prikazana kumulativna iznosa negativna, no još REFINE. U N12 cutoff 1 kumulativni znak suprotan; ne proglasiti univerzalni zakon.

Od 4.68 do 7 oba neovisna native marker replaya daju:

| Mreža | ∆(J·J) | ∫ tlak | ∫ ν | ∫ projekcija | zatvaranje |
|---|---:|---:|---:|---:|---:|
|36×384×36|28.706473|45.445975|−16.650996|−.086362|−.002143|
|42×448×42|28.664764|44.503661|−15.742368|−.094396|−.002133|

U t=6.5 42×448×42 mreža daje potpisane brzine (tlak, ν, proj) = (+39.889712,−16.069332,−.017239). U t=7 (+60.266332,−26.128006,−.099268). Tlak je u tom istom razdoblju kočio P. Ovo potvrđuje razlikovanje uzdužnog i zakretnog odgovora na istom punom polju. Pritisna rotacijska jednakost na svim uzorcima 42×448×42 zatvara se do 9.10e−13, puni score do 1.82e−12, trag Hessiana do 6.49e−13. Zatvaranje score-a uključuje eksplicitni projekcijski ostatak; nije njegova neovisna apriorna ograda.

Kasno t=8.8: N42 P=12.220453, q=−4.635526, tlak score −3694.27, ν −3176.40, proj −1903.32; N36 P=11.027747, q=+4.473156, tlak score −1550.80, ν +421.77, proj +25376.12. Time se **potvrđuje REFINE**, osobito predznak viskozne/tlačne protureakcije i amplituda u drugom ciklusu. Pozitivan P može se vratiti uz negativni q, ali kasni rezultati nisu konvergirali.

U grubo razriješenoj N12/h2 kontroli, 1/2||h_old||₂² pri prekidu izvora t=4.68 iznosi .000194414477, pri t=8.8 .0000279474261, dakle 14.375% početne vrijednosti; svi pohranjeni koraci poslije prekida imaju negativnu razliku norme. Ne proglašavati iznos vrijednošću kontinuuma: rep ukupnog h kasno 43%. Analitička kontraktivnost je zasebna i egzaktna.

Puna deveterokanalna povijest na N12: pri prvom povratu relativna razlika scalar sum−P_h((1−μ)q) 2.33e−7 (dt=.02), 1.46e−8 (dt=.01). U t=8.8 5.91e−4 i 3.72e−5; zonski potpis na dt=.01 direct −.2312149131, reconstructed −.2312150827. Svi kanali su na istoj putanji. Scalar projekcijski/kvadraturni kanal +1.1611877 nasuprot kubičnom −1.1326136 u toj grubo razriješenoj kasnoj kontroli; bez njega bi saldo bio netočan. Nije nova fizikalna sila. Neovisni ∂t/transport closure dt=.01 do 1.74e−13. Pri prvom povratu dvostruki scalar cutoff N12 daje isti jezgreni kanal kao neovisni transported_return.py i scalar state error 3.05e−7; scalar projekcijski/kvadraturni kanal u zoni pada s +.000890236 na +.0000981476, ali fluidna projekcija je i dalje vidljiva.

**FAIL kontrola:** N18/h2 dt=.02 nakon t≈8.7 postaje vremenski nestabilan; u 8.8 rep .983, scalar L² defect 152.45 na normi 82.006. Niti jedan takav terminalni potpis ne koristiti. Rani dio prije nestabilnosti može služiti kao trag (npr. u t=7 defect 1.26e−9 i rep .0197), ali nova kontrola s manjim kasnim dt nužna.
