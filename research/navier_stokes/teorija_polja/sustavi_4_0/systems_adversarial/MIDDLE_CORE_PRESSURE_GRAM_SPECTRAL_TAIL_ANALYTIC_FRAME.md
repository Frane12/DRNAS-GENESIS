# CORE: male Gramove svojstvene vrijednosti, spektar.pdf, analitički frame i p3 sonde

31.12.2026. Neovisna provjera dostavljenog PDF-a spektar.pdf (5 stranica), nastavak zajedničkog pressure/jojo/jerk Grama. Puna 3DNS, jedan tlak. ¾D₃ netaknuto. GLOBAL REGULARITY za proizvoljne podatke OPEN.

## 1. Auditu podvrgnute tvrdnje

Na fiksnom regularnom [0,T], u∈C H^s,s>5/2, R³ ili T³, stvarni pasivni U(T,t), a=Ku, b=∇p. Sonde A_i su fiksne linearne kombinacije QK*∇Ψ(a), Q∇Ψ(u), Ψ realni polinomi bez linearnih članova. Definiramo F kao u PDF-u, c0=1519ν²/150, S_t x=√(F/ν) Σx_i A_i, B=−√(ν/F)b, g=S* S,j=S*B. Ako je F=0, b=0 i B=0. F≥c0‖∇u‖² zbog L4 contractivity K; ‖b‖₂≤‖u‖∞‖∇u‖₂. Zato
\[
M_B^2=\sup_t\|B\|_2^2\le \frac{150}{1519\nu}\sup_{0≤t≤T}\|u\|_\infty^2 .
\]
Nema simultanog normiranja stupaca. Λ=sup‖g‖op, Λ=0 trivijalno.

**CORE PASS** na tvrdnji
\[
 P(x)=\int_0^T\sum_{0<\lambda_i\le x\Lambda}|j_i|^2/\lambda_i\,dt
 \le C_T/\log(1/x),\quad 0<x<1.
\tag{S1}
\]
Obuhvat: 49 polinomskih sondi PDF-a, ne automatski dvije sonde |v|v. C_T path/terminal dependent.

## 2. Analitička provjera PDF-a, svi krajevi

U kompleksnom H² s bilinearnim (ne seskvilinearnim) množenjem, holomorfni Picard u disku D_R={|z−R|<R}: |z|²<2R Re z. H² algebra, heat-div bound C(ν Re z)^−1/2, integrated bilinear Lipschitz ≤C√(R/ν) sup H². Kontrakcija za dovoljno mali R. Real uniqueness povezuje s danom stvarnom u. Ovo daje tangentni disk na t=0 te holomorfnost oko svakog pozitivnog regularnog vremena u (0,T], ne nužno preko početka. Primarni klasični kontekst: [Temam, Analyticity in Time](https://epubs.siam.org/doi/abs/10.1137/1.9781611970050.ch7).

Pasivna forward jednadžba i transponirana backward s obrnutim predznakom advekcije i istim heat faktorom imaju linearni contraction factor C M |d|/√(ν Re d), gdje d=w−z. Za w=2R pri t≈0, d∈D_R; za w=T i t≈T, d∈D_R u ranije konstruiranoj holomorfnoj okolini u. U unutrašnjosti kratka dionica do fiksnog kasnijeg realnog w. Holomorfnost u H² na tim diskovima za fiksni ulaz, a po uniformnoj ograničenosti i holomorfni ulaz. K* ovdje je holomorfna ekstenzija realnog transpose, ne kompleks-konjugirani adjoint kao funkcija kompleksnog t. Bilinearni sparivanja za F i A_i daju holomorfni g=(F/ν)〈Ai,Aj〉 bez izbora kompleksnog √F. **Također kraj T za K(T,t) potreban je samo s lijevog tangentnog diska; NE pretpostavlja se backward heat za t>T.**

Slab log-lemma PDF-a verificirana. Za |f|≤1 na disku, f(0)≠0, H=log(1/|f(0)|), izdvoji konačne Blaschke faktore nakon f(ρz), ρ<1 bez nula na rubu. Jensen identitet daje h(0)+Σ−log|a|=H. Harnack h(r)≤2h(0)/(1−r). Za s=1−r,d=1−|a| Blaschke log ≤log((s+d)/|s−d|). Udaljeni d≤s/2 ili d≥2s daju ≤4d/s; bliski d/2<s<2d imaju integral ≤6d (integral log singularnosti izračunljiv). Dakle udaljeni dio ima threshold L/2 measure ≤8H/L, bliski ≤12H/L. PDF 32H/L konzervativno valjan (čak 20H/L uz isti rastav). Pusti ρ↑1 po monotonom skupu realnih radijusa (polumjeri gdje je f mali, ne monotona vrijednost f); vrijedi i suprotni radijus.

r je generički maksimalni rang, D(t)=sum glavnih minora reda r od g/Λ, realno D≥0. Na rangu r D=∏_{λ>0}λ/Λ, faktori ≤1; pri padu ranga D=0. D nije identički nula i na (0,T) analitička funkcija ima izolirane nule. Ako bilo koja pozitivna λ≤xΛ, onda D≤x. Konačan pokrov dijametrima lokalnih diskova (krajevi tangentni), središta c_k izaberi D(c_k)≠0, M_k=max(1,supdisk |D|); slijedi
\[
|\{D\le x\}|\le\frac{64\sum_k R_k\log(M_k/|D(c_k)|)}{\log(1/x)}.
\]
R_k radijus, dvije poludionice. Pozitivne singularne orijentacije S v_i/√λ_i su ortonormalne, Σ|j_i|²/λ_i≤‖B‖². To izravno dokazuje S1. Nema pretpostavke stalnog ranga ili malog j. C_T dolazi iz stvarnih minora, ne iz proizvoljno namještenog praga.

## 3. Regularizacija i vremenska kvadratura: CORE PASS

I_loc=∫j^T g† j, D_e=I_loc−∫j^T(g+eI)^−1j. j⊥ker g iz j=S*B. Spektralni faktor gubitka e/(λ+e). Prag **x=√(e/Λ)** (zagrade bitne) daje
\[
0\le D_e\le P(x)+x I_{\mathrm{loc}}\le 2C_T/\log(\Lambda/e)+\sqrt{e/\Lambda}\,I_{\mathrm{loc}}.
\tag{S2}
\]
SVD action formula ne dijeli numerički malenom λ: action = |〈left singular vector,B〉|². To je pravi postupak. Za α_e=(g+eI)^−1j, ‖α_e‖≤M_B/(2√e) jer max_{λ≥0}√λ/(λ+e)=1/(2√e). α_e′=(g+eI)^−1(j′−g′α_e). I_ℓ supremum neregularizirane akcije preko vremenski po dijelovima konstantnih originalnih koeficijenata. Dovršavanje kvadrata na regulariziranoj akciji te Poincaré na ćelijama daju
\[
0\le I_{\rm loc}-I_\ell\le D_e+
\frac{\ell^2(\Lambda+e)}{\pi^2 e^2}
\left(\|j'\|_{L²_t}+\frac{M_B}{2\sqrt e}\|g'\|_{L²_t}\right)^2 .
\]
Za \(e=\Lambda\sqrt{\ell/T}\), drugi član O_T((ℓ/T)^1/2), S2 daje O_T(1/log(T/ℓ)).

Konačnost g′,j′ za s>5/2: standardni strong u L²_t H^{s+1}, u_t∈L²_t H^{s−1}, u,∇u ∈ L∞_t L∞_x. b_t=−Q[(u_t·∇)u+(u·∇)u_t]∈L²_tL²_x, b∈L²_tH². a′=−Kb, a H² bounded, a′∈L²_t L²_x. K* vremenski izvod generator H²→L² plus input derivative; polinom ∇Ψ(a) je H² bounded, its time derivative L². Tako A_i′∈L²_tL²_x. F′∈L²_t iz u_t,a_t,∇u_t. j=−〈A_i,b〉 i g=(F/ν)〈Ai,Aj〉 izbjegavaju singularno diferenciranje √F. Konstante ovise o stvarnoj regularnoj putanji.

PDF flat model S_t=e^-1/t, B=1: Λ=e^-2, P(x)=2/(2+log(1/x)) egzaktno, potvrđuje da ne tražimo više od log rate iz same bounded tangentne holomorfnosti. Nije 3DNS singularni model. PDF numeričke tablice zadržati kao supplied, nisu neovisno rerun. Razlika 0.813 p.p. na pragu 1e−12 nije certified convergence.

## 4. NOVO: na unutarnjem fiksnom intervalu jača spektralna ograda

Na [a,b]⊂(0,T), D je analitička na otvorenoj okolini. Ima konačno mnogo nula; zbog D≥0 u okolini realne osi njihov red je paran. Ako nema nula, rep je prazan ispod pozitivnog praga. Inače Q=max red nule, α=1/Q∈(0,1/2]. Taylor i pozitivan minimum izvan nulnih okolina daju P(x)≤C_{a,b}x^α. D_e se može procijeniti direktno bez gubitka polovice eksponenta iz threshold split: definiraj finite positive action measure μ na normaliziranim λ/Λ∈(0,1]; μ((0,x])=P(x). Tada s η=e/Λ
\[
D_e=\int\frac{\eta}{r+\eta}\,d\mu(r)\le 
P(\eta)+\sum_{k\ge0:2^k\eta<1}2^{-k} P(\min(2^{k+1}\eta,1))
\le C_\alpha\eta^\alpha .
\tag{S3}
\]
U zadnjem koraku convergent geometric ∑2^{-k(1−α)} i povećaj C da uključuje ukupnu action. Kad nema nula, D_e=O(η). U originalnom piecewise constant coefficient problemu balance e/Λ∼(ℓ/(b−a))^{2/(3+α)} i zadnji član O(ℓ² e^-3) daju:
\[
I_{\rm loc}-I_\ell=O_{a,b,T}((\ell/(b-a))^{2\alpha/(3+\alpha)}).
\tag{S4}
\]
U slučaju bez nula α=1 može se uzeti O(ℓ^{1/2}) ovim grubim balansiranjem; izravno regularnim pseudoinversom s fiksnim rangom čak O(ℓ²). Ovo je unutarnji rezultat, NE uniforman na krajevima 0,T, posebno ne na hipotetskom T*. 

## 5. NOVO: vremenski adaptivni frame bez dijeljenja fizičkog rada malom vrijednošću

Na istom kompaktnom unutarnjem intervalu, S_t analytic Hilbert-valued finite-column map, F>0 za neconstant fluid. Ako u u nekom regularnom positive vremenu postane konstantna, forward uniqueness i time analyticity (extend slightly after that time) daju konstantan u cijelim regularnim intervalom, b=0; taj slučaj trivialan. Uzmimo r generic rank.

Lokalno oko bilo koje točke t0, uključujući pad ranga, možemo realno analitički izvršiti Gram-Schmidt **s uklanjanjem stvarnih redova nule**. Odaberi nenulti analitički stupac v(t); ako v(t0)=0, napiši v(t)=(t−t0)^k \tilde v(t) s prvom nenultom Taylor komponentom \tilde v(t0). Normaliziraj \tilde v realno analitički (norma² je realno analitička i pozitivna kod t0). Od svih stupaca oduzmi projekciju na dobiveni e1(t). Ponavljaj do generičkog ranga r. Svi reziduali analitički, ako su identički nula stani; inače svaki ima konačan red ili ne iščezava u t0. Dobivamo lokalno ortonormalni analytic frame E=(e1,...,er), span jednak Ran S za sva vremena osim izoliranih rank-loss točaka. U samoj točki span može biti strogo veći, ali nema temporal action measure; **ne pripisujemo tu dodatni fizički rad**. Uz konačan cover odaberemo konačno mnogo komada s lokalnim frameovima i bounded derivative; ne trebamo globalnu sign/order convention za eigenvalue. Povezano s klasičnim [analytic SVD](https://etna.ricam.oeaw.ac.at/vol.1.1993/pp72-88.dir/pp72-88.pdf), izvod ovdje izravno Hilbertov.

Stvarni pressure action u tom frameu, h_i(t)=〈e_i(t),B(t)〉:
\[
 I_{\rm loc}=\int\sum_i |h_i|^2,\quad 
 \int\|B\|^2-I_{\rm loc}=\int\|(I-EE^*)B\|^2 .
\]
h_i su H¹ po komadima (B analytic ili iz regularnog b_t,F′ i pozitivnog F). U svakoj ćeliji duljine ≤ℓ unutar jednog komada, uzmi \bar h_i srednjak. Action s testom E(t)\bar h(t) daje točan gubitak \(\int|h-\bar h|²\), pa
\[
\boxed{0\le I_{\rm loc}-I_{\ell,\mathrm{adaptive}}
\le \ell^2/\pi^2\sum_{\rm pieces}\int|h'(t)|^2.}
\tag{S5}
\]
Dakle O(ℓ²) čak kroz padove ranga, uz **promjenjiv fizički response frame**. On nije isto što i originalna fiksna coefficients baza PDF-a; može zahtijevati velike originalne koeficijente α(t) blizu rank-loss. Nije dozvoljeno tvrditi isti Oℓ² za njihov I_ℓ. S5 je koordinatno-invarijantan na action i ne briše mali λ ako taj smjer nosi stvarni tlak. Numerička implementacija mora pratiti subspace kroz sudare, ne agresivno rezati λ. U originalnoj bazi treba zadržati S1–S4. Ovo omogućuje analizu jojo/trzaja preko h′ (promjena B plus promjena framea) na istom fluidu, bez lažne divergencije zbog dijeljenja niskim λ.

## 6. NOVO: dvije dodatne p3 sonde |v|v u closure polinomskih momenata

Na fiksnom regularnom [0,T], ‖u‖∞ i ‖a‖∞ (K contraction) ≤M. Uniformno aproksimiraj sqrt(s) polinomima P_n na [0,M²], sup error ε_n→0. ∇Ψ_n(v)=P_n(|v|²)v, Ψ_n(v)=1/2 ∫_0^{|v|²} P_n(s)ds, nema linearne Ψ komponente. Tada
\[
\|\nabla\Psi_n(v)-|v|v\|_2\le\varepsilon_n\|v\|_2 .
\]
Q,K*,K L² contraction, F bounded, pa S_n stupci koji aproksimiraju dvije ekstra sonde (i njihove fiksne linearne razlike) konvergiraju u L∞_t L²_x. Proširi 49-stupčanu familiju **kumulativno**, sa svim odgovarajućim polinomskim aproksimantima do n. Za svaki t, idealni projekcijski test na originalnih 49+2 ima neki finite coefficient vector u tom trenutku (pseudoinverse, ne trebamo uniformnu ogradu). Zamjenom ekstra sondi aproksimantima njegov fizički L² test konvergira. Stoga pointwise liminf captured action ≥ captured action originalnih 49+2; bounded by ‖B‖² i monotone convergence ⇒
\[
\sup_n I_{\rm poly,n}\ge I_{49+2}.
\tag{S6}
\]
Ovo je proof da closure polinomskog momentnog registra može obuhvatiti i oba neanalitička p3 testa. Nije tvrdnja da su ista 49 dovoljna, da fiksni konačni n sadrži obje točno, niti da S1 uniformno vrijedi u n. Kao n raste mogu se smanjiti minori, parametri ovise o stvarnim stupcima. Ovo zato ne poklanja uniformnu cijenu za singularni rep.

## 7. Odnos prema najnovijem mixed helicity rezultatu

[Miješana helicitetska klasa i identičan tlak/različit odziv](MIDDLE_CORE_SAME_SCALE_MIXED_HELICITY_PRESSURE_JERK.md): ista raw b i ℒb nisu dovoljne. S5 daje pravi alat za pratiti promjenu projekcije B u smjerove receivera čija baza mijenja rang, umjesto zaključivati iz samostalnog pressure magnitude ili iz spektralnih nula; S6 uključuje kritični p3 odziv. U toj već globalno dokazanoj klasi svi fiksni regularni intervali dopušteni. U neriješenoj općoj klasi samo svaki dokazano regularni prefiks.

**DOKAZANO:** PDF S1,S2 i log time-loss, S3–S6 pod navedenim domenama. **NUMERIČKI iz PDF-a:** supplied, nije rerun. **OPEN:** uniformna kontrola C_T i adaptivnog h′ kroz rastuće rekordne blokove, dio B okomit na sve odabrane sonde, signed zajednička akcija koja mora dati A log2 deficit. Možemo na svakom regularnom prefiksu proizvoljno smanjiti rekonstrukcijsku pogrešku, čak odabrati sumabilne pojedinačne tolerancije, ali bez uniformnog broja stupaca/ćelija ili potpisane fizičke ograde ne zaključujemo globalnost. ¾D₃ netaknuto.
