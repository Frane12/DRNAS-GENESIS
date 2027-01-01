# CORE + NEMESIS: suženje visokog troosnog sektora na prirodnom volumenu

2027-01-01. Neovisni CORE/NEMESIS audit prethodnog e24306ceda1a6758fc180da4a56d5dce92678a8d. **GLOBAL REGULARITY OPEN; ¾D₃ netaknuto.** DOKAZANO: (7),(8) prethodnog rada prolaze; miješani tlačni ulaz na prirodnom volumenu i udaljeni visoko–visoki tlak su kumulativno plaćeni. UVJETNO: lokalna akcija zahtijeva koncentraciju u grani A. OPOVRGNUTO: univerzalni točkasti predznak preostalog visokog tenzora, čak i kad su izvori u prirodnoj okolini. NUMERIČKI: sve tri dijagonale mogu padati dok kosi smjer raste, na istom punom polju.

## 1. Isti NS i prirodna geometrija

A=∇u, S=sym A, ω=curl u, m=|ω|², P=ω·Sω, q=tr(A²), H=∇²p, −Δp=q.
𝓕=P sym(ω⊗Sω)+(2/9)q²ω⊗ω, Φ=𝓕/(|A|²+λ²)³.
D_tA=−A²−H+νΔA. Z=||A||₂²/2, R_j=2^jZ0, I_j=[t_j,t_{j+1}], Z≤2R_j uključujući povrate. λ_j=(2R_j)²/ν³, ℓ_j=ν²/(2R_j). X_j=R_j∫_{I_j}Z/ν³. Prethodna C1=160/3, C2=2080/3; ||DΦ||≤C1/λ, ||D²Φ[B,B]||≤C2||B||²/(λ²+|A|²). Ne uvodimo nove energije.

## 2. Zatvaranje svih niskih tlačnih ULAZA, i na visokim izlazima

A_l=∇P_{≤κ}u; A_h=A−A_l; κ=κ0(Z/Z0)^(2/5). Isto polje, isti tlak.
q_mix=tr(2A_l A−A_l²), q_hh=tr(A_h²), q=q_mix+q_hh. H_mix=∇²(-Δ)^(-1)q_mix, H_hh analogno. Frobeniusov Fourierov multiplikator ima normu 1, pa ||H_mix||₂≤||q_mix||₂≤3||A_l||∞√(2Z). Ovdje su ||A_l||₂≤||A||₂ i ||A_l||∞≤L_A Z.
Za proizvoljnu mjerljivu zonu B(t) s |B|≥cℓ_j³:
|B|⁻¹∫_B||DΦ[−H_mix]||≤3C1 c^(−1/2)L_A Z √(Z/R_j) ≤3√2 C1 c^(−1/2)L_A Z,
jer λ_jℓ_j^(3/2)=√(2R_j). Integrira se kumulativno iz ∫Z≤E0/(2ν). Isto za P_{>κ}H_mix (L² kontrakcija). Time je prethodna ograda niskog IZLAZA pojačana: čak i visoki izlaz nastao iz niskog ulaza je plaćen na prirodnom volumenu. Ne tvrdi se L∞ za miješani ulaz.

## 3. Zatvaranje udaljenog visoko–visokog izvora

Za svaki stvarni receiver x, razdvojimo Calderón–Zygmund kernel H_hh u bliski i udaljeni dio glatkim radijalnim rezom oko x. Delta lokalni dio Hessiana pripada bliskom. Izvan ρ: |K(z)|≤Cρ⁻³, ||q_hh||₁≤2Z, stoga ||H_hh^far(x)||≤Cρ⁻³ Z. Biramo ρ_j=ℓ_j(R_j/R0)^(1/3), tada λ_jρ_j³=ν³/(2R0). Slijedi Σ∫sup_x||DΦ[−H_hh^far]|| ≤ C(R0/ν³)∫Z <∞. Na svim putanjama, svi povrati. To je točna trenutačna podjela izvora istog Hessiana, ne nova evolucija.
Puna preostala materijalna reakcija DΦ[−A_h²−H_hh^near+νΔA_h]. Niski geometrijski i viskozni dijelovi zatvoreni (8), H_mix zatvoren po prirodnim tijelima. ρ_j~R_j^(−2/3), još nije ℓ_j~R_j⁻¹.

Dodatno na stvarnom rekordu s X_j: κ(t)=ε Z(t)/ν². Fourier Cauchy–Schwarz: ||A_l||∞≤κ^(3/2)√Z/(√3π), ||ΔA_l||∞≤κ^(7/2)√Z/(√7π), ||H_l||∞≤κ³Z/(3π²) iz ||q||₁≤2Z. Isto za niski izlaz H_hh. Stoga (koristeći λ≥Z²/ν³) integral L∞ niske geometrije/izlaza/viskoznosti ≤ C(ε^(3/2)+ε³+ε^(7/2)) X_j; miješani ulaz na prirodnom tijelu također ≤C(c) ε^(3/2) X_j. Udaljeni HH izvan Lℓ_j ima integral sup ≤CL⁻³ X_j. U grani A (sup X<∞) mogu se učiniti uniformno malima po rekordu biranjem ε malog i L velikog; ne tvrdimo da su ti per-record troškovi automatski sumabilni.

## 4. Lokalizirana entropija punog tenzora

Za L≥2, ℓ=ℓ_j, stvarni centar x(t) zadovoljava x'=mean_{B_{2ℓ}(x)}u. Definiramo C_j(t)=∫_{B_{4Lℓ}(x)}|A|². Na B2Lℓ izgradimo solenoidalni produžetak V jednak u−mean_{B4Lℓ}u; V=θ(u−mean)−B_ann[∇θ·(u−mean)], θ=1 na B2Lℓ, supp B4Lℓ; izvor divergencije ima nultu sredinu. Poincaré i skalirana Bogovskiijeva korekcija na fiksnom prstenu daju ||∇V||₂²≤C C_j. q_V=q na B2Lℓ. CLMS div-curl za V daje ||H(q_V)||₁≤C C_j. Preostali izvor izvan B2Lℓ je udaljen od B2ℓ, a ||q−q_V||₁≤CZ, pa
∫_{B2ℓ}|H|≤C[C_j+L⁻³ Z].
Ovo vrijedi i za solenoidalni u_h, bez promjene evolucije. 

U lokalnoj konveksnoj entropiji ψ prethodnog rada, χ((y−x(t))/ℓ)≥0, jednako 1 na Bℓ, supp B2ℓ:
d/dt∫χψ+νΣ_i∫χD²ψ[∂_iA,∂_iA]
= ∫χDψ[−A²−H]+∫ψ(u−x′)·∇χ+ν∫ψΔχ.
Poincaré s istom sredinom i ψ≤π|A|/2 daju transportni član ≤C∫_{B2ℓ}|A|²; ψ≤|A|²/(2λ), ν/(λℓ²)=1 jednako plaćaju difuzijski rubni član. Jedna entropija plaća sve tri viskozne osi; početni trošak ne ponavljamo unutar rekorda. Sada (1)-(4) prethodnog dokaza daju
a_j^loc = ℓ_j⁻³∫_{I_j}∫_{Bℓ_j(x)}[||DΦ[−A²]||+||DΦ[−H]||+νΣ_i||D²Φ[∂_iA,∂_iA]||]
≤ C[C_j(t_j)/R_j+(R_j/ν³)∫_{I_j}C_j(t)dt+L⁻³ X_j].
Početni član koristi λ²ℓ³=2R_j, a vremenski 1/(λℓ³)=2R_j/ν³. Sve konstante neovisne o R_j,L, uključujući lokalni transport. Ovo je chain-rule reakcija (D_t−νΔ)Φ, ne izravna ograda materijalnog νΔA_h; x(t) ima lokalni srednji drift, ne proizvoljan materijalni obrazac. 
Grana A: ako za svako fiksno L, sup_{t∈I_j,x}∫_{B4Lℓ_j(x)}|A|²/R_j→0, slijedi a_j^loc→0 (prvo j→∞, zatim L→∞). Kontrapozicija: neugasla akcija na ovim prirodnim jezgrama zahtijeva stvarnu lokalnu koncentraciju enstrofije. Sama koncentracija i neophodnost neugasle akcije za sve potencijalne singularne nizove ostaju otvorene.

## 5. Egzaktni protivnik točkastog predznaka u R³, čak i bliskog HH

A0 ima retke (1,−√7,0),(√7,2,0),(0,0,−3); S0=diag(1,2,−3), q0=14−14=0, |A0|²=28, ω=(0,0,2√7), m0=28, P0=−84. Realiziramo Ax lokalno kao u_aff=curl(χ(−x×A0x/3)), glatko kompaktno, solenoidalno. Dodajemo glatki disjunktni paket v_i=curl(φ(x−Re_i)e_i), radijalna φ; ∫v_i⊗v_i=a(I−e_i⊗e_i), a>0. Iz p=∂a∂bG*(u_a u_b), G=1/(4π|x|), i razdvojenih nosača, H[v_i](0)=(12a/(4πR⁵))(I−3e_i⊗e_i)+O(R⁻⁶): ∂iiii G=24/(4πR⁵), ∂iikkG=−12/(4πR⁵) za k≠i. Za dovoljno velik fiksni R, H33 pozitivan za i=1, negativan za i=3.
Uzmimo u0=η u_aff+τ v_i, isti ν>0. Najprije τ dovoljno malen da prirodni ℓ0=ν²/(2Z0) premašuje dvostruki polumjer svih nosača dok η→0. Svi q izvori tada bliski, far H=0. λ0 konvergira fiksnom pozitivnom broju. Kod A=ηA0, za simetričan B,
DΦ33[B]=2P0m0η⁵ B33/(28η²+λ²)³−6P0²η⁷(S0:B)/(28η²+λ²)⁴.
Dodatni q² član ima derivaciju nula jer q=0. Geometrija i tlak afine baze su O(η²) u ulaznom B, sve lokalne ∂A i ΔA nula. Dominantni B=−τ²H[v_i], predznak reakcije je zato znak H33 (−2P0m0>0), korekcija relativno O(η²). Dobivamo oba stroga predznaka za dovoljno mali pozitivni η. Sva polja glatka, kompaktna, solenoidalna, finite energy; lokalni glatki NS odgovor, bez vanjske sile.
Za stari apsolutni κ0, reskaliramo pune podatke istim NS skaliranjem u_b=b u(bx,b²t), ν isti, λ_b=b²λ, ℓ_b=ℓ/b. U originalnim koordinatama κ0/b→0; A_h→A lokalno glatko i u L², q_hh→q u L¹, H_hh→H po glatkom Fourierovu računu, far dio→0 zbog omeđenog udaljenog kernela. Strogi znak opstaje za velik b. Za prirodni ε rez znak opstaje kada ε→0. Nije tvrdnja za svaki zadani ε. Ovaj protivnik ruši jednostavni univerzalni točkasti predznak, ne kumulativnu ogradu. Skala-free a_j je invarijantna pod ovim NS skaliranjem, dok E0 i Z0/λ0 skale b⁻¹: nije moguće samo zamijeniti ponder iz (7) prirodnim volumenom i zadržati istu RHS. Moguća je druga ograda s invarijantnim podacima.

## 6. NEMESIS neovisne pune periodičke kontrole

Ponovljiv wrapper high_joint_probe.py koristi isti cumulative_tensor_entropy.py, točno sedam Fourierovih parova, ν=.02, t do .16, stvarni prvi rekord. Diagnostic λ50→200, nije prirodna λ; maske su Eulerove top 1% |A| ili |A|≥.75 max, nisu materijalna tijela. Računa DΦ[A_t+u·∇A] = low + high + projection; high=DΦ[-A_h²-H+H_l+νΔA_h]; tlak high razdvaja q_mix i q_hh s istim Fourierovim rezom. 
N32 dt=.001 sample .02; N32 dt=.0005 sample .04; N48 dt=.0005 sample .04, uz diskretni prvi hit i obje vrijednosti na skoku. Materijalna relativna komponentna closure ≤1.88411e−14, tlačna razdioba N32 ≤8.55e−15. Prvi hit N48 .1415 i Z(.16)=345.438729 vs N32 344.296683.
Najvažnije κ0=2.5 top1%, t=.04 N48 dijagonale [−.0003105721,−.0020390914,−.0007461818]; svojstvene vrijednosti [−.003349573,−.0000784017,+.0003321293]. N32 dt/2 [−.00331251768,−.00007063016,+.00033564498], sve dijagonale negativne, pozitivni kosi maksimum odstupa 1.05%. N48 projekcijski ostatak srednja norma 9.16e−9. Globalna λmax na istom t NEG −4.87752e−5; peak mask λmax NEG −.000167166. Ne poistovjetiti globalni i lokalni saldo.
κ0=1.1 top1%, t=.12, N48 sve svojstvene vrijednosti pozitivne [0.00145002,0.00559718,0.02666475] iako trace geometrija −.00961421, viskoznost −.00249656, tlak +.04582272. N32 .04 geom +.00429610, pressure +.00934094, visc −.00038132, joint +.01325573; .0 geom +.02437564, pressure −.01970761. Miješani/HH tlačni trace N32 half t=0 [−.00680743842,−.01290017354], t=.04 [+.00472805837,+.00461288652], t=.08 [+.01045540561,+.02046407395], t=.12 [+.00845874336,+.03500921091]. Geometrija i tlak mogu se kočiti pa pojačavati unutar ISTE evolucije.
Kumulativni potpisani high RHS na top1% (promjenjiva maska, trapez, NIJE ΔΦ), κ0=1.1 prvi rekord eigen:
N32 .001 sample .02 [−7.05604e−5,+3.18730e−4,+3.08657e−3];
N32 .0005 sample .04 [+2.09752e−5,+3.85446e−4,+3.03898e−3];
N48 .0005 sample .04 [+5.42753e−5,+3.67584e−4,+3.01264e−3].
Najveći maksimum robustan, najmanji vremenski REFINE. N48 joint integrirana norma .00516789 vs separate .00801870, projekcija .000188909. κ0=2.5 N48 eigen [−2.20258e−5,+4.30455e−5,+6.15719e−4]. Nakon skoka pri .16 projection više nije malen: mean2.298e−4 vs high mean3.3848e−4. **Prava prirodna ℓ/Δx≈5.35e−8 na N48; nije razriješena.** PASS algebra, REFINE prirodna skala. 
Zaključak: CORE suzio izvore na stvarnu blisku visoko–visoku reakciju i lokaliziranu koncentraciju. NEMESIS pokazao kosi smjer s rastom pri svim negativnim koordinatnim dijagonalama. Nema globalnog dokaza; ¾D₃ netaknuto.
