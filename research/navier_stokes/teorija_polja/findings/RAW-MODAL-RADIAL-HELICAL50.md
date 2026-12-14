# RAW-MODAL-RADIAL-HELICAL50 — od pune nelinearnosti do potpisanog kritičnog rada
14.12.2026. | RESEARCH_ONLY | R³ OPEN | native CORE NOT_RUN za ove lokalne panele.

Nadopuna jezgrovitom izdanju DRNAS 6.3, str. 9–10 i 43–67, RAW-FIELD-PERTURB43, RAW-UNIFIED-RELATIONS38, MOMENT-GRAM31 i GLOBAL SYNTHESIS48/49. Ujedinjuje tri lokalna reprodukcijska paketa i međukorak radijalnih ljuski. Ne uvodi novu silu, ne mijenja solver, dokaznu memoriju, H12 kriterije, raspored ili prethodne PDF-ove. Na R³ fizičke norme i unitarni Fourier; na T³ nulta sredina i prostorni prosjek. Sve derivacije zahtijevaju glatki interval i odgovarajuću integrabilnost. Ne tvrdi se prvenstvo ovih konstrukcija.

## 1. Ortogonalni modalni i radijalni rastav (EGZAKTNO)
A=−Δ, Λ=A^(1/2), N=Π(u×curl u), u'=N−νAu, E=||u||²/2, Z=<u,Au>/2, ρc=Z/E (E>0), R=(A−ρc I)u, P=<Au,N>, F=Eρc'=P−ν||R||².

Za nenulti modalni vektor v=û(k), n=N̂(k), c=v*·n/|v|², uz realni skalarni produkt:
N_a=Re(c)v; N_phase=i Im(c)v; N_pol=n−cv. Ako v=0, sva tri su nula i N_birth=n; na aktivnim modovima N_birth=0. Četiri dijela su ortogonalna. Samo N_a neposredno mijenja modalne energije. Uz <u,N>=0 vrijedi P=<R,N_a> i
F=||N_a||²/(4ν)−ν||R−N_a/(2ν)||².
DP[u]h=<4Π div(S²),h> preko Betchovljeva identiteta, DDρ[u]h=2ν<(A−ρc I)²u,h>. F'=DF[u](N_a+N_phase+N_pol+N_birth−νAu), bez deriviranja projektora u toj evaluaciji. Za phase, pol, birth drugi funkcional nestaje. Na praznom modu d/dt Re(û*·N̂)=|N̂|². Galerkinova tangentna derivacija mora uključiti rez, a izvanrezni doprinos puni PDE. Nema univerzalnog predznaka.

Radijalna verzija na R³: q(r,θ)=r û(rθ), f(r,θ)=r N̂(rθ), realni sferni skalarni produkt, m=||q||², j=<q,f>; m'=2j−2νr²m, ∫j dr=0. Na T³ zbrojevi po točnim radijusima, q i f su vektori modalnih koeficijenata bez sfernog Jacobiana. f_s=(j/m)q na m>0, inače nula; f_perp=f−f_s. Ovo je ortogonalna projekcija koja čuva svaki radijalni energijski rad i minimalizira pozitivno radijalno ponderiranu kvadratnu normu među silama s istim radom ljuske. U fizičkom Fourierovu prikazu N_s ima simbol (j/m)û. R je radijalan, pa ista kvadratna formula vrijedi s N_s umjesto N_a; ||N_s||≤||N_a||≤||N||. Dijelovi unutar ljuske mogu preraspodijeliti pojedinačne modalne energije bez trenutne promjene energije ljuske.

Za a=√m>0, e=q/a, g=<e,f>: a'=g−νr²a, e'=f_perp/a, g'=||f_perp||²/a+<e,f'>, a''+νr²a'=||f_perp||²/a+<e,f'>. Bez dijeljenja j'=||f||²−νr²j+<q,f'>, f' je sferni prikaz DN[u_t], DN[h]=Π(h×ω+u×curl h). Na praznoj ljusci m'=0, m''=2||f||² uz potrebnu diferencijabilnost. Drugi član u a'' nije predznačen. Ne zaključivati buduću dinamiku samo iz trenutnog aktivnog rada.

## 2. Potpisana kritična energija (EGZAKTNO i UVJETNO)
C=||Λ^(1/2)u||²/2=∫rm/2, Z=∫r²m/2, B=||Λ^(3/2)u||²/2=∫r³m/2. C'=∫rj−2νB, Z²≤CB. Za C>0 neka λ=Z/C, j_g=j 1_{(r−λ)j>0}, L_−=∫[−(r−λ)j]_+ dr. j_g nije obični pozitivni dio j. Y=(r−λ)√(rm), g=j_g/√(rm), K_rad=∫j_g²/(rm), uz nulu kad je nazivnik nula. Tada ||Y||²=2(B−Z²/C) i
C' + 2νZ²/C + L_− + ν||Y−g/(2ν)||² = K_rad/(4ν).
Young s polovicom viskoznosti daje
C' + ν B + ν Z²/C + L_− ≤ K_rad/(2ν).
K_rad≤∫j²/(rm)≤||Λ^(−1/2)N||²; između zadnjih dviju ograda postoji modalna projekcija. Ako ∫₀ᵀ K_rad dt<∞ na konačnom maksimalnom glatkom intervalu, integriranje daje sup C i ∫B konačne, pa ∫Z²≤sup C∫B i standardni Serrinov L⁴_t L⁶_x kriterij na R³. Ovo je dovoljna implikacija, ne dokaz univerzalne premise. Pod NS skaliranjem K_rad ima faktor L², njegov vremenski integral je kritičan. Energetski nepromijenjena dilatacija v_L=L^(3/2)v(Lx) daje L⁴ za K_rad, pa energija sama ne kontrolira njegov trenutni maksimum.

Niski R³ dio: iz pune advektivne konvolucije i solenoidalnosti ||N̂(ξ)||≤(2π)^(-3/2)|ξ| ||u||². Radijalni Cauchy daje K_rad(r≤K)≤∫_{|ξ|≤K}|N̂|²/|ξ| ≤ E²K⁴/(2π²). Svaki fiksni niski dio integrabilan je na konačnom horizontu iz E(t)≤E(0); visoki dio ostaje otvoren.

Geometrijska apsorpcija: neka S bude valjana konstanta Hdot^(1/2)(R³)→L³, h=<Λ^(1/2)u,Λ^(1/2)ω>/2, α=h/C. Budući da u×ω=u×(ω−αu) i ||Λ^(1/2)(ω−αu)||²=2(B−h²/C), dualni Sobolev, Leray kontrakcija i Hölder daju ||Λ^(−1/2)N||²≤4 S⁶(CB−h²). Uz η=K_rad/||Λ^(−1/2)N||² (0 pri nultom nazivniku), dovoljna trenutna apsorpcija s marginom ε∈(0,1) slijedi za B>0 iz η C(1−h²/(CB))≤(1−ε)ν²/(2 S⁶). Tada C'+ενB+νZ²/C+L_−≤0. Ne tvrdi se da ta premisa traje kroz evoluciju.

## 3. Helistički sektori (EGZAKTNO)
Π±=(Π±curl Λ^(−1))/2 na nenultim frekvencijama, u=u⁺+u⁻, ω±=curl u±=±Λu±. C±=||Λ^(1/2)u±||²/2, Z±=||Λu±||²/2, B±=||Λ^(3/2)u±||²/2; bez indeksa zbrojevi. P_C=<Λu,N>. Iz ω·(u×ω)=0 i solenoidalnosti testnih polja:
J=∫ω⁺·(u×ω⁻) dx,
C±'=J−2νB±, C'=2J−2νB.
Ako u⁻(0)=0, P_C(0)=0, C⁻''(0)=||Λ^(1/2)Π₋N(u₀)||² i P_C'(0)=2||Λ^(1/2)Π₋N(u₀)||²≥0. Analogno za obrnuti predznak; za Galerkinov projektor Q treba uključiti Q u početni nagib. Čisto helični sektor nije nužno invariantan. Nema tvrdnje o trajnom rastu ili padu.

Cross sile f₊=Π(u×ω⁻), f₋=Π(u×ω⁺). U radijalnoj ljusci m±=∫sphere |r û±|² dΩ, j±=Re∫sphere conjugate(r û±)·r fhat± dΩ; na T³ diskretni zbrojevi. J=∫r j₊ dr=∫r j₋ dr. To nisu puni sektorski modalni prijenosi; izostavljeni doprinos nestaje tek nakon integriranja. Za K±=∫[j±]₊²/(r m±) dr uz nultu konvenciju Cauchy daje J₊²≤2B±K±. Kombiniranjem
K_h=4 K₊K₋/(K₊+K₋),  K_h≤K₊+K₋,  P_C,+²≤2 B K_h.
Ako bilo koji K±=0, J₊=0, K_h=0. Young daje C'+νB≤K_h/(2ν). Zajedno s prethodnom radijalnom ogradom (odbaciti samo njezine dodatne nenegativne članove):
C'+νB≤min(K_h,K_rad)/(2ν).
Integrabilnost tog minimuma dovoljna je za nastavak. Nije dokazano da je K_h uvijek manja od K_rad, niti da je integral minimuma univerzalno konačan.

## 4. Kontinuumska manjinska ograda (UVJETNO)
Neka su S_1, S_half valjane fizičke Soboljevljeve konstante Hdot¹→L⁶ i Hdot^(1/2)→L³, Z_m=min(Z⁺,Z⁻), drugi sektor M. Iz trostrukog produkta Hölder (6,2,3) daje |P_C|≤4√2 S_1 S_half √(Z Z_m B_M). Koristeći B_M≤B i Z≤√(CB) slijedi |P_C|≤a B^(3/4), a=4√2 S_1 S_half C^(1/4)√Z_m. Maksimizacija a x^(3/4)−νx za x≥0 daje 27a⁴/(256ν³), dakle
C'+ν B≤108 S_1⁴ S_half⁴ ν^(−3) C Z_m².
Ako ∫₀ᵀ Z_m² dt<∞, Gronwall daje sup C<∞ i integriranjem ∫B<∞. Primjenjuje se bez zahtjeva da isti sektor bude manji kroz cijeli interval. Opća konačnost manjinskog integrala nije dokazana. Konstanta nije proglašena optimalnom. R³ fizičke konstante ne prenose se automatski na normirani T³.

## 5. Lokalni dokazi i numerička provjera (NE kontinuumski certifikat)
[Sažetak](../evidence/RAW-MODAL-RADIAL-HELICAL50/summary.json), [reprodukcija](../evidence/RAW-MODAL-RADIAL-HELICAL50/README.md).
- Modal: 12 kratkih integracija (9 uparenih + 3 dense), 35 evaluacija uključujući PDF47 A/B; max apsolutni defekt 1.4566126083082054e-12. Tri dense početna omjera N_a²/N² .18549587, .19902462, .24361385. A/B F' −2039/336 i 30217/336, doprinos isključivo nastajanja modova u tom posebnom početnom stanju.
- Shell: 9 integracija triju novih seedova, 29 evaluacija s kontrolama, max defekt 2.948752353404416e-13. Najfiniji završni omjeri shell/full .67837052, .16764188, .15410844.
- Kritični: 1500 egzaktnih racionalnih konfiguracija radijusa, masa i konzervativnih radova; ponovljeno pri integraciji 1500/1500. 9 uparenih integracija istih seedova kao shell, 27 evaluacija, max defekt 1.7763568394002505e-15, K_rad/puna ponderirana norma² .004271–.486950; završno .48508288, .09566699, .09221176.
- Helical: 2500 racionalnih apstraktnih kontrola, ponovno 2500/2500; 9 integracija, tri nova seeda s omjerima normi sektora 1, .15, 0, 18 uzoraka. Max defekt 1.4210854715202004e-14. Najfiniji završni K_h/K_rad .17924967, .02082593, .0001008034. Birth: puni početni nagib .15275411571590564, Galerkin .15275411569602365; koraci .005,.0025,.00125 daju relativnu razliku .0011424323,.0005740495,.0002877350.
- NumPy/SciPy, RK4, normirani T³, strogi 2/3 rez, 24³/32³, T=.02/.04. Puna kvadratna sila evaluirana na dvostruko proširenoj mreži istog zadržanog polja. Nema nove kontinuumske R³ integracije, usmjerenog intervalnog certifikata, neovisne stručne recenzije ni native CORE izvođenja. Broj uzoraka nije broj neovisnih početnih polja; shell i critical dijele podatke. Omjeri su omjeri majoranti, ne mjere stvarnog smanjenja sile. Nema univerzalnog jamstva poboljšanja. Manjinska kontinuumska ograda, radijalna niska ograda i helična apsorpcija nisu zasebno numerički testirane tim panelima.
- Izvorni ZIP integritet i identičnost zajedničkih skripti provjereni pri uvozu. Šest skripti zadržano bez izmjena, Git blob hashovi jednaki izvornim lokalnim datotekama. Sažetak iz postojećih lokalnih JSON, ne izmišljen CI. Sirovi puni JSON/logovi i ZIP ostaju u izvornim lokalnim paketima; CI replay generira nove sirove izlaze kao artefakte. Ne tvrdi se bit-identična reprodukcija na drugoj platformi.

## 6. Sljedeća dokazna obveza
Zadržati globalnu mapu: modalni → radijalni → kritični, neovisno helični cross → harmonijski minimum. Ne zbrajati dvije apsorpcije iste viskoznosti. Ciljati visoki dio K_rad, nastajanje manjinskog sektora, integrabilnost min(K_h,K_rad) ili Z_m². Uključiti ledger na već arhivirane pune H12/EXPOSURE44 putanje ako dostupne, bez ponavljanja skupe integracije. Provesti blind provjeru na novim adversarijalnim poljima. H12 i uniformni rep, rani EXIT, FT31-I i globalna regularnost ostaju otvoreni. Nema admission niti promjene frozen holdout 2/12, ciljano potpuno 6/12.
