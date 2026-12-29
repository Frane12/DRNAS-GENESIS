# DRNAS 4.0 — neovisni audit aktivacije, repa i predviđanja

Referenca fd084baa. Pozitivna viskoznost, puni neforsirani 3DNS. Bez mijenjanja beta simbola, bez nove disipacije, bez trošenja 3/4 D3. Stvarni N320 arhivirani Galerkin, egzaktna početna polja, uvjetne ocjene i slijepa numerička prognoza razdvojeni su.

## 1. Stabilan račun male spektralne korekcije

Neka x=(rho/k)^3, f(x)=(1+x)^(-1/3)-1+x/3. Točno je

V_B - Vcrit = nu^(-2) integral rho f(x)|u_hat|²,
D_k = nu^(-2) integral rho x [1-(1+x)^(-4/3)]|u_hat|².

Za x≥0 vrijedi f''=4/9 (1+x)^(-7/3), f(0)=f'(0)=0. Stoga
(2/9)x²(1+x)^(-7/3) ≤ f(x) ≤ (2/9)x²
i (4/3)x²(1+x)^(-7/3) ≤ x[1-(1+x)^(-4/3)] ≤ (4/3)x².
Ne računati razliku dvaju gotovo jednakih float64 brojeva. Faktor vodećeg reda je (rho/k)^6, ne treća potencija.

Budući da je f' nenegativna, rastuća i konkavna, s f'(0)=0, vrijedi x f'(x)/2 ≤ f(x) ≤ x f'(x). D_k=3 nu^(-2) integral rho x f'(x)|u_hat|², pa na svakom glatkom prefiksu
**3(V_B−Vcrit) ≤ D_k ≤ 6(V_B−Vcrit).**
Ovo je postojeći pomični odbitak, ne nova fizikalna disipacija. Također 0≤V_B−Vcrit≤a_k/3, a_k=A₂/(nu² k³).

## 2. N320 stvarni spektar

15 originalnih polja javno prihvaćene prve periodičke etape, SHA-256 ZIP 0607aac186e4c5ca20ace438048ebd4ce31320508b5e7c18b55f995fe3578c06, provjera SHA svakog polja. Prostorna sredina, rFFT kz>0 množitelj 2, fizička podrešetka (3,4,2), rho_max=105. ν=10^-8. Na zapisanim kontaktima Z=M, bez tvrdnje o kontinuiranoj monotonosti između čvorova. Toplinski i nonlinearni prijenos iz punih spektra, kvadratni donor preko paddinga 336 i rotacijskog oblika; test na izvornim Fourierovim modovima. Početak i T=0.06079715863:

| veličina | početak | kraj |
|---|---:|---:|
| k | 1.348250064e19 | 2.69650012837e19 |
| max razlučeni rho/k | 7.787872799e-18 | 3.893936399e-18 |
| nu² Vcrit | 364.050032 | 480.748064332642 |
| nu² (V_B−Vcrit) | 4.17357526883336e-110 | 2.33379775270533e-109 |
| nu² D_k | 2.50414516130001e-109 | 1.40027865162320e-108 |

nu² integral D_k dℓ = 5.37901777651392e-109 (Simpson u t), 5.37893151863819e-109 (Simpson u ℓ), trapezi 5.39388002775391e-109. Signed nonlinearni integral 116.698397722015; viskozna cijena 1.05943524292879e-5; neto 116.698387127663; krajnja razlika 116.698032332642. Omjer pomičnog kočenja i nelinearnog prijenosa 4.60933301700265e-111. Korekcija beta naspram rho za ove kontrakcije ima relativnu simboličku ogradu <5e-104, ispod float64 aritmetike. Ovo je uzorkovana procjena, ne intervalski certifikat. Vodeći red Spektralnih korekcija ima relativnu Taylorovu pogrešku <1e-50.

Početno je najviši *popunjeni* rho=5 (7 nenultih polumodova); 99% Vcrit na kraju je na rho≤15, 99.9999% na rho≤40. Efektivni omjer šeste spektralne potencije =2.8320e-19 → 3.60213e-19. Mehanizam je praktički neaktivan, ne zbog podljeva.

Dodatno za proizvoljnu Galerkinovu povijest s istim fiksnim cutoffom rho≤105 i energetskom nejednakošću vrijedi nu²D_k ≤ (4/3)(105 nu²/M)^6 sqrt(U0 M)=1.09234243856e-100 exp(-11 ell/2). Do prvog udvostručenja zato nu² integral D_k dℓ ≤1.94219064137e-101 i bez pretpostavke kontinuirane monotonosti Z. To je ograda fiksnog konačnog cutoffa, ne cijelog R³ spektra.

## 3. Egzaktno aktivan periodički svjedok (prostorna sredina)

Na torusu stranice 2π/q, q=0.1, odaberimo u=A(sin(qz), cos(qx), cos(qy)+sin(q(x+y))), A=2ν, ν=10^-8. To je 3D solenoidalno glatko početno polje s nultom srednjom brzinom. Puni tlak nije nula: -Δp=2A²q² cos(qz)cos(q(x+y)), p=(2A²/3)cos(qz)cos(q(x+y)). Nema umjetne sile. U prostornim sredinama U=2A², Z=5A²q²/2, A₂=7A²q⁴/2, P=<Δu,G>=A³q³/4. Neovisna cjelobrojna Fourierova konvolucija (koeficijenti 2u_hat i 4G_hat) daje U=8/4, Z/q²=10/4, A₂/q⁴=14/4 i P/q³=2/8 za A=1. Modalne kontrakcije <u_k,G_k> za rho²/q²=1 i 2 imaju brojnike +2 i -2 preko 8. Zbroj točno nula. Uključuje puni Lerayev tlak u stvarnoj lokalnoj NS evoluciji; P koristi ortogonalnost Δu i gradijenta tlaka.

k=Z/ν²=q, rho/k=1 ili sqrt(2), Z'=2(P−νA₂)>0, ell'=0.012ν. U grupama rho=q,sqrt(2)q modalne mase 3 A²/2,A²/2. Račun daje:
Vcrit=0.8828427124746192, V_B=1.1236896629477509, gap=0.24084695047313165, D_k=1.0283135223143691.
Nelinearni unos 4.44125150987609e-10; viskozna cijena 3.1423180206100855e-10; pomični debit D_k ell'=1.2339762267772435e-10 (27.7844257% nelinearnog unosa). Puni V_B'≈+6.49572624887608e-12, dakle aktivan odbitak nije nametnuta monotonost. Strog rast Z pri t=0 i kontinuitet jamče nenulti kratki interval stvarnog rekordnog rasta. Ovdje nije integrirana nova duga simulacija.

**Ne prenositi brojke na R³.** Za isto polje s Lebesgueovim integralom na torusu, Z se množi volumenom (2π/q)^3 i time k; rho/k i normalizirana a nisu iste vrijednosti.

## 4. R³: visoki omjer kao masa nasuprot aktivnom rekordu

Za stvarni rastući rekord k=Z/ν², a=ν⁴A₂/Z³. Iz Betchov + Hausdorff–Young ograde iz CLOCK_GAP.md, |P|≤(ZA₂)^(3/4)/(16 sqrt(pi)), slijedi νA₂≤P ⇒ a≤1/(65536 pi²)=1.54603856876e-6. S vjerojatnosnom enstrofijskom mjerom dμ=rho²|u_hat|² dξ/Z, Eμ[(rho/k)²]=a. Posebno RMS≤0.001243397993, μ{rho/k≥1}≤1.54604e-6. Za band rho/k≥r0 vrijedi μ≤a/r0². Nije isključen rijedak rep s visokim rho/k; zadana velika masa u tom sektoru ne može se pripisati rastućem R³ rekordu.

Jedno eksplicitno cijelo-prostorno polje s velikom tipičnom rho/k: u=A(-y,x,0) exp(-|x|²/2), A=ν sqrt[2/(5 pi^(3/2))]. To je Schwartz, div u=0, U=A² pi^(3/2), Z=(5/2)U=ν², A₂=(7/2)Z, k=1. G=-A²(x,y,0)exp(-|x|²), tlak nenult, Δu je azimutalan pa P=0. Zato Z'<0, ell'=0 na početku, pa je D_k velik ali *pomični* trošak ne djeluje tada. Unitarnom Fourierovom transformacijom radijalna mjera proporcionalna rho⁴ exp(-rho²) dρ; Vcrit=16/(15 sqrt(pi))≈0.60180222245, gap≈0.91727660929 i D_k≈3.24245144480 (jednodim. Simpson, nije interval certifikat). a=3.5. Ovaj primjer ilustrira zašto sama vrijednost D_k nije isto što i rad D_k dℓ.

### Mali rep na stvarnom rastućem R³ rekordu

Postoji kompaktno glatko bezdivergentno bazno u_b s P_b−νA₂,b>0. Uzeti kompaktno curl-odsječenu periodičku P>0 konfiguraciju iz §3 (kubični integral na širokom volumenu čuva pozitivan predznak; rubne derivacije nižeg reda), zatim amplitudu dovoljno veliku. Označimo Z_b i k_b=Z_b/ν², d_b=ν³(P_b−νA₂,b)/Z_b³>0.

Dodajmo na prostorno disjunktnom nosaču curl vala χ((x−x_R)/R) cos(k_b(x₁−x_R,1)) e_z, s χ glatkom kompaktno podržanom. Normalizirati amplitudu tako da Z_h=ε Z_b, 0<ε<d_b/4. Kako R→∞, njegova radijalna enstrofijska mjera koncentrira se na rho=k_b (Fourierov omotač skuplja se oko ±k_b e₁), A₂,h/Z_h→k_b². Amplituda i ||∇u_h||_∞ su O(R^(-3/2)) za fiksni ε,k_b, pa P_h→0 po Betchovljevu integralu i ||∇u_h||_2 fiksnom. Z,A₂,P aditivni su zbog disjunktnih nosača. Stoga za dovoljno veliki R ukupno P−νA₂>0, k=(1+ε)k_b. Puni lokalni NS daje stvarni rastući rekord u kratkom vremenu; tlak se rješava globalno, nije zanemaren.

U sve užem prstenu oko k_b bazna enstrofijska masa teži nuli po apsolutnoj neprekidnosti Lebesgueova integrala, a križna masa s valnim paketom nestaje Cauchyjem. Na pravom rastućem rekordu tako postoji rep mase približno ε/(1+ε) s rho/k≈1/(1+ε). Njegov doprinos D_k teži najmanje
ε/(1+ε)^3 [1−(1+(1+ε)^(-3))^(-4/3)] > 0.
Puni pomični debit je pozitivan kroz dovoljno kratku lokalnu evoluciju. To je egzaktna konstrukcija različitih početnih polja i asimptotska frekvencijska ocjena, ne jedna beskonačna regenerirajuća putanja. Ne daje kumulativnu gornju ogradu.

Na rekordima D_k≤a, pa integral D_k dℓ≤ integral a dℓ (isti rad iz INCREMENTS (19)). D_k≥(a/2)[1−(1+(a/2)^(3/2))^(-4/3)] dijeljenjem μ na (rho/k)²<a/2 i komplement. Na rekordima D_k≥c a^(5/2)≥c' d^(10/3), d=p_*−a>0. Po Hölderu na dovršenoj etapi ∫ D_k dℓ≥c'' B_j^(-10/3). Zato bi stroga apsorpcija θ<1 iz 4.0 prisilila konačan broj K-brzih etapa za svaki fiksni K, dok θ=1 na neograničenim prvim dosezima već kontrolira kritični V_B. Potrebna kumulativna nejednakost nije dokazana; ne trošiti odbitak ponovno.

## 5. MIX — što znamo i što još nije dostupno

Izvorni novi Codexov zaključani MIX zapis još nije bio na mainu pri auditu. Ne tvrdimo koja je varijabla uzrokovala promašaj. Neovisno je reproduciran egzaktni fazni par iz 4.0: iste modalne E i E', isti Z' ali Z''=-1.519942020933 i +5.480057979067, razlika točno 7 (konvekcijska razlika +13, tlačna -6, viskozna 0).

Povijesna MIX arhiva: research/navier_stokes/teorija_polja/evidence/NS-LOW-BAND-DEBIT01/morning-drnas/MOBILE-MIX-ENERGY-PANEL/. N96 seed1601 perturb1 ν=.02 i N128 dt/2; N160 ν=.004 drugi fluid. Kod starog N96 pri t=1.02041475 native MAC H=P−D=-.010366714, rekonstruirana PDE tangenta +.002511342 (polovična enstrofija). To je različitost tangente/rezolucije, ne novi MIX forecast. Na ranijem t=.04228 do vrha uz N96: energijski gubitak naspram topline +22.56%, D_end/D_heat=4.8280. Čuvati stvarni neuspjeh.

Egzaktne evolucijske jednadžbe za dijagnozu: T_k=2 Re <u_hat_k,N_hat_k>, E_k'=T_k−2νrho² E_k; T_k'=2 Re[<v_hat_k,N_hat_k>+<u_hat_k,(DN[u]v)_k>]. Faze/polarizacije i quarticna sprega nisu u samoj energiji i stopi. P'=∫[ω·S²ω−ω·(Hess p)ω+ν ω·(ΔS)ω+2ν ω·S Δω], iz materijalne evolucije. Ne zbrajati ove rastave kao dodatne budžete.

Za stvarni lock potrebni su seed/koeficijenti, ν, mreža/maska, korak, t0, zaključani polinom i koeficijenti, u_hat(t0), te ista povijest do .4 ili deterministički izvorni t=0. Z'=2<Lu,v>, Z''=2[<Lv,v>+<Lu,J>], Z'''=2[3<Lv,J>+<Lu,J_t>] s J=v_t. Više vremenske derivacije rekurzijom u^(m+1)=Σ binom(m,r) B(u^(r),u^(m-r))−ν L u^(m). B=-P(a·∇b). Z za instantanu kontinuumsku derivaciju bandlimited polja računa se bez internog reza, s paddingom svih proizvedenih modova; za stvarnu Galerkinovu putanju zadržati isti rez i prijaviti razliku.

Ako zaključani prediktor ima točne prve koeficijente, prvi neobuhvaćeni derivacijski član može biti samo Taylorov ostatak, a ne jedinstvena izostavljena varijabla. Za linearni Y=Z'/2 ostatak je ∫_(t0)^t(t−s)Y''(s)ds. Tlak i deformaciju, T_k i T'_k, stvarne trijade s fazama, te toplinski stari/novi dio od t=0 mjeriti na istim vremenima, bez resetiranja. Tek tada smije se odrediti prvi nesklad.

## 6. Nova slijepa prognoza — zasebna numerička provjera

Seed 20261229, 8 parova div-free Fourierovih modova, ν=0.00100213991937 iz isključivo početnog P/(4A₂), U0=1 periodička sredina, bez naknadnog podešavanja. Primarni polinom Z' stupnja 4, T=.6, **prije numeričke evolucije zaključani SHA256 4226f3ccfbb7c96721ca59dc16ef5b37ae90aad553626878c3e592d9875e1703**. Egzaktna Gaussian-racionalna konvolucija provjerila je Z derivacije redova 0–5, ne samo FFT. Nema rigorozne Taylorove ograde ostatka.

Četiri pune 3D periodičke Galerkinove evolucije N24 dt .002/.001, N36 i N48 dt .001. Predviđeno nema silaznog preokreta do .6; sva četiri numerička zapisa to potvrđuju. Na N48 Z=.6 2.53612199515641 prema predviđenih 2.53513849393432, relativna pogreška .0387797%; Z'=1.01413177023016 prema 1.00443878120109, .95579%. Puni tlak rms .2892783, Poisson/Leray 7.59e-16, stretching P=.51912093519, νA₂=.01205505008, direct vorticity/strain defect 8.22e-15, div rms 4.88e-16. Vremenska H² kontrola N24=4.63e-11, N24/N36=0.00475850, N36/N48=.000194122 na .6. Na .3 viši par još H²≈5.68e-7, od .4 više ne prolazi. **Strogi prostorni FAIL zadržan**, nikakav dokaz kontinuumske regularnosti ili prognoziranog preokreta izvan horizonta.

Reprodukcija: \`python blind_forecast.py\` ispisuje zaključane podatke; \`python blind_forecast.py evolve\` ponovno provjerava hash prije ikakve evolucije. \`python blind_rational.py\` reproducira racionalne početne derivacije. \`python audit_n320_spectral.py N320-primary.zip\` koristi izvorni javni ZIP. Puna tablica i lock su priloženi. Nema uspjeha koji bi zatvorio univerzalnu kumulativnu cijenu.
