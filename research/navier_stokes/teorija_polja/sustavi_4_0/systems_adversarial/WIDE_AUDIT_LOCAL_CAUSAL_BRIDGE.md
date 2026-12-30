# Široki audit: zaustaviti dokazne petlje, povezati lokalnu dinamiku s globalnom cijenom

30.12.2026. Referentni main 72e7545320ee9ae0bf6c0581d4fd0b7866368648. **GLOBAL REGULARITY — OPEN.** Novi izvod dolje je identitet i nužan uvjet na glatkom prefiksu, ne bezuvjetna ograda ili dokaz novosti u literaturi. Bez nove rezerve; ¾D₃ netaknuto.

## 1. Gdje se vrtimo u krug

Pregledani aktualni README, niz JOINT_BASIN → CORE_VARIANCE_REGENERATION_AUDIT → FRESH_DUHAMEL_REGENERATION_BOUND → MODEWISE_DUHAMEL_OVERLAP, stariji materijalni radovi (FIELD-PAIR-DEFORMATION, MATERIAL-AFFINE-RENEWAL03, MATERIAL-TENSOR-MEMORY05, MATERIAL-DEFORMATION-ACTION12) i CORE-VORTEX-LIFETIME-STOPPED-DIFFUSION-CRITERION / LOCAL-OCCUPATION-AUDIT. Pretražena stabla glavnih grupa teorija_polja i ns_sat_optimal_recharge; ovo nije audit svake datoteke.

* Stvarni napredak: veći dovoljni sigurni bazeni, stroga trijadna geometrija, egzaktna radijalna disipacija i zatvoreni stari/nisko-frekvencijski sektori. Kontraprimjeri lokalnim predznacima korisni su, moraju ostati.
* Petlja: pohrana → derivacija sile → viši potpisani rad → nova pohrana → novi ostatak. U najnovijem obliku ostaje isti kritični problem: svježi kubični rad tri stvarna izvora uz postojeće kočenje. Tro-vremenski kernel je egzaktan, ali sam po sebi nije gornja ograda te kontrakcije.
* Egzaktni identitet ne daje automatski predznak; konačan integrirani subkritični trošak ne daje uniformnu kontrolu koncentracije. Jednostavna provjera skaliranja: za u_lambda(x,t)=lambda u(lambda x,lambda² t), ν fiksan, U se množi lambda^-1, Z lambda, C=||Λ^(1/2)u||² i Q=UZ ostaju isti. N_lambda=lambda³ N(lambda x,lambda²t). Stoga integral ||Λ^(-3/2)N||² dt mijenja se faktorom lambda^-2, a kritična neto bilanca log H iz posljednjeg izvoda skalno je invarijantna (uključujući odgovarajuće normalizirane rezove i toplinske dobi). Isto skaliranje ne proizvodi singularnost iz regularnog rješenja. Ali ne može postojati univerzalna mala kritična bilanca samo zato što je integral negativne norme sile malen. Dodatni skalno invarijantan podatak ili prostorno-vremenska kompatibilnost nužni su za takav argument. Podatkovno ovisne ograde mogu izbjeći taj kontratest; nisu time dokazane.
* Granica starih materijalnih rezultata: konačna L² akcija log-deformacije gotovo svugdje ne kontrolira iznimne koncentrirajuće skupove; konačna cijena na fiksnoj prostornoj skali nije cijena na svim manjim skalama. Prijašnji zaustavljeni difuzijski kriterij je već uveden, a nije zatvoren. Ne predlagati ga kao potpuno novu teoriju.

## 2. Druga perspektiva: lokalna povratna veza s istom energijom

Glatki neforsirani solenoidalni NS na R³, ν>0, na proizvoljnom kompaktnom glatkom prefiksu, uz dovoljan pad u beskonačnosti i ograničene potrebne derivacije. Na T³ isti identiteti uz dosljednu prostornu mjeru, ne iste numeričke Sobolevljeve konstante.

Neka je w=|ω|, ω=curl u, S=sym ∇u, ξ=ω/w, q=ξ·Sξ−ν|∇ξ|² na w>0. L=∂t+u·∇−νΔ, Lw=qw. Kao u prethodnom CORE stopped-diffusion izvodu, na punom rekordu od M(s)=m>0 do prvog M(t)=2m, krenuti unatrag iz x s w(x,t)>m:
  
    dX_r = −u(t−r,X_r) dr + sqrt(2ν) dB_r,
    τ = min(t−s, prvi izlaz iz w(t−r,X_r)>m).
  
Na rubu w=m. Za θ=(w(x,t)−m)/m∈(0,1] egzaktno vrijedi
    θ = E ∫_0^τ q(t−r,X_r) w(t−r,X_r)/m dr.
Stoga θ/2 ≤ E∫ q_+ dr. S je simetričan i bez traga, pa ||S||op²≤(2/3)|S|_F²≤(2/3)|∇u|_F².

**Prijenos na tlak, brzinu i stvarnu viskoznu cijenu.** Definirati vektorski proces
    M_r = u(t−r,X_r) − ∫_0^r ∇p(t−h,X_h) dh,    0≤r≤τ.
Ito i puna NS jednadžba daju dM_r=√(2ν)∇u(t−r,X_r)dB_r. Tlačni integral se NE izostavlja, ne zamjenjuje konstantnim tlakom, niti se dodaje umjetna sila. Brownovo gibanje je egzaktni prikaz viskoznosti, ne nova fizikalna hipoteza o slučajnom vanjskom forsiranju.

Na ovom glatkom prefiksu zaustavljeni martingal je kvadratno integrabilan. Definirati
    a(x)=E τ,
    b(x)=E|M_τ−u(t,x)|²=2ν E∫_0^τ |∇u(t−r,X_r)|_F² dr.
Puna tlačno korigirana promjena brzine ima sredinu nula. Cauchy–Schwarz na produktnoj mjeri dP dr restricted to r<τ daje
    θ/2 ≤ sqrt((2/3) a(x) b(x)/(2ν)).
Dakle egzaktni **nužni** uvjet:
    a(x)b(x)/ν ≥ 3θ²/4.
Na maksimumu potpunog udvostručenja desna strana je 3/4. Ovo je dimenzijski i NS skalno invarijantno. Negativna kutna reakcija već sadržana u q; ovdje smo je samo zanemarili u gornjoj nejednakosti, ne knjižimo je drugi put.

Budući da je drift solenoidalni, prostorna Lebesgueova mjera je sačuvana ne-zaustavljenim tranzicijskim operatorom (Tonelli i pozitivnost); zaustavljanje može samo smanjiti nenegativni integral. Za F ⊂ {w(t,x)≥(1+θ0)m}, 0<θ0≤1, slijedi
    ∫_F b(x) dx ≤ 2ν∫_s^t Z(r)dr=U(s)−U(t),
    (3νθ0²/4) ∫_F 1/a(x) dx ≤ U(s)−U(t),
    (3νθ0²/4) |F|/(t−s) ≤ U(s)−U(t).
Prva cijena je ista kinetička disipacija, ne nova neovisna rezerva. Sumiranje po disjunktnim punim rekordima daje
    ∑_j ∫_{F_j} 1/a_j(x) dx ≤ 4U(0)/(3νθ0²).
Nema neograničenog preklapanja. Za pojedinačan maksimum prostorna mjera može biti nula: **ne smije se zaključiti** donja ograda volumena ili univerzalni gornji b iz cijene integrirane po x.

Kritična prepreka: ako su r_j~sqrt(ν/m_j), trajanja ~1/m_j i volumen ~r_j³, cijena reda ν² r_j može biti sumabilna kod m_j=2^jm_0. Ovo je skalni model cijene, NE NS putanja ili kontraprimjer globalnoj regularnosti. Otvoreno je može li ista fizikalna putanja ostvariti takav prijenos iz jedne sve manje prostorne zone u drugu, uz puni tlak, deformaciju i difuziju.

## 3. Zajednička povijest dvaju prostornih položaja

Za dva početna položaja x,y koristiti istu Brownovu putanju u prethodnom backward procesu (bez zaustavljanja ili sa zajedničkim stopom σ=min(τ_x,τ_y)). Razlika martingala ima egzaktno:
    E| (M^x_σ−M^y_σ)−(u(t,x)−u(t,y)) |²
      = 2ν E∫_0^σ |∇u(t−r,X^x_r)−∇u(t−r,X^y_r)|_F² dr.
Zadržava se razlika oba tlačna integrala. S istom bukom nema umjetnog nezavisnog šuma u razmaku čestica. Pratiti stvarni razmak, deformaciju i razlike gradijenata, ne zamjenjivati ih produktima neovisnih globalnih normi. To je lokalna veza s našom prostornom Gram i spektralnom varijancom; prijenos na kritičnu kumulativnu ogradu još nije izveden. Integriranje po parovima s težinom |x−y|^-4 (H^(1/2) polunorma u R³) zahtijeva pravu deformiranu metriku, rubove i kontrolu multiplicitetâ. Ne tretirati sve parove kao neovisni energetski trošak.

Srodni klasični okvir: [Constantin–Iyer, stochastic Lagrangian representation](https://arxiv.org/abs/math/0511067), [Eyink, stochastic Lagrangian dynamics of vorticity](https://arxiv.org/abs/1912.06677). Ovdje je izravni Ito izvod, ne tvrdnja da su njihove reprezentacije nove ili da daju globalnu regularnost.

## 4. Široki istraživački prioriteti

1. **Lokalizirana kritična cijena, ne nova globalna pohrana.** Na istoj putanji povezati zaustavljenu okupaciju, tlačno korigiranu varijancu i prostornu koncentraciju sa skalno invarijantnim lokalnim kriterijem. Npr. pri ν=1 Caffarelli–Kohn–Nirenbergov kriterij malog skaliranog integralnog gradijenta; za fiksni ν fizikalna normalizacija je (νr)^−1 ∫_{t−r²/ν}^t ∫_{B(x,r)} |∇u|². Njihova lokalna teorema ima vlastite hipoteze (suitable weak solution) i apsolutni mali prag. Konačna globalna energija nije dokaz lokalne malosti na svim skalama. Izvor: https://doi.org/10.1002/cpa.3160350604.
2. **Prostorna genealogija visokih područja.** Ne samo u kojem pojasu nastaje energija nego gdje se stvarno nalaze primatelji; mogu li se jezgre predavati između različitih čestica? Zajedničke putanje, ne pojedinačna lokalna maksimuma; pratiti stvarnu kompresiju, širenje, tlak bliskog/dalekog polja, svježe vrtložne veze i prelazak među područjima. Raniji deterministički tracer i afini materijalni model to ne pokrivaju sve do proizvoljno malih skala.
3. **Kritični kandidat kao cijela evolucija.** Ako globalne ograde ne mogu zatvoriti rep, reskalirati slijed stvarnih prostor-vremenskih koncentracija jedne putanje, zadržati puni tlak i pokušati izvesti kompaktni ne-nulti granični profil. Zabranjeno pretpostaviti potrebnu kompaktnost, tip I, konačnu kritičnu normu ili nemogućnost antičkog rješenja bez provjere. Poznati jaki kriterij Escauriaza–Seregin–Šverák služi kao cilj, ne besplatan dokaz: https://www.mathnet.ru/eng/rm609.
4. **Zaustaviti eskalaciju derivacija ako nema nove informacije.** Ne trošiti vrijeme na novu oznaku ostatka, viši jet ili finiji fit samo zato što prethodni nije zatvoren. Svaki novi korak mora dokazati skalno kritičnu cijenu, stvarno poništenje s postojećim kočenjem, ili precizan kontraprimjer pretpostavci. Fizički prenosivost i kompatibilnost u prostoru/vremenu, ne samo momenti.

## 5. NEMESIS/CORE konkretan sljedeći gate (bez novih simulacijskih kampanja)

Najprije na postojećim prihvaćenim punim arhivima ustanoviti postoje li potpuna maximum-vorticity udvostručenja (Z udvostručenje nije isto). Na istom izvornom t=0, bez resetiranja. Iz rekonstruiranih polja i iste ν riješiti dva pomoćna problema L a=1, L b=2ν|∇u|² u {w>m} sa nulom na ulaznoj/paraboličkoj granici w=m i na s. Time se zaustavljene očekivane veličine računaju deterministički, ne zahtijevaju Monte Carlo. Uz to izračunati q i riješiti L c=qw/m s nulom na istim rubovima; c=(w−m)/m na pravoj NS putanji, kod Galerkinova zapisa zadržati stvarni projekcijski defekt. Provjeriti a b/ν≥3θ²/4, procjenu iznad F, neto energiju i kretanje zone. Posebno provjeriti ovisnost o razlučivosti, vremenskom uzorkovanju, interpolaciji, granici kretajućeg područja i punom tlaku, uključiti cenzurirana razdoblja. Ako podaci nisu dovoljni, označiti taj gate kao OPEN. Ne tvrditi da se test izveo samo zato što je protokol zapisan.

**Rezultat audita:** glavna rupa je lokalna, skalno kritična kompatibilnost regeneracije. Stari globalni toplinski identiteti ostaju valjani, ali ne nametnuti novim varijablama isti otvoreni problem. Nema novog DNS-a u ovom auditu. Izvod sekcije 2–3 na glatkom prefiksu je egzaktan; potrebno neovisno auditirati konstante i granice. Univerzalna ograda OPEN.
