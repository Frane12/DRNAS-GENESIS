# Jedan račun obnove: materijalni i troosni spektralni tenzor

FIZIKA FIRST. Base aeba5deaa6ccfff909e8587cd3e8f376615f1e94 i CORE HANDOVER 0.43.0. Global regularity OPEN; ¾D₃ netaknuto.

## Analitički most prema `HANDOVER_THEOREM.md` (PASS na glatkim prefiksima ℝ³)

Neka je w=ω, v=U(b,a)w(a) stvarni pasivni advektivno-difuzijski povrat na istom fluidu (bez drugog NS rješenja). Tada F=w(b)−v, ||F||₁ ≤ √2∫_a^b Z. U je kontrakcija u L∞, iako w(a) ne mora biti L¹; Duhamelov F jest L¹. Definiramo porodicu glatkih troosnih sektora pomoću jednog jednodimenzionalnog normaliziranog glatkog low-pass multiplikatora φ sa Schwartzovom jezgrom k, φ(0)=1. K_i^κ je konvolucija po i-toj osi sa κ k(κx_i), Q_i^κ=I−K_i^κ. Svi komutiraju i za 8 binarnih sektora P_σ=∏_i (K_i ili Q_i) vrijedi ΣP_σ=I. To nisu ortogonalni oštri spektralni rezovi. Svaki je konvolucija konačne potpisane mjere s TV≤b_σ=||k||₁^{3−|σ|}(1+||k||₁)^{|σ|}, neovisno o κ. Dopustivi su različiti pragovi po osima i po disjunktnim intervalima.

Sada W=(P_σω(b))_σ, V=(P_σ v)_σ su 24-komponentni vektori. Za svaku izlaznu materijalnu oznaku χ_l≥0, Σχ_l=1, uvedimo puni blok Gram

    J_l(W)=1/2 ∫χ_l W⊗W, s blokom (σ,τ) = 1/2 ∫χ_l (P_σω)⊗(P_τω).

Sadržani su svi križni blokovi, ne samo 8 pozitivnih dijagonalnih tenzora. Ako B₂=(Σ b_σ²)^{1/2}, B₁=Σ b_σ, onda

    ||W−V||_{L¹(ℝ³;ℝ²⁴)}≤B₁||w−v||₁,
    ||W||∞+||V||∞≤B₂ (||w(b)||∞+||w(a)||∞)=B₂ M.

Razlaganje W⊗W−V⊗V=(W−V)⊗W+V⊗(W−V), nuklearna norma tenzorskog produkta = produkt normi, i pozitivna potpuna particija daju

    (2/(B₁ B₂ M)) Σ_l ||J_l(W)−J_l(V)||_* ≤ ||F||₁.

Prema tome suma lijevih strana po svakom nizu disjunktnih prijelaza je ≤(E(0)−E(T))/(√2 ν), TO JE ISTI RAČUN kao (1) iz HANDOVER_THEOREM, ne nova energija. Nulti M daje nulu. Za svaku zonu fiksna kontrakcija blokova vraća lokalni ω Gram, uključujući konstrukciju i poništavanje različitih skala. Kontrakcija u smjerovima brzine/vrtložnosti ne određuje smjer valnog broja. Izbor testova ne smije potrošiti istu cijenu više puta. Za oštre Fourierove projektore korištene u numerici ne tvrdimo ovu uniformnu L¹ ogradu; njihov konačni Gram saldo ostaje egzaktan, a za analitiku je potreban glatki rez (ili drugi dokaz).

## Granica

Ako J_J razlika raste barem cR_j prema pasivnom stanju u svakom rekordu, normalizacija M_j reda R_j²/ν³ i dalje dopušta summu reda Σν³/R_j. Isto ograničenje kao prije: treba neovisna nužna cijena regeneracije, ili dokaz nesumabilnog manjka, ne još jedan identitet log 2 ili ponovno trošenje ¾D₃. Normalizirana troosna spektralna udaljenost sama je kinematička i ne daje trošak energije. Na punoj 3DNS mogu postojati različite sekvence orijentacije, amplituda i frekvencija.

## Numerička provjera na K5 (periodička, ne ℝ³)

Izravno otvaramo HASH-provjerene spremljene čvorove iz handover (ni novi NS tok ni reset) na 80³/112³ i dodatnim 144³ čvorovima. Iste 4096 Soboljeve materijalne oznake iz početne kocke: C=jezgra, N=neposredna okolina, O=cube-complement (nije ostatak cijele kutije). Pozitivne težine. U globalnoj spektralnoj bilanci koristimo svih 8 disjunktnih oštrih sektora na svakom κ=4,8,12. Fine znači barem jedna koordinata |k_i|≥κ. Zasebno brzinski energijski tenzor, vorticity Gram i njihovi stvarni izvodi. U materijalnom računu L=P_000ω i H=ω−L; izveden puni Gram L/H/križ. D_L=∂tL+u·∇L na istim česticama, D_H=Dω−D_L; ovo zadržava komutator, ne pretpostavlja da se projektor i advekcija komutiraju. Na kubičnoj kvadraturi ne izjednačavamo O s globalnim ostatkom. Korištena je 6-točkasta interpolacija po osi iz native handover/particles.py. Projekcija, kvadratura i rep ostaju odvojeni. Tlak je puni operator u istom RHS-u: tlak u globalnome tragu energije po sektoru nula, nipošto ne znači odsutnost tlačne promjene raspodjele među komponentama. U lokalnom w računu tlak djeluje preko S i njegove povijesti, ne kao drugi član produkcije M'.

Intervali [0,.275] i [.275,.5] su disjunktni po spremljenim čvorovima. Na 112³/144³ obuhvaćaju dva prva praga Z=2Z0 i Z=4Z0; prijelazi su unutar koraka, nisu egzaktno pogođeni. Na 80³ drugi interval završava ispod drugog praga. Na 144 odabrani čvorovi služe prvenstveno za prostornu kontrolu krajnjih stanja, ne za strogu kvadraturu integrala. Račun ne mjeri J_l(W)−J_l(V) iz prve sekcije, jer pasivni V nije rekonstruiran za ove sektore; mjeri stvarne lokalne križne promjene i globalni E transfer. Analitički most je uvjet za buduću provjeru pasivne obnove, ne dokaz da ova numerika verificira gornju ogradu.

## Rezultati — isti čvorovi kroz predaju, κ=8

| N | ΔC_jezgra, I₁ | ΔC_okolina, I₁ | ΔC_jezgra, I₂ | ΔC_okolina, I₂ | ΔE fine I₁ | ΔE fine I₂ |
|---|---:|---:|---:|---:|---:|---:|
| 80 | −.0922533 | +.1815176 | +.0104989 | −.2214318 | .00833552 | .03426378 |
| 112 | −.0908362 | +.1784718 | +.0104043 | −.3165912 | .00833574 | .03431743 |
| 144 | −.0906234 | +.1794131 | +.0112287 | −.3566904 | .00833572 | .03432385 |

I₁=[0,.275], I₂=[.275,.5]. Na 144³ Z/Z0 završava 4.02315050; 112³ 4.00808218; 80³ 3.94579830. Za 144³, materijalna neto promjena M u C,N,O_cube je (−.569495,+1.223485,+4.830155) na I₁, pa (−.112208,+.593029,+8.519481) na I₂. U oba intervala ista početna jezgra slabi unatoč globalnom rastu, dok znak promjene križnog člana prelazi iz minusa u plus. Okolina prelazi iz plusa u minus u križnom članu, unatoč neto dobitku ukupne M. Brojka druge promjene u okolini još se osjetno mijenja između mreža, REFINE amplitude, PASS kvalitativni predznak u sve tri kontrole. Nije dopušteno tu promjenu nazvati izravnim prijenosom enstrofije C→N.

Na 144³ visokofrekvencijski Z raste 0→1.105650→8.202861; pragovi κ su fiksni, ne odabiremo novi rez prema budućem rekordu. Globalna fina E raste više od 4× brže u smislu ukupnog prirasta u I₂ od I₁ (trajanja nisu jednaka). Normalizirana zajednička Hellingerova udaljenost 8 sektora × 3 smjera brzine raste na .129681 pa .174103 rad po intervalima. To su endpoint udaljenosti, ne integrirana cijena rada. Na 112³ tri eig kumulativnog advektivnog dotoka κ8 za I₁ su (−.000249823,+.003446020,+.005153364); I₂ (+.000142090,+.015179174,+.019166700). Fini neto rast ne zahtijeva rast advektivnog dotoka u svim smjerovima. Pozitivnost na I₂ je potvrđena i 80³, ali 144³ integrali su rijetko uzorkovani, REFINE kvadrature. κ4 ima jedan negativan smjer na oba intervala; κ12 ima pozitivan dotok po sva tri smjera, no miješani lokalni član jezgre pada na oba. Drugim riječima znakovi ovise i o skali. Svi pragovi su odvojeni, ne zbrajaju se.

Na istim K5-80 čvorovima preuzeti izvorni CORE transportirani tlačni kanal C→N→C na .25→.5 daje Simpson s težinom (.5−t): stari bliski −.43267537, stari daleki −.06440801, svježi bliski +.02255812, svježi daleki −.00303219. Zbroj −.47755745. To je SEPARATAN povrat u DP; ne pribrajamo ga križnoj enstrofiji. Stara kočnica je negativna premda se lokalni križni C član djelomično oporavlja. Ovo je koegzistencija reakcija iste putanje, ne atribucija uzroka. 112/144 tlačni povrat treba čekati iz zasebnog handover audita; ovaj zapis ih ne proglašava gotovima.

Točno 21+21+8=50 hash-provjerenih punih polja. Maks. lokalni tenzorski zbroj ≤3.29e−14, derivacijski zbroj ≤1.07e−13, globalna E RHS zatvaranja ≤1.09e−15. Na 112³ krajnji kontra Simpsonov lokalni defekt κ8 za I₂ ≈.01564, globalni ≤6.34e−6. Stoga predznaci promjene križnog člana potječu iz krajnjih stanja, a ne certificiranog integrala. Na 144³ rijetke točke nisu korištene za potvrdu integrala. Diskretna dijagnostika ne potvrđuje kontinuumsku globalnu ogradu.

## Reprodukcija

`k5_handover_cascade.py` koristi native `particles.gather`, `pressure.zones`, `Mesh/Stage`. DRNAS_REPO=/path/to/repo python k5_handover_cascade.py path/to/pokusi/ns-research/handover/K5-80 K5_80.json; isto za 112; za 144 dodati `--indices 0 2 7 10 11 14 19 20`. `analyze_k5.py` i `plot_k5.py` daju sažetak i graf. Sirovi podaci u k5_joint_cascade_all.json.gz. Analitički most ide uz (1), ne dodatno trošenje. Puna regularnost OPEN.
