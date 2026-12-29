# DRNAS — nemonotona reakcija na perturbaciju (29.12.2026)

**Egzaktne bilance na glatkim prefiksima, analitički periodički svjedok, numerički 3D Galerkinov test. Globalna regularnost OTVORENA.**

## Zajednički zakon za proizvoljan par

Neka su u i v dva solenoidalna glatka rješenja istog neforsiranog NS operatora, uz istu ν, periodička ili s dovoljno opadanja na R³. Pišemo L = −Δ, N(a) = −Π[(a·∇)a], F(a)=N(a)−νLa. Skalarni produkt je realni L². Stavimo

- m = (u+v)/2, h = v−u, H = ‖h‖²/2.
- S(m) = (∇m+∇mᵀ)/2, Ω(m) = (∇m−∇mᵀ)/2, konvencija ∇mᵢⱼ=∂ⱼmᵢ.
- A = νLh+Π[S(m)h], K = Π[(m·∇)h+Ω(m)h].

Kvadratna polarizacija daje točno m_t = F(m)+N(h)/4 i h_t = −A−K. Inkompresibilnost i antisimetrija daju ⟨h,K⟩=0.

H' = −⟨h,A⟩ = −ν‖∇h‖² − ⟨h,S(m)h⟩.

Deriviraj, koristeći samoadjungiranost L i Π S(m) na solenoidalnom prostoru:

H'' = 2‖A‖² + 2⟨K,A⟩ − ⟨h,S(m_t)h⟩.

Integracija po dijelovima uz ∇·h=0 daje ⟨h,S(b)h⟩=⟨b,N(h)⟩ za solenoidalni b. Stoga

**H'' = 2‖A‖² + 2⟨K,A⟩ + ν⟨Lm,N(h)⟩ − ⟨N(m),N(h)⟩ − ‖N(h)‖²/4.**

Zadnji član je egzaktno nepozitivan povrat perturbacije kroz srednje polje; nije nova disipacija, ne troši D₃ i nije tvrdnja o negativnom ukupnom H''. Štoviše za malu perturbaciju h reda ε, taj je član reda ε⁴; ne može objašnjavati sav linearizirani odziv. K i m_t ostaju zajedno, s punim Lerayevim tlakom. Nije potrebno dijeliti s H i formula vrijedi kroz nule. Ako H>0, potpisana logaritamska stopa g=H'/(2H) ima g'=H''/(2H)−2g². Za bilo koji interval sve njegove obrte određuje cijela zajednička bilanca, ne samo taj negativni član.

H je udaljenost između dvaju stvarnih evolucija, nije nova energetska rezerva pojedinog fluida. Ova jednadžba ne dokazuje ni univerzalni obrat ni globalnu regularnost.

## Egzaktan svjedok nemonotonosti uz nulti srednji tok

Na T³=(R/2πZ)³, uz volumenski srednji L², ν=1, A₀=10, ε=0.1, uzmemo
u=(f₀(y,t),0,0), f₀=A₀ e^(−t) sin y.
v=(fε(y,z,t), ε g(z,t),0), g=e^(−t)sin z,
fε(0)=f₀(0)=A₀ sin y i
∂ₜ fε+εg ∂ᵧfε=Δfε.

To su egzaktna rješenja punog NS (ne nametnuta skalarska povijest): ∇·v=0; konvekcija je (εg ∂ᵧfε,0,0), divergencija konvekcije nula, pa tlak može biti konstanta. Oba polja imaju nulti srednji tok i ista je ν. Jednadžba fε je linearna glatka advekcija-difuzija s poznatim g.

H(0)=ε²/4, H'(0)=−ε²/2<0. Za f₁=−A₀ t e^(−2t)sin z cos y i r=fε−f₀−ε f₁ vrijedi
rₜ+εg rᵧ−Δr=−ε²g (f₁)ᵧ, r(0)=0.
Energijska kontrakcija daje
‖r(t)‖₂≤ε²∫₀ᵗ ‖g(f₁)ᵧ‖₂ ds≤ε²A₀ t²/4
(jer ‖g‖∞≤1, ‖(f₁)ᵧ‖₂≤A₀s/2).
Egzaktna tangenta h/ε ima normu do ostatka:
L(t)² = e^(−2t)/2 + A₀²t²e^(−4t)/4.
Trokutna nejednakost daje, kad je L(t)>ε A₀t²/4,
H(t)/H(0) ≥ 2(L(t)−ε A₀t²/4)².
Na t=1/4 to je 1.69807609...>1. Po Poincaréu oba stvarna polja opadaju u L² prema nuli pri t→∞, dakle i H→0. Početni pad, naknadni rast i ponovni pad dokazani su bez simulacije. Ovo je posebna glatka 3-komponentna jednadžba na T³ (polja ne ovise o x); nije svjedok na R³ ni dokaz da se svi fluidi tako ponašaju. Stroge konačnovremenske nejednakosti stabilne su na dovoljno male glatke promjene početnih podataka na zajedničkom intervalu postojanja.  

## Neovisna numerička kontrola perturbacije

Pokreni `python response.py` (NumPy, SciPy; zajednički dealiased operator iz susjednog `systems_jet/jet.py`). Oba polja integriraju se od t=0 punim solenoidalnim Fourier-Galerkinovim RK4; niti jedno se ne resetira. Za δ=0 upotrijebimo gornji svjedok, a za δ=.05 u oba početna polja dodajemo δ(sin z,sin x,sin y), koji daje ovisnost o svim trima koordinatama. To je test stvarnog 3D periodičkog operatora unutar određenog Galerkinovog reza. Za svako δ: N16 dt=.002, N16 dt=.001, N24 dt=.002, 31 zajednički presjek do .75. Početna razlika je ista ε sin z e_y; ne zaključujemo jednakost buduće dinamike.

Izravno računamo H', H'', DN(w)[w_t]−DN(u)[u_t], strain kontrakcije, potpisane dijelove m_t, i zasebno −‖N(h)‖²/4. Nema pretpostavke predznaka K, m_t niti ukupne krivine. `results.json` sadrži svaki uzorak; FP64, ne intervalski certifikat. Prostorna usporedba ovdje provjerava H/H(0), ne strogu konvergenciju cijelih H² polja. 

Rezultat: 6 parova evolucija, 186 presjeka. Na δ=.05, N24 (dt=.002), H(t)/H(0) = .9795055825361736 na .025, 1.7561149549320672 na .25, 2.0800822951953704 na .45 (uzorkovani maksimum) i 1.623236187013144 na .75. Prostorna razlika maksimuma oko 5.7e−14, vremenska 1.4e−11 u tom skalarnom omjeru. Na δ=0 maksimum 2.08011200836. Na svim uzorcima maksimalni apsolutni rezidual H' je 6.25e−17, H'' je 2.36e−16; razlika potpisane samoreakcije i izravnog kvadrata je 9.32e−21, a sama nepozitivna reakcija doseže −7.04401e−6. Test je lokalna numerička potvrda identiteta, ne certifikat globalnog ponašanja.

Sljedeća meta: zatvaranje potpisa (A,K,m_t) na cijeloj klasi perturbacija uz strogu ogradu ostatka između dvaju certificiranih vremena. Negativni samopovrat sam ne ograničava zajednički rad kroz sve rekorde. Bez dodatnih rezervi; ¾D₃ netaknuto.
