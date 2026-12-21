# CAPTURE RN-CORE01

Dodatna dijagnostika za pune neforsirane periodične putanje modula DRNAS NS.
Uključena je u novi izračun preko engine/capture_run.py. Nova polja u
history.csv imaju prefiks rn. Ukupni izlaz rn_core.json može se ponovno
izvesti iz povijesti i scale_stream.jsonl. U ranijim zapisima bez novih
stupaca lokalni rezultat ostaje nedostupan. Ne mijenja se evolucija ni
dokazna memorija. Izravno samostalno pozivanje stare funkcije CAPTURE06
bez promatrača i dalje radi.

## Što se mjeri

Neka su Z = ⟨|ω|²⟩/2, P = ⟨ω·Sω⟩, D = ν⟨|∇ω|²⟩. Prostorna
mjera je normirana na cijelu kutiju. U ovoj bilješci koristimo
a = P/Z, d = D/Z, b = P/Z^(3/2), F = Sω − aω/2.
Ove oznake ne mijenjaju postojeće stupce A, B i G.

- Gs = cof(S) + 3aS/4, K = Hess(p) − νΔS − dS/2.
- Izvor r = (|F|² + 4 Gs:K)/Z^(3/2). Program zasebno računa varijancu, trag i dio tlaka bez traga, viskoznost i normalizaciju. Koristi projicirani Hessijan s predznakom koji slijedi iz sd_pr = −Hess(p).
- Maske su |ω| ≥ α max |ω|, α iz skupa {0,50, 0,70, 0,90}. Obuhvaćaju sve takve ćelije. Ne prate identitet pojedinog vrtloga. Oznaka rn0 obuhvaća cijelu domenu.
- Druga gustoća omega_form ima isti član |F|², tlak −ω·Hess(p)ω, viskozni dio 2νΔω·Sω + νω·(ΔS)ω te korekciju −3aν S:ΔS, sve podijeljeno sa Z^(3/2). Integral po cijelom prostoru slaže se s prvim oblikom u glatkom kontinuumu zbog parcijalne integracije. Na poddomeni mogu se razlikovati i u predznaku. Njihova razlika sama po sebi ne mjeri tok kroz granicu.

## Rekordi i kontrola bilance

T_n je prvo opaženo dosezanje Z_n = 2^n Z(0), n počinje od 1. Ulomak
koraka računa se interpolacijom log Z, a stope se integriraju linearno
po fizičkom vremenu, uz sve privremene padove. Između dva uzorka mogući
su propušteni vrhovi. Otvoren interval nije dovršeni rekord.

Dobivamo R_n = b(0) + ∫⟨r⟩dt u kontinuumu. Na mreži se zbroju jezgre i
ostatka domene dodaje zasebni potpisani projection. On integrira razliku
između (Pdot + 1,5 a D − 0,5 a P)/Z^(3/2) iz izravne derivacije
Galerkinova polja i ⟨r⟩. Ne pripisuje se pojedinoj regiji. R_scalar računa
b(T_n) + ∫a²/√Z dt. Kontrola energijom za I_n = [T_(n-1),T_n] slijedi iz
Cauchy–Schwarzove nejednakosti uz a = (log Z)' + d.

    ∫_(I_n) Z dt ≥ 16(1 − 2^(−1/4))² √Z_n / R_n
    ρ_n = R_n / ((n+1) √Z_n)

Polja signed, positive, negative, omega_form, material i njihove komponente
integriraju se na I_n. Polja prefix_signed i prefix_omega_form kreću u t=0.
Mjera poništavanja je 1 − |∫r|/∫|r| po ćelijama i vremenu na razini.
Nedefinirana je kad je nazivnik nula. Ne mjeri sama za sebe poništavanje
između tlaka i viskoznosti. RHO_RISE uspoređuje uzastopne vrijednosti ρ_n.
Maksimum dosadašnjih uzoraka nema status matematičke ograde.

## Izmjena kroz pomičnu granicu

Za pₗ = ω·Sω i bₗ = pₗ/Z^(3/2) vodimo odvojenu bilancu po maski χ.
Storage je ⟨χ bₗ⟩. U materijalnom izvoru material koristimo
(|Sω|² − ω·Hess(p)ω + 2νΔω·Sω + νω·(ΔS)ω − 1,5(a−d)pₗ)/Z^(3/2).
Flux_out je integral ⟨χ div(u bₗ)⟩ iz Fourierove derivacije mrežnog
produkta s nulom za Nyquistov mod derivirane osi. Motion_delta zbraja
⟨Δχ (bₗ,stari+bₗ,novi)/2⟩. Pri djelomičnom koraku interpoliramo
akumulirano pomicanje i stanje. Grid_residual obuhvaća projekciju i
pogreške pravila produkta na mreži. Računa se iz izravne derivacije.
Time_residual uključuje vremensko uzorkovanje maske i integraciju.

    exchange = motion_delta − flux_out
    storage_delta = material + exchange + grid_residual + time_residual

Ta se bilanca odnosi na normaliziranu lokalnu proizvodnju. Razlikuje se
od prethodnog integrala R. Izmjene jezgre i ostatka međusobno se poništavaju.
Nema dodatnih koraka solvera. Promatrač čuva jedno prethodno skalarno polje
i byte masku. Za divergenciju dodaje tri izravne i jednu inverznu FFT.

## Upozorenja

Pragovi su dijagnostički. Nasljeđuje se CAPTURE10 za rep spektra i CFL.
Upozorenje o vremenu uključuje se na relativno odstupanje dviju formula
za R veće od 0,001, a o energiji na odstupanje iznad 0,001 početne
energije. Projekcija se označava kad integral apsolutnog ostatka prelazi
1 % iznosa R. Lokalni prostorni i vremenski ostaci uspoređuju se s 1 %
integrala apsolutnog izvora, uz dodatno skaliranje vremenskog testa
promjenom stanja. CLOCK_WARNING bilježi nepozitivan R ili neuspjelu
kontrolu donje granice. MASK_SENSITIVE i LOCAL_SIGN_DISAGREEMENT zasebno
označavaju ovisnost predznaka o pragu i zapisu izvora. CORE_DRIVE označava
pozitivan izvor u jezgri uz negativan vanjski. REFINE traži provjeru.
Nijedan status ne dokazuje regularnost ni singularnost.

## Provjera bez pokretanja kampanje

Iz ovog direktorija pokreni sljedeće naredbe za jedinične testove i
kratku provjeru integracije, uz instalirane ovisnosti projekta.

    python3 test_rn_core.py -v
    python3 active_g_audit.py --selftest

Za ponovno čitanje zapisa s novim stupcima, u zaseban izlaz upiši

    python3 active_g_audit.py --root STARA_MAPA --out NOVA_MAPA

U sažetku potraži rn_core i records. Za stari zapis bez lokalnih
umnožaka traži se postojeće 3D polje ili reprodukcija izvorne putanje.
